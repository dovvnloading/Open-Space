#!/usr/bin/env python3
"""Execute the frozen LMC selection outside chat; publish only bounded evidence.

Original catalogs are isolated in RUN/cache and never printed or published.
Every catalog must match its original receipt before numerical screening.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
import csv
import datetime as dt
import hashlib
import importlib.metadata
import importlib.util
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import threading


ROOT = Path(__file__).resolve().parent
BYTE_BUDGET = 1_000_000_000
EXPECTED_BYTES = 938_986_239
PACKET_BUDGET = 256 * 1024


def digest(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def small_json(path, maximum=65_536):
    if path.stat().st_size > maximum:
        raise ValueError(f"Metadata exceeds cap: {path.name}")
    with path.open("rb") as stream:
        raw = stream.read(maximum + 1)
    if len(raw) > maximum:
        raise ValueError(f"Metadata exceeds cap: {path.name}")
    return json.loads(raw)


class ByteBudget:
    """Count all response payload bytes, including failed download attempts."""

    def __init__(self, opener, maximum=BYTE_BUDGET):
        self.opener, self.maximum, self.transferred = opener, maximum, 0
        self.reserved_bytes = 0
        self.lock = threading.Lock()

    def open(self, *args, **kwargs):
        owner = self
        response = self.opener(*args, **kwargs)

        class LimitedResponse:
            def __getattr__(self, name):
                return getattr(response, name)

            def __enter__(self):
                response.__enter__()
                return self

            def __exit__(self, *exc):
                return response.__exit__(*exc)

            def read(self, size=-1):
                with owner.lock:
                    remaining = owner.maximum - owner.reserved_bytes
                    if remaining <= 0:
                        raise ValueError("Frozen LMC transfer budget exhausted")
                    reservation = min(1024 * 1024 if size < 0 else size, remaining)
                    owner.reserved_bytes += reservation
                    # Failed reads may already have consumed socket bytes. Keep
                    # their complete reservation; refund only successful reads.
                    raw = response.read(reservation)
                    owner.reserved_bytes -= reservation - len(raw)
                    owner.transferred += len(raw)
                    return raw

        return LimitedResponse()


def compact_candidates(source, destination, limit=25):
    """Read at most the requested rows; the complete CSV remains an artifact."""
    with source.open(newline="") as handle, destination.open("w", newline="") as output:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("Candidate CSV has no schema")
        writer = csv.DictWriter(output, fieldnames=reader.fieldnames)
        writer.writeheader()
        count = 0
        for _ in range(limit):
            row = next(reader, None)
            if row is None:
                break
            writer.writerow(row)
            count += 1
    return count


def execute(run_dir, publish_dir):
    if run_dir.exists() or publish_dir.exists():
        raise ValueError("Use new run and publication directories for every execution")
    run_dir.mkdir(parents=True)
    publish_dir.mkdir(parents=True)
    evidence, cache = run_dir / "evidence", run_dir / "cache"
    state, analysis = evidence / "acquisition", evidence / "analysis"
    state.mkdir(parents=True)
    cache.mkdir()
    status = {"state": "running", "stage": "preflight", "track": "lmc",
              "started_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
              "code_revision": os.environ.get("GITHUB_SHA"),
              "run_id": os.environ.get("GITHUB_RUN_ID"),
              "byte_budget": BYTE_BUDGET, "scientific_status": "not_assessed"}
    budget = None
    provenance = {"source_hashes": {}, "inputs": []}
    try:
        selection = small_json(ROOT / "lmc/selection.json")
        rows = selection["rows"]
        names = [r["product"]["filename"] for r in rows]
        if len(rows) != 20 or len(set(names)) != 20 or any(
            not re.fullmatch(r"[A-Za-z0-9_.-]+", n) or ".." in n for n in names
        ):
            raise ValueError("Expected exactly 20 distinct frozen LMC products")
        if sum(int(r["product"]["size"]) for r in rows) != EXPECTED_BYTES:
            raise ValueError("Frozen LMC byte total changed")
        for name in ("selection.json", "screen_config.json"):
            shutil.copyfile(ROOT / "lmc" / name, state / name)
        (state / "receipts").mkdir()
        for row, name in zip(rows, names):
            source = ROOT / "lmc/receipts" / (name + ".json")
            receipt = small_json(source, 4096)
            if (receipt.get("outcome") != "retrieved" or receipt.get("status") != 200
                    or receipt.get("product_name") != name
                    or receipt.get("dataset") != row["fileSetName"]
                    or receipt.get("bytes") != row["product"]["size"]
                    or not re.fullmatch(r"[0-9a-f]{64}", receipt.get("raw_sha256", ""))):
                raise ValueError(f"Original successful receipt required: {name}")
            shutil.copyfile(source, state / "receipts" / source.name)
            provenance["inputs"].append({"filename": name, "bytes": receipt["bytes"],
                                          "sha256": receipt["raw_sha256"],
                                          "receipt_sha256": digest(source)})
        for name in ("run_lmc.py", "lmc/screen.py", "lmc/acquire_lmc.py", "lmc/selection.json",
                     "lmc/screen_config.json", "requirements-execution.txt"):
            provenance["source_hashes"][name] = digest(ROOT / name)
        provenance["packages"] = {name: importlib.metadata.version(name)
                                  for name in ("numpy", "pandas", "scipy", "pyarrow")}
        write_json(publish_dir / "provenance.json", provenance)
        status["stage"] = "acquisition"
        write_json(publish_dir / "status.json", status)
        spec = importlib.util.spec_from_file_location("roman_lmc_acquisition", ROOT / "lmc/acquire_lmc.py")
        acquire = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(acquire)
        acquire.ROOT = state
        original_open = acquire.urllib.request.urlopen
        budget = ByteBudget(original_open)
        acquire.urllib.request.urlopen = budget.open
        try:
            with (evidence / "acquisition.log").open("w") as log, redirect_stdout(log):
                with ThreadPoolExecutor(max_workers=3) as pool:
                    receipts = list(pool.map(lambda row: acquire.fetch(row, cache), rows))
        finally:
            acquire.urllib.request.urlopen = original_open
        failed = sum(r.get("outcome") != "retrieved" for r in receipts)
        status.update(retrieved_products=20 - failed, failed_products=failed)
        if failed:
            raise RuntimeError(f"Frozen selection incomplete: {failed} of 20 products failed restoration")
        status["stage"] = "screening"
        write_json(publish_dir / "status.json", status)
        command = [sys.executable, str(ROOT / "lmc/screen.py"), "--cache", str(cache),
                   "--output", str(analysis), "--selection", str(state / "selection.json"),
                   "--config", str(state / "screen_config.json")]
        provenance["command"] = command
        with (evidence / "screen.log").open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=1800, check=False)
        if result.returncode:
            raise RuntimeError(f"LMC screening exited {result.returncode}; see bounded execution artifact")
        status["stage"] = "publication"
        summary = small_json(analysis / "summary.json")
        write_json(publish_dir / "summary.json", summary)
        for name in ("run_manifest.json",):
            write_json(publish_dir / name, small_json(analysis / name))
        count = compact_candidates(analysis / "candidates.csv", publish_dir / "candidates.csv")
        provenance["derived_artifacts"] = [
            {"path": str(p.relative_to(evidence)), "bytes": p.stat().st_size, "sha256": digest(p)}
            for p in sorted(analysis.iterdir()) if p.is_file()
        ]
        status.update(state="completed", stage="complete", published_candidate_rows=count,
                      shortlist_limit=25, complete_candidate_table="artifact:analysis/candidates.csv",
                      scientific_status=summary.get("scientific_status", "screened_provisional"))
    except Exception as exc:
        status.update(state="failed", error=f"{type(exc).__name__}: {str(exc)[:700]}")
    finally:
        status["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        status["response_bytes_transferred"] = budget.transferred if budget else 0
        status["transfer_reserved_upper_bound_bytes"] = budget.reserved_bytes if budget else 0
        provenance["execution"] = status
        write_json(publish_dir / "provenance.json", provenance)
        write_json(publish_dir / "status.json", status)
        packet_bytes = sum(p.stat().st_size for p in publish_dir.rglob("*") if p.is_file())
        if packet_bytes > PACKET_BUDGET:
            status.update(state="failed", stage="publication", error="Compact evidence exceeded 256 KiB cap")
            for p in publish_dir.iterdir():
                if p.is_file():
                    p.unlink()
            write_json(publish_dir / "status.json", status)
        print(json.dumps({k: status[k] for k in ("state", "stage", "scientific_status",
                                                "response_bytes_transferred")}))
    return 0 if status["state"] == "completed" else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--publish-dir", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(execute(args.run_dir.resolve(), args.publish_dir.resolve()))
