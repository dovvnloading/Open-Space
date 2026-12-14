#!/usr/bin/env python3
"""Execute the frozen COSMOS sample outside chat and publish a bounded packet.

Original catalogs are confined to --run-dir/cache. Selected-column projections
and transport state stay in --run-dir/state; complete derived evidence goes to
--run-dir/evidence. --publish-dir receives at most 256 KiB of summaries, hashes
and at most 25 candidate rows. This command never refreshes the selection.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import datetime as dt
import hashlib
import heapq
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import threading
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


SOURCE = Path(__file__).resolve().parent
EXPECTED_PRODUCTS = 910
EXPECTED_BYTES = 443_158_665
TRANSFER_LIMIT = 1_000_000_000
MAX_WORKERS = 12
PACKET_LIMIT = 256 * 1024
MAX_CANDIDATES = 25


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def encoded(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".partial")
    temporary.write_bytes(encoded(value))
    temporary.replace(path)


def small_json(path, limit=16 * 1024):
    if path.stat().st_size > limit:
        raise ValueError(f"Metadata exceeds its bound: {path.name}")
    with path.open("rb") as stream:
        body = stream.read(limit + 1)
    if len(body) > limit:
        raise ValueError(f"Metadata exceeds its bound: {path.name}")
    return json.loads(body)


def frozen_plan(source=SOURCE):
    summary = small_json(source / "acquisition_summary.json")
    plan_path = source / "cosmos_catalog_plan.json"
    plan = small_json(plan_path, 4 * 1024 * 1024)
    if sha(plan_path) != summary["plan_sha256"]:
        raise ValueError("Frozen COSMOS plan checksum mismatch")
    products = plan["products"]
    names = [p["filename"] for p in products]
    if (plan["count"] != EXPECTED_PRODUCTS or len(products) != EXPECTED_PRODUCTS
            or len(set(names)) != EXPECTED_PRODUCTS
            or plan["expected_bytes"] != EXPECTED_BYTES
            or sum(int(p["size"]) for p in products) != EXPECTED_BYTES):
        raise ValueError("Selection differs from the frozen 910-product COSMOS sample")
    if any(int(p["size"]) <= 0 or int(p["size"]) > 128 * 1024**2 for p in products):
        raise ValueError("Product size exceeds the existing per-response memory bound")
    return plan


class TransferBudget:
    """Reserve before every response; failed reads consume their full reservation."""

    def __init__(self, limit=TRANSFER_LIMIT):
        self.limit = limit
        self.reserved_bytes = 0
        self.read_bytes = 0
        self.lock = threading.Lock()

    def fetch(self, url, payload=None, timeout=55, expected_size=None):
        if payload is not None or expected_size is None:
            raise ValueError("This runner permits only frozen product retrieval")
        receipt = {"url": url, "method": "GET", "payload": None,
                   "started_utc": now(), "attempts": [], "complete": False}
        body = b""
        for attempt in range(3):
            reservation = int(expected_size) + 1
            with self.lock:
                if self.reserved_bytes + reservation > self.limit:
                    raise RuntimeError("COSMOS total transfer budget exhausted, including retries")
                self.reserved_bytes += reservation
            body = b""
            try:
                request = Request(url, headers={"User-Agent": "Open-Space-Roman-screen/0.1"})
                with urlopen(request, timeout=timeout) as response:
                    receipt["status"] = response.status
                    receipt["headers"] = {k.lower(): v for k, v in response.headers.items()
                                          if k.lower() in {"content-type", "content-length", "etag", "last-modified"}}
                    body = response.read(reservation)
                with self.lock:
                    self.reserved_bytes -= reservation - len(body)
                    self.read_bytes += len(body)
                if receipt["status"] != 200 or len(body) != expected_size:
                    raise ValueError("HTTP status or frozen product size mismatch")
                receipt["attempts"].append({"attempt": attempt + 1, "status": receipt["status"]})
                receipt["complete"] = True
                break
            except (HTTPError, URLError, TimeoutError, ValueError) as exc:
                status = exc.code if isinstance(exc, HTTPError) else None
                receipt["attempts"].append({"attempt": attempt + 1, "status": status,
                                            "error": str(exc)[:300]})
                if status is not None and status not in (408, 429, 500, 502, 503, 504):
                    break
                if attempt < 2:
                    time.sleep(attempt + 1)
        receipt.update(bytes=len(body), sha256=hashlib.sha256(body).hexdigest(), finished_utc=now())
        return body, receipt


def module(name):
    spec = importlib.util.spec_from_file_location("roman_run_" + name, SOURCE / (name + ".py"))
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


def download(acquire, plan, cache, workers):
    if type(workers) is not int or not 1 <= workers <= MAX_WORKERS:
        raise ValueError("COSMOS acquisition workers must be between 1 and 12")
    results = []
    cache.mkdir(parents=True, exist_ok=True)
    print(f"COSMOS acquisition workers={workers}; catalogs={len(plan['products'])}", flush=True)
    # Keep only one worker batch outstanding, so an archive failure aborts early.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for offset in range(0, len(plan["products"]), workers):
            batch = plan["products"][offset:offset + workers]
            results.extend(pool.map(lambda product: acquire.download_one(product, cache), batch))
            complete = sum(r.get("complete", False) for r in results)
            save(acquire.ROOT / "cosmos_download_manifest.json", {
                "selected": len(plan["products"]), "attempted": len(results), "complete": complete,
                "files": sorted(results, key=lambda r: r["filename"]),
            })
            if complete != len(results):
                raise RuntimeError("Frozen product acquisition failed; no photometry screened")
            if offset // 100 != len(results) // 100 or len(results) == len(plan["products"]):
                print(f"COSMOS acquired {complete}/{len(plan['products'])}", flush=True)
    return results


def top_candidates(path):
    count = 0
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        if not fields or not {"candidate_id", "ra_deg", "dec_deg"}.issubset(fields):
            raise ValueError("Candidate output has no valid interchange header")

        def rows():
            nonlocal count
            for row in reader:
                count += 1
                yield row

        def rank(row):
            value = float(row.get("ranking_z", "0"))
            return (-value if math.isfinite(value) else math.inf, row["candidate_id"])

        selected = heapq.nsmallest(MAX_CANDIDATES, rows(), key=rank)
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=fields)
    writer.writeheader()
    writer.writerows(selected)
    return text.getvalue().encode(), count, len(selected)


def publish(evidence, target, provenance, receipts):
    summary = small_json(evidence / "summary.json", 64 * 1024)
    candidates, count, retained = top_candidates(evidence / "candidates.csv")
    if count != summary["candidate_records"]:
        raise ValueError("Candidate rows disagree with the screening summary")
    summary.update(published_candidate_rows=retained, published_candidates_truncated=count > retained)
    inputs = io.StringIO(newline="")
    writer = csv.writer(inputs)
    writer.writerow(["product", "bytes", "sha256"])
    writer.writerows((r["filename"], r["bytes"], r["sha256"]) for r in sorted(receipts, key=lambda r: r["filename"]))
    input_bytes = inputs.getvalue().encode()
    (evidence / "inputs.csv").write_bytes(input_bytes)
    provenance["input_manifest_sha256"] = hashlib.sha256(input_bytes).hexdigest()
    provenance["derived_files"] = {
        p.name: {"bytes": p.stat().st_size, "sha256": sha(p)}
        for p in sorted(evidence.iterdir()) if p.is_file()
    }
    status = {"status": "completed", "stage": "published", "finished_utc": now(),
              "scientific_status": summary["scientific_status"], "candidate_records": count}
    packet = {"summary.json": encoded(summary), "candidates.csv": candidates,
              "inputs.csv": input_bytes, "provenance.json": encoded(provenance), "status.json": encoded(status)}
    if sum(len(body) for body in packet.values()) > PACKET_LIMIT:
        raise ValueError("Compact COSMOS result packet exceeds 256 KiB")
    target.mkdir(parents=True, exist_ok=True)
    for name, body in packet.items():
        (target / name).write_bytes(body)
    return status


def preserve_metadata(state, evidence):
    evidence.mkdir(parents=True, exist_ok=True)
    for name in ("cosmos_download_manifest.json", "cosmos_projection_manifest.json", "cosmos_config.json"):
        if (state / name).is_file():
            shutil.copyfile(state / name, evidence / name)
    if (state / "receipts").is_dir():
        shutil.copytree(state / "receipts", evidence / "receipts", dirs_exist_ok=True)


def run(run_dir, publish_dir, workers=MAX_WORKERS):
    run_dir, publish_dir = run_dir.resolve(), publish_dir.resolve()
    status = {"status": "running", "stage": "preflight", "started_utc": now()}
    save(publish_dir / "status.json", status)
    budget = TransferBudget()
    try:
        if type(workers) is not int or not 1 <= workers <= MAX_WORKERS:
            raise ValueError("COSMOS acquisition workers must be between 1 and 12")
        plan = frozen_plan()
        revision = subprocess.run(["git", "rev-parse", "HEAD"], cwd=SOURCE,
                                  capture_output=True, text=True, check=False)
        identity = {"plan_sha256": sha(SOURCE / "cosmos_catalog_plan.json"),
                    "acquisition_workers": workers,
                    "config_sha256": sha(SOURCE / "cosmos_config.json"),
                    "code_sha256": {name: sha(SOURCE / name) for name in
                                    ("acquire.py", "cosmos_screen.py", "run_cosmos.py")}}
        identity_path = run_dir / "identity.json"
        if identity_path.exists() and small_json(identity_path) != identity:
            raise ValueError("Changed code/selection/configuration requires a new run directory")
        save(identity_path, identity)
        state, evidence, cache = run_dir / "state", run_dir / "evidence", run_dir / "cache"
        state.mkdir(parents=True, exist_ok=True)
        evidence.mkdir(parents=True, exist_ok=True)
        for name in ("cosmos_config.json", "cosmos_catalog_plan.json"):
            shutil.copyfile(SOURCE / name, state / name)
        for product in plan["products"]:
            name = product["filename"] + ".json"
            old = SOURCE / "receipts" / "catalogs" / name
            destination = state / "receipts" / "catalogs" / name
            if old.is_file() and not destination.exists():
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(old, destination)
        acquire, screen = module("acquire"), module("cosmos_screen")
        acquire.ROOT = screen.ROOT = state
        acquire.fetch_bytes = budget.fetch
        status["stage"] = "acquisition"
        save(publish_dir / "status.json", status)
        receipts = download(acquire, plan, cache, workers)
        status["stage"] = "projection"
        save(publish_dir / "status.json", status)
        screen.project(cache, state / "inputs")
        status["stage"] = "screening"
        save(publish_dir / "status.json", status)
        screen.screen(evidence)
        preserve_metadata(state, evidence)
        provenance = {"schema": "open-space/roman-cosmos-execution/1", **identity,
                      "execution_revision": revision.stdout.strip() if revision.returncode == 0 else None,
                      "workflow_run_id": os.environ.get("GITHUB_RUN_ID"),
                      "workflow_run_attempt": os.environ.get("GITHUB_RUN_ATTEMPT"),
                      "selected_products": len(plan["products"]), "selected_bytes": EXPECTED_BYTES,
                      "transfer_limit_bytes": TRANSFER_LIMIT,
                      "transfer_reserved_upper_bound_bytes": budget.reserved_bytes,
                      "response_bytes_read": budget.read_bytes,
                      "started_utc": status["started_utc"], "finished_utc": now(),
                      "projection_arrays_retained_in_evidence": False,
                      "transport_receipts_directory": "receipts/catalogs",
                      "full_evidence_directory": "evidence",
                      "claim_limit": "Exploratory catalog variability leads; pixels, novelty and independent follow-up unverified."}
        status["stage"] = "publishing"
        save(publish_dir / "status.json", status)
        status = publish(evidence, publish_dir, provenance, receipts)
        print(json.dumps(status, sort_keys=True), flush=True)
        return 0
    except Exception as exc:
        preserve_metadata(run_dir / "state", run_dir / "evidence")
        status.update(status="failed", finished_utc=now(), error_type=type(exc).__name__,
                      error=str(exc)[:500], transfer_reserved_upper_bound_bytes=budget.reserved_bytes)
        save(publish_dir / "status.json", status)
        print(json.dumps(status, sort_keys=True), flush=True)
        return 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--publish-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, choices=range(1, MAX_WORKERS + 1), default=MAX_WORKERS)
    args = parser.parse_args()
    raise SystemExit(run(args.run_dir, args.publish_dir, args.workers))


if __name__ == "__main__":
    main()
