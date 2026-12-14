#!/usr/bin/env python3
"""Run source-specific counterpart queries with hard input and response budgets.

Only the three existing two-arcsecond cone catalogs are queried. Bulk TIC-indexed
catalogs are disabled. Full receipts remain in RUN/evidence; publication contains
at most 256 KiB and 200 coordinate-only proposals, never accepted associations.
"""
from __future__ import annotations

import argparse
from contextlib import redirect_stdout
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
import threading
import types
from urllib.error import HTTPError


ROOT = Path(__file__).resolve().parent
INPUT_LIMIT = PACKET_LIMIT = 256 * 1024
QUERY_LIMIT = 1024 * 1024
TOTAL_LIMIT = 25 * QUERY_LIMIT
MAX_CANDIDATES = 25
MAX_PROPOSALS = 200
CATALOGS = {"vsx", "gaia_summary", "gaia_classification"}
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZIER_CDS = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
VIZIER_URLS = (VIZIER_CFA, VIZIER_CDS)
PROPOSAL_FIELDS = ["candidate_id", "catalog", "catalog_status", "source_id", "name",
                   "ra_deg", "dec_deg", "separation_arcsec", "class", "class_score",
                   "period_days", "association_status", "text_truncated", "evidence_file"]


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


def bounded_bytes(path, limit):
    if path.stat().st_size > limit:
        raise ValueError(f"File exceeds its {limit}-byte cap: {path.name}")
    with path.open("rb") as stream:
        body = stream.read(limit + 1)
    if len(body) > limit:
        raise ValueError(f"File exceeds its {limit}-byte cap: {path.name}")
    return body


def load_vet():
    spec = importlib.util.spec_from_file_location("roman_bounded_vetting", ROOT / "vet_catalogs.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def validate_input(path, vet):
    bounded_bytes(path, INPUT_LIMIT)
    raw, rows = vet.read_candidates(path)
    if len(rows) > MAX_CANDIDATES:
        raise ValueError("Vetting accepts at most 25 measured candidate rows")
    return raw, rows


def filter_retry_input(source, plan, destination):
    """Verify the original candidate packet, then select exactly the pinned IDs."""
    if source.is_symlink() or source.resolve() == destination.resolve():
        raise ValueError("Preserve the original candidate packet as a separate ordinary file")
    raw = bounded_bytes(source, INPUT_LIMIT)
    if hashlib.sha256(raw).hexdigest() != plan["candidate_file_sha256"]:
        raise ValueError("Measured candidate CSV checksum mismatch")
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    if not {"candidate_id", "ra_deg", "dec_deg"}.issubset(reader.fieldnames or []):
        raise ValueError("Candidate CSV schema mismatch")
    rows = list(reader)
    if len(rows) != plan["candidate_rows"] or len(rows) > MAX_CANDIDATES:
        raise ValueError("Measured candidate row count changed")
    if any(None in row or not row["candidate_id"] for row in rows):
        raise ValueError("Malformed measured candidate row")
    by_id = {row["candidate_id"]: row for row in rows}
    ids = plan["retry_ids"]
    if (len(by_id) != len(rows) or not isinstance(ids, list)
            or len(ids) != plan["query_rows"] or not 1 <= len(ids) <= MAX_CANDIDATES
            or len(set(ids)) != len(ids) or any(candidate_id not in by_id for candidate_id in ids)):
        raise ValueError("Retry selection must contain distinct measured candidate IDs")
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=reader.fieldnames)
    writer.writeheader()
    writer.writerows(by_id[candidate_id] for candidate_id in ids)
    selected = text.getvalue().encode()
    if len(selected) > INPUT_LIMIT:
        raise ValueError("Retry candidate input exceeds 256 KiB")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(selected)
    return {"source_candidate_rows": len(rows), "query_rows": len(ids),
            "source_sha256": hashlib.sha256(raw).hexdigest(),
            "query_sha256": hashlib.sha256(selected).hexdigest()}


class QueryBudget:
    """Reserve before opening; count HTTP-error bodies and uncertain failed reads."""

    def __init__(self, opener, maximum=TOTAL_LIMIT, query_limit=QUERY_LIMIT):
        self.opener, self.maximum, self.query_limit = opener, maximum, query_limit
        self.reserved = self.read_bytes = self.requests = 0
        self.lock = threading.Lock()

    def open(self, *args, **kwargs):
        with self.lock:
            if self.reserved + self.query_limit > self.maximum:
                raise ValueError("Total 25 MiB counterpart-query budget exhausted")
            self.reserved += self.query_limit
            self.requests += 1
        try:
            response = self.opener(*args, **kwargs)
        except HTTPError as exc:
            # HTTPError.read() must use the same cap as successful responses.
            raise HTTPError(exc.url, exc.code, exc.msg, exc.headers, self.wrap(exc)) from exc
        return self.wrap(response)

    def wrap(self, response):
        owner = self

        class LimitedResponse:
            read_once = False

            def __getattr__(self, name):
                return getattr(response, name)

            def __enter__(self):
                response.__enter__()
                return self

            def __exit__(self, *exc):
                return response.__exit__(*exc)

            def read(self, size=-1):
                if self.read_once:
                    raise ValueError("Only one bounded body read is allowed per query")
                self.read_once = True
                body = response.read(min(owner.query_limit, owner.query_limit if size < 0 else size))
                with owner.lock:
                    owner.reserved -= owner.query_limit - len(body)
                    owner.read_bytes += len(body)
                return body

        return LimitedResponse()


def recorder_type(vet):
    class BoundedRecorder(vet.TransportRecorder):
        def retrieve(self, url, cache, accept):
            try:
                return super().retrieve(url, cache, accept)
            except ValueError as exc:
                if str(exc).startswith("Response exceeds 16 MB limit"):
                    raise ValueError("Response reached the 1 MiB read cap; query incomplete") from exc
                raise
            finally:
                receipt_path = Path(cache) / (vet.digest(url.encode()) + ".transport.json")
                if receipt_path.exists():
                    receipt = json.loads(bounded_bytes(receipt_path, 64 * 1024))
                    receipt["response_read_limit_bytes"] = QUERY_LIMIT
                    if str(receipt.get("error", "")).startswith("Response exceeds 16 MB limit"):
                        receipt["error"] = "Response reached the 1 MiB read cap; query incomplete"
                        prefix = receipt_path.with_name(vet.digest(url.encode()) + ".oversize.response")
                        if prefix.is_file():
                            receipt.update(response_file=self.relative(prefix), response_sha256=sha(prefix),
                                           response_bytes=prefix.stat().st_size)
                    vet.save_json(receipt_path, receipt)

    return BoundedRecorder


def proposal_rows(evidence):
    count = invalid = 0

    def records():
        nonlocal count, invalid
        for path in sorted((evidence / "sources").glob("*.json")):
            source = json.loads(bounded_bytes(path, 6 * QUERY_LIMIT))
            candidate_id = source["candidate"]["candidate_id"]

            def local_rows():
                nonlocal count, invalid
                for catalog in sorted(CATALOGS):
                    entry = source["catalogs"][catalog]
                    for match in entry.get("matches", []):
                        count += 1
                        separation = match.get("separation_arcsec")
                        if not isinstance(separation, (float, int)) or not math.isfinite(separation) or separation < 0:
                            invalid += 1
                            continue
                        row = {key: match.get(key, "") for key in
                               ("source_id", "name", "ra_deg", "dec_deg", "separation_arcsec", "class", "class_score", "period_days")}
                        truncated = False
                        for key in ("source_id", "name", "class"):
                            value = "" if row[key] is None else str(row[key])
                            truncated |= len(value) > 128
                            row[key] = value[:128]
                        row.update(candidate_id=candidate_id, catalog=catalog, catalog_status=entry["status"],
                                   association_status="not_automatically_accepted", text_truncated=truncated,
                                   evidence_file=str(path.relative_to(evidence)))
                        yield row

            yield from heapq.nsmallest(100, local_rows(), key=lambda row: (row["separation_arcsec"], row["catalog"], row["source_id"]))

    selected = heapq.nsmallest(MAX_PROPOSALS, records(),
                              key=lambda row: (row["separation_arcsec"], row["candidate_id"], row["catalog"], row["source_id"]))
    return selected, count, invalid


def csv_bytes(rows):
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=PROPOSAL_FIELDS)
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue().encode()


def publish(evidence, destination, provenance, status):
    summary = json.loads(bounded_bytes(evidence / "summary.json", 64 * 1024))
    triage = bounded_bytes(evidence / "catalog_triage.csv", INPUT_LIMIT)
    rows, total, invalid = proposal_rows(evidence)
    summary.update(novelty_status="not_established", counterpart_proposals_found=total,
                   invalid_separation_records=invalid,
                   association_policy="Coordinate-only proposals; no identification automatically accepted.")
    while True:
        summary.update(published_proposal_rows=len(rows), proposals_truncated=len(rows) < total,
                       per_source_proposal_limit=100, overall_proposal_limit=MAX_PROPOSALS)
        packet = {"summary.json": encoded(summary), "catalog_triage.csv": triage,
                  "counterpart_proposals.csv": csv_bytes(rows),
                  "provenance.json": encoded(provenance), "status.json": encoded(status)}
        if sum(map(len, packet.values())) <= PACKET_LIMIT:
            break
        if not rows:
            raise ValueError("Vetting summary and triage exceed the 256 KiB publication cap")
        rows.pop()  # Keep the closest proposals if unusually long text exhausts the byte cap.
    for name, body in packet.items():
        (destination / name).write_bytes(body)


def run(input_path, run_dir, publish_dir, vizier_url=VIZIER_CFA, workers=3):
    if run_dir.exists() or publish_dir.exists():
        raise ValueError("Use new run and publication directories; prior query evidence is immutable")
    evidence = run_dir / "evidence"
    evidence.mkdir(parents=True)
    publish_dir.mkdir(parents=True)
    status = {"state": "running", "stage": "preflight", "started_utc": now(), "vizier_url": vizier_url,
              "workers": workers,
              "novelty_status": "not_established", "associations_accepted": 0}
    save(publish_dir / "status.json", status)
    budget = None
    provenance = None
    try:
        if vizier_url not in VIZIER_URLS:
            raise ValueError("Only the explicit CfA and CDS VizieR endpoints are supported")
        if type(workers) is not int or workers not in (1, 2, 3):
            raise ValueError("Vetting worker limit must be 1, 2 or 3")
        vet = load_vet()
        if set(vet.CORE) != CATALOGS:
            raise ValueError("Catalog scope changed from the three frozen cone catalogs")
        raw, candidates = validate_input(input_path, vet)
        (evidence / "input_candidates.csv").write_bytes(raw)
        provenance = {"schema": "open-space/roman-bounded-vetting/1",
                      "input_sha256": hashlib.sha256(raw).hexdigest(), "input_candidates": len(candidates),
                      "input_filename": input_path.name, "execution_revision": os.environ.get("GITHUB_SHA"),
                      "workflow_run_id": os.environ.get("GITHUB_RUN_ID"),
                      "code_sha256": {"run_vetting.py": sha(Path(__file__)),
                                      "vet_catalogs.py": sha(Path(vet.__file__)),
                                      "variable_catalog.py": sha(Path(vet.vc.__file__))},
                      "radius_arcsec": vet.RADIUS_ARCSEC, "catalogs": sorted(CATALOGS),
                      "vizier_url": vizier_url,
                      "max_response_read_bytes": QUERY_LIMIT, "total_response_budget_bytes": TOTAL_LIMIT,
                      "workers": workers, "timeout_seconds": 20, "bulk_catalogs_disabled": True,
                      "limitation": vet.LIMITATION}
        save(publish_dir / "provenance.json", provenance)
        budget = QueryBudget(vet.urlopen)
        recorder = recorder_type(vet)(evidence, timeout=20)
        original = (vet.vc.retrieve, vet.urlopen, vet.MAX_BYTES, vet.vc._tic_catalog, vet.vc.VIZIER)

        def no_bulk_catalog(*args, **kwargs):
            raise ValueError("Bulk TIC-indexed catalogs are disabled in this bounded run")

        args = types.SimpleNamespace(input=evidence / "input_candidates.csv", start=0, limit=None, workers=workers)
        try:
            vet.vc.retrieve, vet.urlopen = recorder.retrieve, budget.open
            vet.vc.VIZIER = vizier_url
            # The existing recorder reads MAX_BYTES+1 and rejects that last byte.
            # Setting this one byte below 1 MiB caps the entire read at 1 MiB.
            vet.MAX_BYTES = QUERY_LIMIT - 1
            vet.vc._tic_catalog = no_bulk_catalog
            status.update(stage="counterpart_queries", selected_candidates=len(candidates))
            save(publish_dir / "status.json", status)
            with (evidence / "execution.log").open("w") as log, redirect_stdout(log):
                result = vet.candidate_run(args, evidence, recorder)
        finally:
            vet.vc.retrieve, vet.urlopen, vet.MAX_BYTES, vet.vc._tic_catalog, vet.vc.VIZIER = original
        provenance.update(response_bytes_read=budget.read_bytes, response_reserved_upper_bound_bytes=budget.reserved,
                          requests_started=budget.requests,
                          configuration_sha256=sha(evidence / "configuration.json"),
                          source_evidence_sha256={str(path.relative_to(evidence)): sha(path)
                                                  for path in sorted((evidence / "sources").glob("*.json"))})
        status.update(state="completed" if result == 0 else "incomplete", stage="complete",
                      finished_utc=now(), query_exit_status=result,
                      scientific_status=("no_candidate_rows_no_queries" if not candidates else
                                         "counterpart_queries_complete" if result == 0 else "counterpart_queries_incomplete"),
                      response_bytes_read=budget.read_bytes, response_reserved_upper_bound_bytes=budget.reserved)
        publish(evidence, publish_dir, provenance, status)
        print(json.dumps(status, sort_keys=True), flush=True)
        return result
    except Exception as exc:
        status.update(state="failed", finished_utc=now(), error_type=type(exc).__name__, error=str(exc)[:500],
                      response_bytes_read=budget.read_bytes if budget else 0,
                      response_reserved_upper_bound_bytes=budget.reserved if budget else 0)
        if provenance is not None:
            provenance.update(response_bytes_read=budget.read_bytes if budget else 0,
                              response_reserved_upper_bound_bytes=budget.reserved if budget else 0)
            save(publish_dir / "provenance.json", provenance)
        save(publish_dir / "status.json", status)
        print(json.dumps(status, sort_keys=True), flush=True)
        return 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--publish-dir", type=Path, required=True)
    parser.add_argument("--vizier-url", choices=VIZIER_URLS, default=VIZIER_CFA)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=3)
    args = parser.parse_args()
    raise SystemExit(run(args.input.resolve(), args.run_dir.resolve(), args.publish_dir.resolve(), args.vizier_url, args.workers))
