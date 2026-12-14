#!/usr/bin/env python3
"""Record provisional Roman counterpart queries with exact, resumable receipts.

Run from a checkout; network requests are read-only and unauthenticated.
Examples:
  python results/roman-commissioning-2026-12-13/vet_catalogs.py candidates \
      results/roman-commissioning-2026-12-13/candidates.csv --output runs/roman-vetting
  python results/roman-commissioning-2026-12-13/vet_catalogs.py cosmos-field \
      --output results/roman-commissioning-2026-12-13/cosmos-catalog-reference

A successful empty query is not proof of novelty. The 2 arcsec cone retrieves
possible counterparts; no source association is automatically accepted. Gaia
positions are not propagated here. Use a new output directory to refresh failed
queries or query a changed input/selection; existing evidence is kept immutable.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import datetime as dt
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import threading
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from open_space import variable_catalog as vc  # noqa: E402
from open_space.tess_archive import atomic_bytes  # noqa: E402


CORE = tuple(vc.CONE_TABLES)
RADIUS_ARCSEC = 2.0
SCHEMA_VERSION = 1
MAX_BYTES = 16_000_000
LIMITATION = (
    "Coordinate-only counterpart proposals within 2 arcsec; Gaia proper motions "
    "not propagated to Roman epoch. OGLE, TNS, literature, completeness and "
    "pixel-level validation remain separate checks."
)


def utcnow():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def json_bytes(obj):
    return (json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n").encode()


def save_json(path, obj):
    atomic_bytes(Path(path), json_bytes(obj))


def git_revision():
    result = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=False
    )
    return result.stdout.strip() if result.returncode == 0 else None


def query_url(table, columns, ra, dec, radius, max_rows):
    # Match variable_catalog._cone exactly so its public API reuses these receipts.
    return vc.VIZIER + "?" + urlencode({
        "-source": table,
        "-c": f"{ra:.8f} {dec:+.8f}",
        "-c.rs": f"{radius:g}",
        "-out": columns,
        "-out.max": max_rows,
    })


class TransportRecorder:
    """Capture bytes before existing catalog parsing, including failed responses."""

    def __init__(self, output, timeout):
        self.output = Path(output).resolve()
        self.timeout = timeout
        self.guard = threading.Lock()
        self.locks = {}

    def relative(self, path):
        return str(Path(path).resolve().relative_to(self.output))

    def retrieve(self, url, cache, accept):
        key = digest(url.encode())
        cache = Path(cache)
        cache.mkdir(parents=True, exist_ok=True)
        raw_path = cache / f"{key}.response"
        receipt_path = cache / f"{key}.transport.json"
        with self.guard:
            lock = self.locks.setdefault(key, threading.Lock())
        with lock:
            if receipt_path.exists():
                receipt = json.loads(receipt_path.read_bytes())
                if receipt["query_url"] != url:
                    raise ValueError("Cached query identity mismatch")
                if receipt["transport_status"] != "ok":
                    raise ValueError(
                        "Preserved failed request; use a new output directory to retry: "
                        + receipt.get("error", "unknown transport error")
                    )
                raw = raw_path.read_bytes()
                if digest(raw) != receipt["response_sha256"]:
                    raise ValueError("Cached response checksum mismatch")
                return raw, raw_path
            if raw_path.exists():
                raise ValueError("Unreceipted cached bytes; use a new output directory")
            receipt = {
                "schema_version": SCHEMA_VERSION,
                "query_url": url,
                "request_method": "GET",
                "request_accept": accept,
                "requested_at_utc": utcnow(),
                "timeout_seconds": self.timeout,
                "transport_status": "error",
            }
            request = Request(url, headers={
                "Accept": accept,
                "User-Agent": "Open-Space-Roman-Research/0.1",
            })
            try:
                with urlopen(request, timeout=self.timeout) as response:
                    raw = response.read(MAX_BYTES + 1)
                    receipt["http_status"] = response.status
                    receipt["response_headers"] = {
                        name: response.headers[name]
                        for name in ("Content-Type", "Content-Length", "ETag", "Last-Modified")
                        if name in response.headers
                    }
                if len(raw) > MAX_BYTES:
                    receipt["body_truncated"] = True
                    atomic_bytes(raw_path.with_suffix(".oversize.response"), raw)
                    raise ValueError("Response exceeds 16 MB limit; query incomplete")
                atomic_bytes(raw_path, raw)
                receipt.update({
                    "transport_status": "ok",
                    "response_file": self.relative(raw_path),
                    "response_sha256": digest(raw),
                    "response_bytes": len(raw),
                })
                return raw, raw_path
            except HTTPError as exc:
                body = exc.read(MAX_BYTES + 1)
                failed_path = cache / f"{key}.http-error.response"
                atomic_bytes(failed_path, body)
                receipt.update({
                    "http_status": exc.code,
                    "error": str(exc),
                    "response_file": self.relative(failed_path),
                    "response_sha256": digest(body),
                    "response_bytes": len(body),
                    "body_truncated": len(body) > MAX_BYTES,
                })
                raise
            except (OSError, URLError, ValueError) as exc:
                receipt["error"] = str(exc)
                raise
            finally:
                receipt["finished_at_utc"] = utcnow()
                save_json(receipt_path, receipt)

    def receipt(self, url, cache):
        path = Path(cache) / (digest(url.encode()) + ".transport.json")
        if not path.exists():
            return {"transport_status": "not_recorded", "query_url": url}
        result = json.loads(path.read_bytes())
        return {"receipt_file": self.relative(path), **result}


def read_candidates(path):
    raw = Path(path).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    required = {"candidate_id", "ra_deg", "dec_deg"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError("CSV requires candidate_id, ra_deg and dec_deg columns")
    seen = set()
    candidates = []
    for index, row in enumerate(reader):
        if None in row or any(row[key] is None for key in required):
            raise ValueError(f"Malformed candidate CSV at row {index + 2}")
        candidate_id = row["candidate_id"].strip()
        if not candidate_id or candidate_id in seen:
            raise ValueError(f"Empty or duplicate candidate_id at row {index + 2}")
        seen.add(candidate_id)
        ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
        if not (math.isfinite(ra) and math.isfinite(dec) and 0 <= ra < 360 and -90 <= dec <= 90):
            raise ValueError(f"Invalid coordinates for {candidate_id}")
        value = (row.get("period_days") or "").strip()
        period = float(value) if value else None
        if period is not None and not (math.isfinite(period) and period > 0):
            raise ValueError(f"Invalid period_days for {candidate_id}")
        candidates.append({
            "candidate_id": candidate_id,
            "ra_deg": ra,
            "dec_deg": dec,
            "period_days": period,
            "input_row_number": index + 2,
        })
    return raw, candidates


def classify(result):
    statuses = [result[k]["status"] for k in CORE]
    count = sum(len(result[k].get("matches", [])) for k in CORE)
    complete = all(s == "ok" for s in statuses)
    if complete and count:
        return "possible_known_variable_counterparts"
    if complete:
        return "no_match_in_completed_queries"
    return "incomplete_with_counterpart_proposals" if count else "incomplete_queries"


def vet_one(candidate, output, recorder, config_hash):
    key = digest(candidate["candidate_id"].encode())
    evidence_path = output / "sources" / f"{key}.json"
    if evidence_path.exists():
        saved = json.loads(evidence_path.read_bytes())
        if saved["candidate"] != candidate or saved["configuration_sha256"] != config_hash:
            raise ValueError("Existing source evidence differs; use a new output directory")
        return saved
    cache = output / "receipts"
    result = vc.search(
        candidate["ra_deg"], candidate["dec_deg"], cache,
        radius_arcsec=RADIUS_ARCSEC, period_days=candidate["period_days"],
    )
    for name, (table, columns) in vc.CONE_TABLES.items():
        entry = result[name]
        url = query_url(
            table, columns, candidate["ra_deg"], candidate["dec_deg"],
            RADIUS_ARCSEC, vc.MAX_ROWS,
        )
        entry["transport"] = recorder.receipt(url, cache / "variable-catalog")
        if entry["status"] == "ok":
            entry["query_outcome"] = "matches" if entry["matches"] else "empty_success"
        else:
            entry["query_outcome"] = entry["status"]
        entry["counterpart_identification"] = "not_automatically_accepted"
    evidence = {
        "schema_version": SCHEMA_VERSION,
        "configuration_sha256": config_hash,
        "candidate": candidate,
        "completed_at_utc": utcnow(),
        "catalog_triage": classify(result),
        "novelty_status": "not_established",
        "limitation": LIMITATION,
        "evidence_file": str(evidence_path.relative_to(output)),
        "catalogs": result,
    }
    save_json(evidence_path, evidence)
    return evidence


def write_summary(output, results, selected_count):
    ordered = sorted(results, key=lambda r: r["candidate"]["input_row_number"])
    counts = {}
    for r in ordered:
        counts[r["catalog_triage"]] = counts.get(r["catalog_triage"], 0) + 1
    save_json(output / "summary.json", {
        "updated_at_utc": utcnow(),
        "selected_candidates": selected_count,
        "completed_source_records": len(ordered),
        "catalog_triage_counts": counts,
        "limitation": LIMITATION,
        "complete_selection": len(ordered) == selected_count,
    })
    text = io.StringIO(newline="")
    fields = ["candidate_id", "ra_deg", "dec_deg", "catalog_triage", "novelty_status"]
    fields += [f"{k}_{v}" for k in CORE for v in ("status", "matches", "nearest_arcsec")]
    fields += ["evidence_file"]
    writer = csv.DictWriter(text, fieldnames=fields)
    writer.writeheader()
    for r in ordered:
        row = {k: r["candidate"][k] for k in ("candidate_id", "ra_deg", "dec_deg")}
        row.update({k: r[k] for k in ("catalog_triage", "novelty_status", "evidence_file")})
        for k in CORE:
            entry = r["catalogs"][k]
            matches = entry.get("matches", [])
            row[f"{k}_status"] = entry["query_outcome"]
            row[f"{k}_matches"] = len(matches)
            row[f"{k}_nearest_arcsec"] = min(
                (m["separation_arcsec"] for m in matches), default=""
            )
        writer.writerow(row)
    atomic_bytes(output / "catalog_triage.csv", text.getvalue().encode())


def candidate_run(args, output, recorder):
    raw, all_candidates = read_candidates(args.input)
    selected = all_candidates[args.start:None if args.limit is None else args.start + args.limit]
    if not selected and (all_candidates or args.start):
        raise ValueError("Candidate selection is empty; check start and limit")
    config = {
        "schema_version": SCHEMA_VERSION,
        "input_sha256": digest(raw),
        "input_filename": Path(args.input).name,
        "input_candidates": len(all_candidates),
        "start": args.start,
        "limit": args.limit,
        "workers": args.workers,
        "selected_candidates": len(selected),
        "radius_arcsec": RADIUS_ARCSEC,
        "vizier_url": vc.VIZIER,
        "catalogs": vc.CONE_TABLES,
        "catalog_row_limit": vc.MAX_ROWS,
        "script_sha256": digest(Path(__file__).read_bytes()),
        "variable_catalog_sha256": digest(Path(vc.__file__).read_bytes()),
        "git_revision": git_revision(),
    }
    config_path = output / "configuration.json"
    if config_path.exists():
        previous = json.loads(config_path.read_bytes())
        # Frequent checkpoint commits must not prevent resuming identical bytes.
        # Code/input digests enforce identity; retain the original execution HEAD.
        current_identity = {k: v for k, v in config.items() if k != "git_revision"}
        prior_identity = {k: v for k, v in previous.items() if k != "git_revision"}
        if json_bytes(current_identity) != json_bytes(prior_identity):
            raise ValueError("Changed inputs/code/selection; choose a new output directory")
        config = previous
    config_hash = digest(json_bytes(config))
    save_json(config_path, config)
    results = []
    # A completed screen may legitimately produce a header-only candidates.csv.
    # Preserve that result without querying catalogs or implying a novelty test.
    if not selected:
        write_summary(output, results, 0)
        print(json.dumps({"selected": 0, "completed": 0, "status": "no_candidates"}), flush=True)
        return 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(vet_one, c, output, recorder, config_hash) for c in selected]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            write_summary(output, results, len(selected))
            print(json.dumps({
                "candidate_id": result["candidate"]["candidate_id"],
                "catalog_triage": result["catalog_triage"],
                "completed": len(results), "selected": len(selected),
            }), flush=True)
    return 2 if any(r["catalogs"]["status"] != "ok" for r in results) else 0


def field_run(output, recorder):
    """A compact reference cone, not a claim of full Roman footprint coverage."""
    field_tables = {
        **vc.CONE_TABLES,
        "gaia_sources": ("I/355/gaiadr3", "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag"),
    }
    report = {
        "schema_version": SCHEMA_VERSION,
        "field": "COSMOS documented commissioning center",
        "ra_deg": 150.21,
        "dec_deg": 2.28,
        "radius_arcsec": 1800.0,
        "max_rows_per_table": 10000,
        "center_source": (
            "https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/"
            "image-mosaics-datasets"
        ),
        "full_roman_footprint_coverage_established": False,
        "gaia_proper_motion_treatment": "retained_when_available_not_propagated",
        "gaia_reference_epoch_jyear": 2016.0,
        "gaia_epoch_basis": "RA_ICRS and DE_ICRS column descriptions in primary response",
        "catalogs": {},
    }
    previous_path = output / "field_reference.json"
    if previous_path.exists():
        previous = json.loads(previous_path.read_bytes())
        # Do not replace an archived success with a new error (or a fresh live
        # response) when its evidence files were lost between sessions.
        for name, entry in previous.get("catalogs", {}).items():
            if entry.get("status") not in {"ok", "possibly_truncated"}:
                continue
            transport = entry.get("transport", {})
            files = {"rows_file": entry.get("rows_file"),
                     "receipt_file": transport.get("receipt_file"),
                     "response_file": transport.get("response_file")}
            missing = [key for key, path in files.items() if not path or not (output / path).is_file()]
            if missing:
                raise ValueError(
                    f"Preserved field evidence incomplete for {name}: {', '.join(missing)}; "
                    "restore the archived files or use a new output directory"
                )
        # Incremental writes must retain entries not yet revisited in this run.
        report["catalogs"] = dict(previous.get("catalogs", {}))
        if previous.get("retry_failures"):
            report["retry_failures"] = list(previous["retry_failures"])
        prior = previous.get("prior_query_outcomes", [])
        for name, entry in previous.get("catalogs", {}).items():
            if entry.get("status") != "ok":
                prior.append({"catalog": name, **entry})
        if prior:
            report["prior_query_outcomes"] = prior
    cache = output / "receipts"
    failed = False
    report["last_attempt_status"] = "in_progress"
    for key, (table, columns) in field_tables.items():
        url = query_url(table, columns, 150.21, 2.28, 1800.0, 10000)
        entry = {"table": table, "query_url": url}
        try:
            raw, path = recorder.retrieve(url, cache, "text/tab-separated-values")
            rows, metadata = vc._parse_vizier(raw, table, columns)
            entry.update({
                "status": "possibly_truncated" if len(rows) >= 10000 else "ok",
                "rows": len(rows), "catalog_metadata": metadata,
            })
            stream = io.StringIO(newline="")
            writer = csv.DictWriter(stream, fieldnames=columns.split(","))
            writer.writeheader()
            writer.writerows(rows)
            csv_path = output / f"{key}.csv"
            atomic_bytes(csv_path, stream.getvalue().encode())
            entry["rows_file"] = csv_path.name
            entry["rows_sha256"] = digest(csv_path.read_bytes())
        except (OSError, URLError, ValueError) as exc:
            entry.update({"status": "error", "error": str(exc)})
        entry["transport"] = recorder.receipt(url, cache)
        failed |= entry["status"] != "ok"
        previous_entry = report["catalogs"].get(key, {})
        if entry["status"] == "error" and previous_entry.get("status") in {"ok", "possibly_truncated"}:
            report.setdefault("retry_failures", []).append({
                "catalog": key, "failed_at_utc": utcnow(), **entry,
            })
        else:
            report["catalogs"][key] = entry
        report["updated_at_utc"] = utcnow()
        save_json(output / "field_reference.json", report)
        print(json.dumps({"catalog": key, "status": entry["status"], "rows": entry.get("rows")}), flush=True)
    incomplete = failed or any(x["status"] != "ok" for x in report["catalogs"].values())
    report["last_attempt_status"] = "incomplete" if incomplete else "complete"
    save_json(previous_path, report)
    return 2 if incomplete else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    candidates = sub.add_parser("candidates")
    candidates.add_argument("input", type=Path)
    candidates.add_argument("--workers", type=int, choices=range(1, 9), default=3)
    candidates.add_argument("--start", type=int, default=0)
    candidates.add_argument("--limit", type=int)
    field = sub.add_parser("cosmos-field")
    for p in (candidates, field):
        p.add_argument("--output", type=Path, required=True)
        p.add_argument("--timeout", type=int, default=30)
    args = parser.parse_args()
    if not 1 <= args.timeout <= 60:
        parser.error("timeout must be between 1 and 60 seconds")
    if args.mode == "candidates" and (args.start < 0 or args.limit is not None and args.limit < 1):
        parser.error("start must be nonnegative and limit must be positive")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    recorder = TransportRecorder(output, args.timeout)
    original_retrieve = vc.retrieve
    # Parsing/ranking remains in the repository helper. Only transport capture changes.
    vc.retrieve = recorder.retrieve
    try:
        status = candidate_run(args, output, recorder) if args.mode == "candidates" else field_run(output, recorder)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"catalog vetting: {exc}\n")
    finally:
        vc.retrieve = original_retrieve
    raise SystemExit(status)


if __name__ == "__main__":
    main()
