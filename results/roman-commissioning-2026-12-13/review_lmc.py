#!/usr/bin/env python3
"""Compose a deterministic review from bounded LMC and counterpart summaries.

Only summary.json, candidates.csv and catalog_triage.csv are read. No receipts,
source ledgers, catalogs or network services are accessed. Supply --vetting runs
oldest to newest. For each candidate/catalog, the latest successful lookup wins;
a subsequent failed attempt remains visible and never erases earlier success.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
JSON_CAP = 64 * 1024
CSV_CAP = 256 * 1024
ROW_CAP = 25
SUCCESS = {"matches", "empty_success"}
TIERS = {"repeated_primary_pair": "strict_repeat",
         "not_recovered_primary_pair": "flag_sensitive",
         "opposite_sign_primary_pair": "flag_sensitive",
         "inconclusive_coverage_or_calibration": "inconclusive"}
REQUIRED = {"candidate_id", "ra_deg", "dec_deg", "reference_row", "reference_label", "reference_product",
            "block_a", "block_b", "discovery_delta_mag", "discovery_error_mag", "discovery_score",
            "validation_delta_mag", "validation_error_mag", "validation_score", "zero_jump_status"}


def read_bounded(path, limit):
    if path.is_symlink() or path.stat().st_size > limit:
        raise ValueError(f"Not a bounded ordinary input: {path}")
    with path.open("rb") as handle:
        raw = handle.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"Input exceeded byte cap: {path}")
    return raw


def fingerprint(raw):
    return {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def read_summary(path):
    raw = read_bounded(path, JSON_CAP)
    value = json.loads(raw)
    if not isinstance(value, dict):
        raise ValueError(f"Expected a summary object: {path}")
    return value, fingerprint(raw)


def read_csv(path):
    raw = read_bounded(path, CSV_CAP)
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""))
    fields = reader.fieldnames or []
    if len(fields) != len(set(fields)) or not {"candidate_id", "ra_deg", "dec_deg"}.issubset(fields):
        raise ValueError(f"Invalid identity columns: {path}")
    rows, seen = [], set()
    for row in reader:
        if len(rows) >= ROW_CAP:
            raise ValueError(f"Input exceeds {ROW_CAP} rows: {path}")
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"Malformed CSV row: {path}")
        key = row["candidate_id"].strip()
        if not key or key in seen or key != row["candidate_id"]:
            raise ValueError(f"Empty, duplicate or noncanonical candidate ID: {path}")
        seen.add(key)
        coordinates(row)
        rows.append(row)
    return fields, rows, fingerprint(raw)


def coordinates(row):
    ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
    if not (math.isfinite(ra) and math.isfinite(dec) and 0 <= ra < 360 and -90 <= dec <= 90):
        raise ValueError(f"Invalid coordinates for {row['candidate_id']}")
    return ra, dec


def run_path(path):
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return resolved.as_posix()


def query_result(row, catalog):
    status = row[catalog + "_status"].strip() or "not_queried"
    result = {"status": status, "matches": None, "nearest_arcsec": None}
    if status in SUCCESS:
        count = int(row[catalog + "_matches"])
        nearest = row[catalog + "_nearest_arcsec"].strip()
        if status == "matches":
            if count <= 0 or not nearest:
                raise ValueError("A successful matched lookup needs a positive count and separation")
            distance = float(nearest)
            if not math.isfinite(distance) or distance < 0:
                raise ValueError("Invalid successful counterpart separation")
        else:
            if count != 0 or nearest:
                raise ValueError("An empty successful lookup must have zero matches and no separation")
            distance = None
        result.update(matches=count, nearest_arcsec=distance)
    return result


def compose(lmc, vetting):
    lmc_summary, lmc_summary_hash = read_summary(lmc / "summary.json")
    fields, candidates, candidate_hash = read_csv(lmc / "candidates.csv")
    if not REQUIRED.issubset(fields):
        raise ValueError("LMC candidate packet lacks required identity, photometry or sensitivity columns")
    if lmc_summary.get("candidate_records") != len(candidates):
        raise ValueError("Candidate packet is truncated or disagrees with the source summary")
    identities = {row["candidate_id"]: coordinates(row) for row in candidates}
    sources = [{"source_id": "lmc", "run_path": run_path(lmc),
                "files": {"summary.json": lmc_summary_hash, "candidates.csv": candidate_hash}}]
    best, latest = {}, {}
    histories = {key: [] for key in identities}
    catalogs = set()
    for index, directory in enumerate(vetting, start=1):
        summary, summary_hash = read_summary(directory / "summary.json")
        columns, rows, triage_hash = read_csv(directory / "catalog_triage.csv")
        current_catalogs = sorted(name[:-7] for name in columns if name.endswith("_status") and
                                  name[:-7] + "_matches" in columns and name[:-7] + "_nearest_arcsec" in columns)
        if not current_catalogs:
            raise ValueError("Vetting packet contains no catalog outcome columns")
        if summary.get("completed_source_records") != len(rows):
            raise ValueError("Vetting packet row count disagrees with its summary")
        if not len(rows) <= summary.get("selected_candidates", -1) <= len(candidates):
            raise ValueError("Vetting selection is inconsistent with the primary candidate set")
        catalogs.update(current_catalogs)
        source_id = f"vetting_{index}"
        source = {"source_id": source_id, "run_path": run_path(directory),
                  "updated_at_utc": summary.get("updated_at_utc"),
                  "selected_candidates": summary["selected_candidates"], "completed_source_records": len(rows),
                  "files": {"summary.json": summary_hash, "catalog_triage.csv": triage_hash}}
        sources.append(source)
        for row in rows:
            key = row["candidate_id"]
            if key not in identities or any(not math.isclose(a, b, abs_tol=1e-8, rel_tol=0)
                                            for a, b in zip(coordinates(row), identities.get(key, (0, 0)))):
                raise ValueError(f"Vetting candidate identity or coordinates changed: {key}")
            history = {"source_id": source_id, "catalog_statuses": {}}
            for catalog in current_catalogs:
                result = {**query_result(row, catalog), "source_id": source_id,
                          "run_path": source["run_path"], "evidence_file": row.get("evidence_file", "")}
                latest[key, catalog] = result
                history["catalog_statuses"][catalog] = result["status"]
                if result["status"] in SUCCESS:
                    best[key, catalog] = result
            histories[key].append(history)
    catalogs = sorted(catalogs)
    added = ["screen_novelty_status", "quality_tier", "catalog_disposition", "catalog_queries_complete",
             "successful_catalog_queries", "required_catalog_queries", "query_sources", "query_attempts"]
    for catalog in catalogs:
        added.extend(catalog + suffix for suffix in ("_status", "_matches", "_nearest_arcsec", "_latest_attempt_status"))
    if set(fields) & set(added):
        raise ValueError("Source candidate columns conflict with composed-review columns")
    output_fields = fields + (["novelty_status"] if "novelty_status" not in fields else []) + added
    output, preserved_successes = [], 0
    for original in candidates:
        row = dict(original)
        key = row["candidate_id"]
        if row["zero_jump_status"] not in TIERS:
            raise ValueError(f"Unknown strict-flag sensitivity outcome: {key}")
        row.update(screen_novelty_status=row.get("novelty_status", ""), novelty_status="not_established",
                   quality_tier=TIERS[row["zero_jump_status"]])
        successful, matches, query_sources = 0, 0, {}
        for catalog in catalogs:
            recent = latest.get((key, catalog), {"status": "not_queried"})
            chosen = best.get((key, catalog), recent)
            good = chosen["status"] in SUCCESS
            successful += good
            matches += chosen.get("matches", 0) or 0
            preserved_successes += bool(good and recent["status"] not in SUCCESS)
            row[catalog + "_status"] = chosen["status"]
            row[catalog + "_matches"] = chosen["matches"] if good else ""
            row[catalog + "_nearest_arcsec"] = chosen.get("nearest_arcsec") if good and chosen.get("nearest_arcsec") is not None else ""
            row[catalog + "_latest_attempt_status"] = recent["status"]
            query_sources[catalog] = {name: chosen.get(name) for name in ("source_id", "run_path", "evidence_file")}
        complete = bool(catalogs) and successful == len(catalogs)
        disposition = ("possible_known_variable_counterparts" if matches else "no_match_in_completed_queries") if complete else (
            "incomplete_with_counterpart_proposals" if matches else "incomplete_queries")
        row.update(catalog_disposition=disposition, catalog_queries_complete=complete,
                   successful_catalog_queries=successful, required_catalog_queries=len(catalogs),
                   query_sources=json.dumps(query_sources, sort_keys=True, separators=(",", ":")),
                   query_attempts=json.dumps(histories[key], sort_keys=True, separators=(",", ":")))
        output.append(row)
    complete_count = sum(row["catalog_queries_complete"] for row in output)
    summary = {"schema": "open-space/roman-lmc-review/1", "candidate_records": len(output),
               "source_scientific_status": lmc_summary.get("scientific_status"),
               "source_campaign_candidate_count": lmc_summary.get("candidate_sources"),
               "reference_sources": lmc_summary.get("reference_sources"),
               "screened_sources": lmc_summary.get("screened_sources"),
               "quality_tier_counts": dict(Counter(row["quality_tier"] for row in output)),
               "catalog_disposition_counts": dict(Counter(row["catalog_disposition"] for row in output)),
               "catalogs": catalogs, "complete_catalog_sources": complete_count,
               "incomplete_catalog_sources": len(output) - complete_count,
               "successful_catalog_queries": sum(row["successful_catalog_queries"] for row in output),
               "required_catalog_queries": len(output) * len(catalogs),
               "successful_queries_preserved_after_later_failure": preserved_successes,
               "catalog_coverage": {catalog: dict(Counter(row[catalog + "_status"] for row in output)) for catalog in catalogs},
               "attempt_order": "--vetting arguments supplied oldest to newest",
               "merge_policy": "Latest successful per-candidate per-catalog lookup; later failures remain visible without erasing earlier success.",
               "novelty_status": "not_established", "association_policy": "Coordinate-only counterpart proposals; no association automatically accepted.",
               "coverage_limit": "Completed lookup coverage applies only to the supplied catalog queries. OGLE, literature, image vetting and survey completeness remain unestablished.",
               "source_path_basis": "Campaign-relative paths where possible; external inputs use absolute paths.",
               "sources": sources}
    return output_fields, output, summary


def write_review(output, fields, rows, summary):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    raw = buffer.getvalue().encode()
    if len(raw) > CSV_CAP:
        raise ValueError("Composed review exceeds the compact CSV budget")
    summary = {**summary, "review_csv_sha256": hashlib.sha256(raw).hexdigest()}
    report = (json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if len(report) > JSON_CAP:
        raise ValueError("Composed summary exceeds the JSON budget")
    output.mkdir(parents=True, exist_ok=True)
    for name, body in (("LMC_REVIEW.csv", raw), ("review_summary.json", report)):
        temporary = output / (name + ".partial")
        temporary.write_bytes(body)
        temporary.replace(output / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lmc", type=Path, required=True)
    parser.add_argument("--vetting", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    fields, rows, summary = compose(args.lmc, args.vetting)
    write_review(args.output, fields, rows, summary)
    print(json.dumps({key: summary[key] for key in ("candidate_records", "quality_tier_counts",
                     "complete_catalog_sources", "incomplete_catalog_sources", "novelty_status")}, sort_keys=True))


if __name__ == "__main__":
    main()
