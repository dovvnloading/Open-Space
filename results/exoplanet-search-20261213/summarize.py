#!/usr/bin/env python3
"""Rebuild this campaign's compact accounting from its deposited evidence.

This script summarizes already reviewed measurements. It does not classify planets,
perform a new search, access a live catalog, or replace any batch evidence.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
BATCHES = (
    "tess-r152-20261213",
    "tess-s108-s109-20261213",
    "tess-s108-s109-r128-20261213",
)
SOURCE_COMMIT = "9738e0ee98e5619601d3c6c0c07b9c385a9acc2d"
TRIGGER_LABELS = {"two_sector_periodic_dip", "periodic_dip_with_veto"}
FIRST_PAGE_REVIEW = {
    25118964: (
        "broad_variability_not_clean_transit",
        "Broad smooth modulation repeats in both sectors; inversion passes and the "
        "discovery-trained sinusoid predicts validation better than the box. "
        "Physical source and variability mechanism remain unclassified.",
    ),
    149215262: (
        "six_cycle_alias_of_smooth_variability",
        "The selected 0.998645-day box is about six cycles of the "
        "discovery-selected 0.166514-day oscillation; the shorter signal predicts "
        "both SAP and PDCSAP validation flux and inversion passes. No new planet retained.",
    ),
    349902873: (
        "secondary_veto_with_shorter_period_variability",
        "Validation has a half-phase dip deeper than the selected primary and "
        "triggers the original secondary veto. A 0.493494-day oscillation also "
        "predicts later data. Physical type and source location remain unclassified.",
    ),
}


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def load_json(path: Path):
    def nonfinite(value):
        raise ValueError(f"Non-finite JSON value {value} in {path}")
    return json.loads(path.read_text(), parse_constant=nonfinite)


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    parser.add_argument(
        "--check-fits", type=Path,
        help="Optionally verify all acquired source bytes in this existing cache; no download.",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    products: dict[str, dict] = {}
    all_rows: list[dict] = []
    batch_summaries = []
    seen_exploration = set()
    reused_control = None
    injection_trials = []
    input_receipts = []

    for batch in BATCHES:
        folder = RESULTS / batch
        evidence = load_json(folder / "evidence.json")
        plan = load_json(folder / "plan.json")
        selection = load_json(folder / "selection.json")
        catalog = load_json(folder / "planet-catalog.json")
        assert digest(folder / "plan.json") == evidence["plan_sha256"], batch
        for filename in ("selection.json", "plan.json", "evidence.json", "screening.csv", "planet-catalog.json"):
            input_receipts.append({
                "path": f"../{batch}/{filename}",
                "sha256": digest(folder / filename),
            })
        with (folder / "screening.csv").open(newline="") as handle:
            reviewed_rows = {int(row["tic_id"]): row for row in csv.DictReader(handle)}
        selected = {int(target["tic_id"]): target for target in selection["targets"]}
        pinned = {int(target["tic_id"]): target for target in plan["targets"]}
        assert len(reviewed_rows) == len(evidence["targets"]) == len(selected)
        assert set(selected) == set(pinned) == set(reviewed_rows)
        assert set(selected) == {int(tic) for tic in catalog["targets"]}
        rank_by_tic = {
            int(target["tic_id"]): selection["selection"]["offset"] + i
            for i, target in enumerate(
                target for target in selection["targets"] if target["role"] == "exploration"
            )
        }
        exploration = []
        batch_products = set()
        batch_injections = evidence.get("injection_controls", {})
        for trial in batch_injections.get("trials", []):
            injection_trials.append({
                "batch": batch,
                "background_tic": batch_injections["background_tic"],
                **trial,
            })

        for target in evidence["targets"]:
            tic = int(target["tic_id"])
            role = target["role"]
            review = reviewed_rows[tic]
            sources = target["sources"]
            pinned_sources = {p["filename"]: p for p in pinned[tic]["products"]}
            for source in sources:
                filename = source["filename"]
                assert source["sha256"] == pinned_sources[filename]["sha256"]
                assert source["bytes"] == pinned_sources[filename]["bytes"]
                batch_products.add(filename)
                identity = {
                    key: source[key] for key in (
                        "filename", "tic_id", "sector", "uri", "sha256", "bytes",
                        "valid_cadences", "total_cadences",
                    )
                }
                if filename in products:
                    previous = products[filename]
                    assert all(previous[key] == value for key, value in identity.items())
                    previous["batches"].append(batch)
                else:
                    products[filename] = {**identity, "role": role, "batches": [batch]}

            if role == "exploration":
                assert tic not in seen_exploration, f"Duplicate exploration TIC {tic}"
                seen_exploration.add(tic)
                exploration.append(target)
            else:
                assert role == "known_control"
                control_identity = {
                    "tic_id": tic,
                    "ephemeris": target["ephemeris"],
                    "source_hashes": [source["sha256"] for source in sources],
                    "discovery": target["discovery"],
                    "validation": target["validation"],
                }
                if reused_control is not None:
                    assert control_identity == reused_control
                    continue
                reused_control = control_identity

            disposition = target["disposition"]
            if batch == BATCHES[0]:
                if role == "known_control":
                    reviewed, note = (
                        "known_planet_control",
                        "WASP-18 b control; same two source files reused across all three batches.",
                    )
                elif tic in FIRST_PAGE_REVIEW:
                    reviewed, note = FIRST_PAGE_REVIEW[tic]
                else:
                    reviewed, note = (
                        "below_two_sector_threshold",
                        "No qualifying selected signal under the frozen detector; not an absence-of-planets claim.",
                    )
            else:
                reviewed, note = review["reviewed_disposition"], review["review_note"]
                assert reviewed and note
                assert review["retained_new_planet_candidate"].lower() == "false"

            eph = target.get("ephemeris", {})
            discovery = target.get("discovery", {})
            validation = target.get("validation", {})
            invert = target.get("inverted_flux_control", {})
            full_pair = len(sources) == 2
            assert full_pair == bool(validation), (batch, tic)
            input_products = selected[tic]["products"]
            row = {
                "batch": batch,
                "sequence_rank": rank_by_tic.get(tic, ""),
                "tic_id": tic,
                "role": role,
                "discovery_sector": input_products[0]["sector"],
                "planned_validation_sector": input_products[1]["sector"],
                "full_two_sector_measurement": full_pair,
                "validation_acquired": full_pair,
                "period_days": eph.get("period_days", ""),
                "epoch_btjd": eph.get("epoch_btjd", ""),
                "trial_duration_hours": eph["duration_days"] * 24 if eph else "",
            }
            for name, measurement in (("discovery", discovery), ("validation", validation)):
                depth = measurement.get("depth")
                depth_error = measurement.get("depth_err")
                row.update({
                    f"{name}_depth_ppm": depth * 1e6 if depth is not None else "",
                    f"{name}_depth_err_ppm": depth_error * 1e6 if depth_error is not None else "",
                    f"{name}_depth_over_error": measurement.get("snr", ""),
                    f"{name}_supported_events": measurement.get("supported_events", ""),
                    f"{name}_covered_events": measurement.get("covered_events", ""),
                })
            row.update({
                "raw_disposition": disposition,
                "raw_flags": ";".join(target.get("flags", [])),
                "inverted_flux_disposition": invert.get("disposition", ""),
                "inverted_flux_period_days": invert.get("period_days", ""),
                "nasa_exact_tic_entries": ";".join(
                    f"{entry['table']}:{entry['object']}:{entry.get('archive_disposition') or ''}:P={entry.get('period_days')}"
                    for entry in catalog["targets"][str(tic)]
                ),
                "nasa_snapshot": f"../{batch}/planet-catalog.json",
                "reviewed_disposition": reviewed,
                "retained_new_planet_candidate": False,
                "review_note": note,
                "batch_report": f"../{batch}/README.md",
                "batch_evidence": f"../{batch}/evidence.json",
            })
            all_rows.append(row)

        selection_info = selection["selection"]
        assert len(exploration) == selection_info["limit"]
        batch_summaries.append({
            "batch": batch,
            "discovery_sector": selection_info["search_sector"],
            "validation_sector": selection_info["validation_sector"],
            "first_rank": selection_info["offset"],
            "last_rank": selection_info["offset"] + selection_info["limit"] - 1,
            "exploration_targets": len(exploration),
            "full_two_sector_exploration_targets": sum(len(t["sources"]) == 2 for t in exploration),
            "discovery_only_exploration_targets": sum(len(t["sources"]) == 1 for t in exploration),
            "exploration_dispositions": dict(Counter(t["disposition"] for t in exploration)),
            "acquired_products_including_reused_control": len(batch_products),
            "acquired_bytes_including_reused_control": sum(products[f]["bytes"] for f in batch_products),
            "valid_native_cadences_including_reused_control": sum(products[f]["valid_cadences"] for f in batch_products),
            "injection_trials": len(batch_injections.get("trials", [])),
            "injections_recovered": sum(t["recovered"] for t in batch_injections.get("trials", [])),
            "acquisition_errors": evidence.get("coverage", {}).get("retryable_errors", 0),
        })

    assert len(seen_exploration) == 416
    assert len(all_rows) == 417
    assert len(products) == 606
    assert len(injection_trials) == 18
    assert reused_control is not None
    if args.check_fits:
        for filename, product in products.items():
            path = args.check_fits / filename
            assert path.stat().st_size == product["bytes"], filename
            assert digest(path) == product["sha256"], filename

    exploration_rows = [row for row in all_rows if row["role"] == "exploration"]
    trigger_rows = [row for row in exploration_rows if row["raw_disposition"] in TRIGGER_LABELS]
    assert len(trigger_rows) == 33
    summary = {
        "schema_version": 1,
        "campaign": "exoplanet-search-20261213",
        "campaign_date_america_new_york": "2026-12-13",
        "data_retrieval_utc_date": "2026-12-14",
        "source_repository": "https://github.com/dovvnloading/Open-Space",
        "source_commit": SOURCE_COMMIT,
        "outcome": "No previously unreported planet candidate established in this bounded sample.",
        "unique_exploration_targets": len(exploration_rows),
        "unique_known_control_targets": 1,
        "full_two_sector_exploration_targets": sum(row["full_two_sector_measurement"] for row in exploration_rows),
        "discovery_only_exploration_targets": sum(not row["full_two_sector_measurement"] for row in exploration_rows),
        "unique_acquired_fits_including_control": len(products),
        "unique_acquired_bytes_including_control": sum(p["bytes"] for p in products.values()),
        "unique_valid_native_cadences_including_control": sum(p["valid_cadences"] for p in products.values()),
        "unique_native_cadences_before_quality_cuts_including_control": sum(p["total_cadences"] for p in products.values()),
        "exploration_dispositions": dict(Counter(row["raw_disposition"] for row in exploration_rows)),
        "threshold_triggers_in_exploration": len(trigger_rows),
        "reviewed_trigger_dispositions": dict(Counter(row["reviewed_disposition"] for row in trigger_rows)),
        "retained_new_planet_candidates": 0,
        "acquisition_errors": sum(b["acquisition_errors"] for b in batch_summaries),
        "injection_trials": len(injection_trials),
        "injections_recovered": sum(t["recovered"] for t in injection_trials),
        "distinct_injection_backgrounds": sorted({t["background_tic"] for t in injection_trials}),
        "known_control": {
            "tic_id": reused_control["tic_id"],
            "name": "WASP-18 b",
            "period_days": reused_control["ephemeris"]["period_days"],
            "discovery_depth_ppm": reused_control["discovery"]["depth"] * 1e6,
            "validation_depth_ppm": reused_control["validation"]["depth"] * 1e6,
            "unique_source_count": 2,
            "reused_across_batches": True,
        },
        "next_unsearched_ranks": {"sectors_1_2": 184, "sectors_108_109": 384},
        "selection_seed": "open-space-tess-v1",
        "batches": batch_summaries,
        "input_receipts": input_receipts,
        "generator_sha256": digest(Path(__file__)),
        "interpretation_limits": [
            "TIC apertures can contain multiple stars; source localization was not established.",
            "The 228 discovery-only cases have no measured validation result.",
            "One discovery-only target had insufficient discovery coverage.",
            "Raw no-veto passes and catalog misses are not new planet identifications.",
            "The repeated control uses identical source bytes; injections use only two backgrounds.",
            "Follow-up reuses the observed data; predictive scores and depth/error are not discovery probabilities.",
            "This screen does not establish absence of other planets, occurrence rates, or survey completeness.",
        ],
    }
    (args.output / "search-summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    write_csv(args.output / "screening.csv", all_rows)
    write_csv(args.output / "trigger-review.csv", trigger_rows)
    product_rows = [
        {**product, "batches": ";".join(product["batches"])}
        for filename, product in sorted(products.items())
    ]
    write_csv(args.output / "source-products.csv", product_rows)
    print(json.dumps({
        "exploration_targets": len(exploration_rows),
        "full_pairs": summary["full_two_sector_exploration_targets"],
        "discovery_only": summary["discovery_only_exploration_targets"],
        "unique_fits": len(products),
        "valid_native_cadences": summary["unique_valid_native_cadences_including_control"],
        "triggers": len(trigger_rows),
        "raw_dispositions": summary["exploration_dispositions"],
        "output": str(args.output),
        "all_cached_fits_checked": bool(args.check_fits),
    }, indent=2))


if __name__ == "__main__":
    main()
