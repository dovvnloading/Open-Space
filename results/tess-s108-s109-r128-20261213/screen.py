#!/usr/bin/env python3
"""Resume a discovery-first screen without changing the two-sector TESS algorithm.

Only discovery SNR >= 7 and >= 3 individually supported events can satisfy the
unchanged two-sector selection. Quiet exploratory targets therefore do not need
a validation download. Named controls always receive the full two-sector run.
All acquired products are SHA-256 pinned; unacquired validation products remain
explicitly marked. Per-target checkpoints retain failures for a later retry.

Read-only gate audit:
  python screen.py --validate-gate previous/evidence.json

Campaign:
  python screen.py --plan selection.json --cache FITS_CACHE --workers 8 \
    --output evidence.json --pinned-plan plan.json
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import copy
import hashlib
import json
from pathlib import Path
import platform
import sys

import astropy
import numpy as np

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY))
from open_space.tess import (  # noqa: E402
    ALGORITHM, assess, blind, enough, flatten, load_product, run_target,
)
from open_space.tess_archive import atomic_bytes  # noqa: E402

SCREEN_ALGORITHM = "unchanged-tess-discovery-necessary-condition-v1"
THRESHOLD_DISPOSITIONS = {"two_sector_periodic_dip", "periodic_dip_with_veto"}


def encoded(value):
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical_hash(value):
    return digest(json.dumps(value, sort_keys=True, separators=(",", ":"),
                             allow_nan=False).encode())


def necessary_discovery_pass(discovery):
    """Exactly the discovery-side necessary conditions in tess.search_pair."""
    return ((discovery.get("snr") or 0) >= 7
            and discovery.get("supported_events", 0) >= 3)


def validate_recorded_gate(path):
    raw = path.read_bytes()
    evidence = json.loads(raw)
    targets = evidence["targets"]
    exploration = [r for r in targets if r["role"] == "exploration"]
    required = [r for r in exploration if r["disposition"] in THRESHOLD_DISPOSITIONS]
    skipped = [r["tic_id"] for r in required
               if not necessary_discovery_pass(r.get("discovery", {}))]
    report = {"audit": "necessary discovery gate applied to frozen full-pair results",
              "evidence_sha256": digest(raw), "targets": len(targets),
              "exploratory_targets": len(exploration),
              "controls_always_full_pair": len(targets) - len(exploration),
              "exploratory_gate_passes": sum(necessary_discovery_pass(r.get("discovery", {}))
                                               for r in exploration),
              "full_pair_threshold_cases": len(required),
              "full_pair_threshold_tics": [r["tic_id"] for r in required],
              "full_pair_threshold_cases_that_would_be_skipped": skipped,
              "passed": not skipped,
              "scope": "Logical audit of recorded discovery measurements; no reprocessing or new archive access."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if skipped:
        raise ValueError("Discovery gate would skip a recorded full-pair threshold case")


def unacquired_product(product):
    result = copy.deepcopy(product)
    if result.get("sha256"):
        result["expected_sha256"] = result.pop("sha256")
    result.pop("bytes", None)
    result["acquisition_status"] = "not_acquired"
    return result


def pin_product(product, source):
    result = copy.deepcopy(product)
    result.update(sha256=source["sha256"], bytes=source["bytes"],
                  acquisition_status="acquired")
    result.pop("expected_sha256", None)
    return result


def process_target(target, cache):
    products = target["products"]
    tic = int(target["tic_id"])
    pinned = [unacquired_product(p) for p in products]
    result = {"schema_version": 1, "track": "tess", "algorithm": ALGORITHM,
              "screen_algorithm": SCREEN_ALGORITHM, "role": target["role"],
              "tic_id": tic, "sources": [], "pinned_products": pinned,
              "flags": [], "validation_status": "not_acquired"}
    stage = "discovery_acquisition"
    try:
        raw, source = load_product(products[0], cache, tic)
        pinned[0] = pin_product(products[0], source)
        result["sources"].append(source)
        result.update(ra_deg=source["ra_deg"], dec_deg=source["dec_deg"])
        stage = "discovery_measurement"
        discovery_curve = flatten(raw)
        result["binned_samples"] = [len(discovery_curve[0])]
        coverage_ok = bool(enough(discovery_curve))
        force_full = target["role"] != "exploration"
        gate = {"minimum_discovery_snr": 7, "minimum_supported_events": 3,
                "coverage_sufficient": coverage_ok, "control_forces_full_pair": force_full,
                "discovery_condition_passed": False,
                "validation_needed": force_full}
        result["discovery_gate"] = gate
        if coverage_ok:
            ephemeris = blind(discovery_curve)
            discovery = assess(discovery_curve, ephemeris)
            result.update(ephemeris=ephemeris, discovery=discovery)
            passed = necessary_discovery_pass(discovery)
            gate.update(discovery_condition_passed=passed,
                        discovery_snr=discovery["snr"],
                        supported_events=discovery["supported_events"],
                        validation_needed=force_full or passed)
        if not gate["validation_needed"]:
            result.update(
                disposition="below_discovery_threshold" if coverage_ok
                else "insufficient_discovery_coverage",
                screen_status="complete_discovery_only",
                validation_status="no_validation_needed",
                full_two_sector_measurement=False,
                interpretation="The unchanged discovery requirements for full-pair selection are not met; validation was not acquired.")
            return result
        stage = "validation_acquisition"
        _, validation_source = load_product(products[1], cache, tic)
        pinned[1] = pin_product(products[1], validation_source)
        result["sources"].append(validation_source)
        result["validation_status"] = "acquired"
        stage = "full_two_sector_measurement"
        full_target = {**target, "products": pinned}
        full = run_target(full_target, cache)
        full.update(screen_algorithm=SCREEN_ALGORITHM,
                    discovery_gate=gate, pinned_products=pinned,
                    screen_status="complete_full_pair", validation_status="acquired",
                    full_two_sector_measurement=True)
        # This assertion protects against inadvertently changing the necessary gate.
        if (not force_full and full["disposition"] in THRESHOLD_DISPOSITIONS
                and not necessary_discovery_pass(full.get("discovery", {}))):
            raise ValueError("Unexpected disagreement with the unchanged full-pair gate")
        return full
    except Exception as exc:
        result.update(disposition="acquisition_or_measurement_failed",
                      screen_status="retryable_error", full_two_sector_measurement=False,
                      error={"stage": stage, "type": type(exc).__name__,
                             "message": str(exc), "retryable": True})
        return result


def run_campaign(args):
    if not 1 <= args.workers <= 8:
        raise ValueError("workers must be between 1 and 8")
    if len({p.resolve() for p in (args.plan, args.output, args.pinned_plan)}) != 3:
        raise ValueError("Input plan, evidence output, and pinned output plan must be distinct files")
    plan_bytes = args.plan.read_bytes()
    plan = json.loads(plan_bytes)
    targets = plan["targets"]
    if not targets:
        raise ValueError("Plan contains no targets")
    ids = [int(t["tic_id"]) for t in targets]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate TICs in the input page are not supported")
    for target in targets:
        p = target["products"]
        if len(p) != 2 or p[0]["sector"] >= p[1]["sector"]:
            raise ValueError("Each target needs exactly two increasing sectors")
        if not target.get("role"):
            raise ValueError("Every target must declare its observational role")
    configuration = {
        "screen_algorithm": SCREEN_ALGORITHM, "measurement_algorithm": ALGORITHM,
        "input_plan_sha256": digest(plan_bytes),
        "screen_script_sha256": digest(Path(__file__).read_bytes()),
        "tess_source_sha256": digest((REPOSITORY / "open_space/tess.py").read_bytes()),
        "archive_source_sha256": digest((REPOSITORY / "open_space/tess_archive.py").read_bytes()),
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "astropy": astropy.__version__},
        "discovery_gate": {"minimum_snr": 7, "minimum_supported_events": 3,
                           "require_existing_enough_coverage": True,
                           "controls_always_full_pair": True},
    }
    configuration_hash = canonical_hash(configuration)
    checkpoint_dir = args.output.parent / (args.output.stem + ".checkpoints")
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    config_path = checkpoint_dir / "configuration.json"
    if config_path.exists():
        if json.loads(config_path.read_text()) != configuration:
            raise ValueError("Checkpoint configuration differs; use a new campaign output directory")
    else:
        atomic_bytes(config_path, encoded(configuration))
    results, pending, attempts = {}, [], {}
    for target in targets:
        tic = int(target["tic_id"])
        path = checkpoint_dir / f"tic-{tic}.json"
        attempt = 1
        if path.exists():
            checkpoint = json.loads(path.read_text())
            if (checkpoint["configuration_sha256"] != configuration_hash
                    or checkpoint["input_target_sha256"] != canonical_hash(target)):
                raise ValueError(f"Checkpoint identity differs for TIC {tic}")
            previous = checkpoint["result"]
            if previous["screen_status"] != "retryable_error":
                results[tic] = previous
                print(json.dumps({"tic_id": tic, "event": "checkpoint_reused",
                                  "disposition": previous["disposition"]}), flush=True)
                continue
            attempt = checkpoint["attempt"] + 1
        attempts[tic] = attempt
        pending.append(target)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(process_target, target, args.cache): target for target in pending}
        for future in as_completed(futures):
            target = futures[future]
            tic = int(target["tic_id"])
            result = future.result()
            checkpoint = {"checkpoint_schema_version": 1,
                          "configuration_sha256": configuration_hash,
                          "input_target_sha256": canonical_hash(target),
                          "attempt": attempts[tic], "result": result}
            atomic_bytes(checkpoint_dir / f"tic-{tic}.json", encoded(checkpoint))
            results[tic] = result
            print(json.dumps({"tic_id": tic, "event": "target_completed",
                              "completed": len(results), "total": len(targets),
                              "attempt": attempts[tic], "screen_status": result["screen_status"],
                              "disposition": result["disposition"],
                              "validation_status": result["validation_status"],
                              "error": result.get("error")}, allow_nan=False), flush=True)
    if set(results) != set(ids):
        raise RuntimeError("Incomplete target accounting; checkpoints are retained")
    ordered = [results[int(t["tic_id"])] for t in targets]
    pinned_plan = copy.deepcopy(plan)
    for target, result in zip(pinned_plan["targets"], ordered, strict=True):
        target["products"] = result["pinned_products"]
    pinned_plan["screening"] = {
        "algorithm": SCREEN_ALGORITHM, "input_plan_sha256": digest(plan_bytes),
        "unacquired_products": "No measured SHA-256 is claimed for acquisition_status=not_acquired.",
    }
    pinned_bytes = encoded(pinned_plan)
    atomic_bytes(args.pinned_plan, pinned_bytes)
    failures = sum(r["screen_status"] == "retryable_error" for r in ordered)
    evidence = {
        "schema_version": 1, "track": "tess", "algorithm": ALGORITHM,
        "screen_algorithm": SCREEN_ALGORITHM, "plan_sha256": digest(pinned_bytes),
        "input_plan_sha256": digest(plan_bytes), "configuration": configuration,
        "status": "needs_retry" if failures else "complete",
        "targets": ordered,
        "dispositions": dict(Counter(r["disposition"] for r in ordered)),
        "screen_statuses": dict(Counter(r["screen_status"] for r in ordered)),
        "coverage": {"planned_targets": len(targets), "recorded_targets": len(ordered),
                     "exploratory_targets": sum(t["role"] == "exploration" for t in targets),
                     "retryable_errors": failures,
                     "products_acquired": sum(p["acquisition_status"] == "acquired"
                                               for r in ordered for p in r["pinned_products"]),
                     "products_not_acquired": sum(p["acquisition_status"] == "not_acquired"
                                                   for r in ordered for p in r["pinned_products"])},
        "interpretation": "Discovery-only failures cannot pass the unchanged two-sector rule. They are not full two-sector nondetections or claims that a target lacks planets.",
    }
    atomic_bytes(args.output, encoded(evidence))
    print(json.dumps({"event": "campaign_completed", "status": evidence["status"],
                      "output": str(args.output), "pinned_plan": str(args.pinned_plan),
                      "coverage": evidence["coverage"],
                      "dispositions": evidence["dispositions"]}, allow_nan=False), flush=True)
    return 1 if failures else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--pinned-plan", type=Path)
    parser.add_argument("--validate-gate", type=Path)
    args = parser.parse_args()
    if args.validate_gate:
        validate_recorded_gate(args.validate_gate)
        return 0
    if any(getattr(args, name) is None for name in ("plan", "cache", "output", "pinned_plan")):
        parser.error("campaign requires --plan, --cache, --output, and --pinned-plan")
    return run_campaign(args)


if __name__ == "__main__":
    sys.exit(main())
