#!/usr/bin/env python3
"""Verify this recovery checkpoint offline, reading only seven small JSON files.

This verifies metadata integrity, not source photometry or observational inputs.
It never follows inventory/product URLs or opens catalogs, receipts or datasets.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MAX_BYTES = 16_384
EVIDENCE_FILES = (
    "acquisition_summary.json",
    "cosmos_config.json",
    "lmc/acquisition_summary.json",
    "lmc/screen_config.initial.json",
    "lmc/screen_config.json",
    "cosmos-catalog-reference/field_reference.json",
)


def read_small(path):
    """Reject oversized files before opening, and bound the read against races."""
    if path.is_symlink() or path.stat().st_size > MAX_BYTES:
        raise ValueError(f"Not an ordinary bounded metadata file: {path.name}")
    with path.open("rb") as stream:
        raw = stream.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError(f"Metadata exceeded {MAX_BYTES} bytes: {path.name}")
    return raw


def verify(root=ROOT):
    checkpoint = json.loads(read_small(root / "checkpoint.json"))
    pins = checkpoint["metadata_sha256"]
    if set(pins) != set(EVIDENCE_FILES):
        raise ValueError("Checkpoint must pin exactly the six allowed metadata files")
    metadata = {}
    for name in EVIDENCE_FILES:
        path = root / name
        if not path.resolve().is_relative_to(root.resolve()):
            raise ValueError("Metadata path leaves the campaign")
        raw = read_small(path)
        if hashlib.sha256(raw).hexdigest() != pins[name]:
            raise ValueError(f"Metadata checksum mismatch: {name}")
        metadata[name] = json.loads(raw)
    cosmos = metadata["acquisition_summary.json"]
    lmc = metadata["lmc/acquisition_summary.json"]
    recorded = checkpoint["recorded_acquisition"]
    expected = {
        "cosmos_inventory_datasets": cosmos["inventory_count"],
        "cosmos_skycell_catalogs": cosmos["skycell_catalog_count"],
        "cosmos_skycell_advertised_bytes": cosmos["skycell_catalog_advertised_bytes"],
        "lmc_selected": lmc["selected"], "lmc_retrieved": lmc["retrieved"],
        "lmc_failed": lmc["failed"], "lmc_bytes": lmc["bytes"],
    }
    if recorded != expected or lmc["selected"] != lmc["retrieved"] + lmc["failed"]:
        raise ValueError("Recorded acquisition counts disagree with the pinned summaries")
    if checkpoint["scientific_status"] != "screening_pending" or any(
        value is not None for value in checkpoint["observational_counts"].values()
    ):
        raise ValueError("This metadata-only checkpoint cannot establish observational counts")
    return {
        "snapshot_scope": "historical metadata recovery, not current observational status",
        "current_result_report": "RESULTS.md",
        "metadata_consistent": True,
        "metadata_files_verified": len(EVIDENCE_FILES),
        "scientific_status": checkpoint["scientific_status"],
        "observational_counts": checkpoint["observational_counts"],
        "observational_input_checksums_verified": False,
        "blockers": checkpoint["blockers"],
    }


if __name__ == "__main__":
    try:
        print(json.dumps(verify(), sort_keys=True))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise SystemExit(f"checkpoint verification failed: {exc}")
