#!/usr/bin/env python3
"""Inspect only the footer of the one COSMOS product that failed projection.

The existing runner verifies the frozen plan before any network request. Two
exact HTTP ranges read at most 512 KiB in total; no column chunks are requested.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import struct
from urllib.parse import urlencode

from lmc import probe_schema as ranges
import run_cosmos as runner


ROOT = Path(__file__).resolve().parent
PRODUCT = "r01049_p_v01001001002002_149p03x32y42_f158_cat.parquet"
MAX_METADATA = 512 * 1024
MAX_OUTPUT = 8 * 1024
APERTURE_COLUMNS = ("aper04_flux", "aper04_flux_err", "aper08_flux", "aper08_flux_err")
SCHEMA = "open-space/roman-cosmos-parquet-schema-probe/1"


def fetch_footer(url, total, timeout=30):
    """Reuse the strict Range reader, counting the trailer in the byte cap."""
    if type(total) is not int or total < 12:
        raise ValueError("Invalid frozen product length")
    trailer = ranges.exact_range(url, total - 8, total - 1, total, timeout)
    if trailer[4:] != b"PAR1":
        raise ValueError("Product does not have an unencrypted Parquet trailer")
    length = struct.unpack("<I", trailer[:4])[0]
    if not 0 < length <= min(MAX_METADATA - 8, total - 12):
        raise ValueError("Footer and trailer exceed the 512 KiB metadata budget or product length")
    footer = ranges.exact_range(url, total - 8 - length, total - 9, total, timeout)
    return footer, trailer


def metadata_summary(footer, trailer):
    import pyarrow.parquet as pq

    parquet = pq.ParquetFile(io.BytesIO(b"PAR1" + footer + trailer))
    schema = parquet.schema_arrow
    names = schema.names
    if len(names) > 256 or len(set(names)) != len(names):
        raise ValueError("Unexpected column count or duplicate names in metadata")
    units = {}
    for field in schema:
        if len(field.name.encode("utf-8")) > 128:
            raise ValueError("Oversized column name in metadata")
        unit = (field.metadata or {}).get(b"unit")
        if unit is not None and len(unit) > 128:
            raise ValueError(f"Oversized unit metadata: {field.name}")
        units[field.name] = None if unit is None else unit.decode("utf-8", errors="backslashreplace")
    metadata = schema.metadata or {}
    mission = {}
    for key in ranges.META_KEYS:
        value = metadata.get(key.encode())
        if value is not None and len(value) > 256:
            raise ValueError(f"Oversized mission metadata: {key}")
        mission[key] = None if value is None else value.decode("utf-8", errors="backslashreplace")
    count = parquet.metadata.num_rows
    return {"parquet_rows": count, "empty_catalog": count == 0,
            "parquet_columns": len(names), "parquet_row_groups": parquet.metadata.num_row_groups,
            "column_names": names, "field_units": units, "mission_metadata": mission,
            "missing_aperture_columns": [name for name in APERTURE_COLUMNS if name not in units]}


def probe(source=ROOT, timeout=30):
    plan = runner.frozen_plan(source)
    products = [product for product in plan["products"] if product["filename"] == PRODUCT]
    if len(products) != 1:
        raise ValueError("Expected exactly the fixed failing product in the validated COSMOS plan")
    total = int(products[0]["size"])
    plan_hash = runner.sha(source / "cosmos_catalog_plan.json")
    url = ranges.API + "?" + urlencode({"product_name": PRODUCT})
    footer, trailer = fetch_footer(url, total, timeout)
    return {"schema": SCHEMA, "status": "ok", "product": PRODUCT,
            "expected_product_bytes": total, "plan_sha256": plan_hash,
            "frozen_plan_products": runner.EXPECTED_PRODUCTS,
            "frozen_plan_expected_bytes": runner.EXPECTED_BYTES,
            "metadata_bytes_received": len(footer) + len(trailer),
            "footer_sha256": hashlib.sha256(footer).hexdigest(),
            "full_product_checksum_verified": False, "no_column_data_read": True,
            **metadata_summary(footer, trailer)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--timeout", type=int, default=30)
    args = parser.parse_args()
    if not 1 <= args.timeout <= 60:
        parser.error("timeout must be between 1 and 60 seconds")
    try:
        result = probe(timeout=args.timeout)
    except Exception as exc:
        result = {"schema": SCHEMA, "status": "error", "product": PRODUCT,
                  "error": str(exc)[:500], "no_column_data_read": True}
    raw = (json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if len(raw) > MAX_OUTPUT:
        raise SystemExit("Probe output exceeded 8 KiB; no report written")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(raw)
    print(json.dumps({"status": result["status"], "output_bytes": len(raw),
                      "metadata_bytes_received": result.get("metadata_bytes_received"),
                      "parquet_rows": result.get("parquet_rows")}))
    raise SystemExit(0 if result["status"] == "ok" else 1)


if __name__ == "__main__":
    main()
