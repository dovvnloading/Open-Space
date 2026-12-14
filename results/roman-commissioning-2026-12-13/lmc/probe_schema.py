#!/usr/bin/env python3
"""Inspect only a bounded Parquet footer; never read source rows or column chunks.

Two exact HTTP ranges fetch the trailer (8 bytes) and footer (at most 512 KiB).
A server returning HTTP 200 is rejected before reading any response body.
The Parquet parser receives a synthetic PAR1 header plus those metadata bytes.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import struct
from urllib.parse import urlencode
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
API = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
MAX_FOOTER = 512 * 1024
MAX_OUTPUT = 8 * 1024
FIELDS = ("label", "ra", "dec", "x_centroid", "y_centroid", "fwhm", "nn_distance",
          "warning_flags", "image_flags", "image_flags2", "psf_flags", "psf_flux",
          "psf_flux_err", "aper04_flux", "aper04_flux_err")
META_KEYS = ("roman.meta.telescope", "roman.meta.model_type", "roman.meta.program.category",
             "roman.meta.instrument.detector", "roman.meta.instrument.optical_element",
             "roman.meta.observation.program", "roman.meta.exposure.start_time", "roman.meta.exposure.end_time")


def exact_range(url, start, end, total, timeout=30):
    length = end - start + 1
    if not (0 <= start <= end < total) or length > MAX_FOOTER:
        raise ValueError("Invalid or oversized metadata range")
    request = Request(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity",
                                    "User-Agent": "Open-Space-Roman-schema-probe/1"})
    with urlopen(request, timeout=timeout) as response:
        if response.status != 206:
            raise ValueError(f"Range request returned HTTP {response.status}; response body was not read")
        match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
        if match is None or tuple(map(int, match.groups())) != (start, end, total):
            raise ValueError("Unexpected Content-Range; response body was not read")
        if response.headers.get("Content-Encoding", "identity").lower() != "identity":
            raise ValueError("Unexpected content encoding; response body was not read")
        advertised = response.headers.get("Content-Length")
        if advertised is not None and int(advertised) != length:
            raise ValueError("Unexpected range length; response body was not read")
        raw = response.read(length + 1)
    if len(raw) != length:
        raise ValueError("Range body did not match its exact requested length")
    return raw


def fetch_footer(url, total, timeout=30):
    if not isinstance(total, int) or total < 12:
        raise ValueError("Invalid frozen product length")
    trailer = exact_range(url, total - 8, total - 1, total, timeout)
    if trailer[4:] != b"PAR1":
        raise ValueError("Product does not have an unencrypted Parquet trailer")
    length = struct.unpack("<I", trailer[:4])[0]
    if not (0 < length <= MAX_FOOTER) or length > total - 12:
        raise ValueError("Parquet footer exceeds the 512 KiB metadata budget or product length")
    footer = exact_range(url, total - 8 - length, total - 9, total, timeout)
    return footer, trailer


def metadata_summary(footer, trailer):
    import pyarrow.parquet as pq

    parquet = pq.ParquetFile(io.BytesIO(b"PAR1" + footer + trailer))
    schema = parquet.schema_arrow
    fields = {}
    for name in FIELDS:
        field = schema.field(name)
        unit = (field.metadata or {}).get(b"unit")
        if unit is not None and len(unit) > 128:
            raise ValueError(f"Oversized unit metadata: {name}")
        fields[name] = {"type": str(field.type)[:120],
                        "unit": None if unit is None else unit.decode("utf-8", errors="backslashreplace"),
                        "unit_hex": None if unit is None else unit.hex()}
    metadata = schema.metadata or {}
    mission = {}
    for key in META_KEYS:
        value = metadata.get(key.encode())
        if value is not None and len(value) > 256:
            raise ValueError(f"Oversized mission metadata: {key}")
        mission[key] = None if value is None else value.decode("utf-8", errors="backslashreplace")
    return {"parquet_rows": parquet.metadata.num_rows, "parquet_columns": len(schema),
            "fields": fields, "mission_metadata": mission}


def probe(selection_path, timeout=30):
    if selection_path.stat().st_size > 64 * 1024:
        raise ValueError("Selection metadata exceeds the 64 KiB cap")
    with selection_path.open("rb") as stream:
        selection_raw = stream.read(64 * 1024 + 1)
    if len(selection_raw) > 64 * 1024:
        raise ValueError("Selection metadata exceeded the 64 KiB cap")
    rows = json.loads(selection_raw)["rows"]
    if len(rows) != 20:
        raise ValueError("Expected the frozen twenty-product selection")
    product = rows[0]["product"]
    name, total = product["filename"], product["size"]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or ".." in name:
        raise ValueError("Unsafe frozen product name")
    url = API + "?" + urlencode({"product_name": name})
    footer, trailer = fetch_footer(url, total, timeout)
    return {"schema": "open-space/roman-parquet-schema-probe/1", "status": "ok",
            "product": name, "expected_product_bytes": total,
            "metadata_bytes_received": len(footer) + len(trailer),
            "footer_sha256": hashlib.sha256(footer).hexdigest(),
            "selection_sha256": hashlib.sha256(selection_raw).hexdigest(),
            "full_product_checksum_verified": False, "no_column_data_read": True,
            **metadata_summary(footer, trailer)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, default=ROOT / "selection.json")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--timeout", type=int, default=30)
    args = parser.parse_args()
    if not 1 <= args.timeout <= 60:
        parser.error("timeout must be between 1 and 60 seconds")
    try:
        result = probe(args.selection, args.timeout)
    except Exception as exc:
        result = {"schema": "open-space/roman-parquet-schema-probe/1", "status": "error",
                  "error": str(exc)[:500], "no_column_data_read": True}
    raw = (json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if len(raw) > MAX_OUTPUT:
        raise SystemExit("Probe output exceeded 8 KiB; no report written")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(raw)
    print(json.dumps({"status": result["status"], "output_bytes": len(raw),
                      "metadata_bytes_received": result.get("metadata_bytes_received")}))
    raise SystemExit(0 if result["status"] == "ok" else 1)


if __name__ == "__main__":
    main()
