"""Retrieve only the preselected LMC exposure catalogs, preserving receipts.

This script does not select on source photometry. The frozen selection.json
contains the exact archive query and product identities used for this run.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
import pathlib
import re
import urllib.parse
import urllib.request


ROOT = pathlib.Path(__file__).resolve().parent
API = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"


def fetch(row, destination):
    product = row["product"]
    name = product["filename"]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or ".." in name:
        raise ValueError(f"Unsafe product filename: {name}")
    path = destination / name
    receipt_path = ROOT / "receipts" / (name + ".json")
    url = API + "?" + urllib.parse.urlencode({"product_name": name})
    previous = json.loads(receipt_path.read_text()) if receipt_path.exists() else None
    pinned = previous if previous and previous.get("outcome") == "retrieved" else None
    if pinned and any(pinned.get(k) != v for k, v in {
        "product_name": name, "dataset": row["fileSetName"], "url": url,
        "expected_bytes": product["size"], "bytes": product["size"], "status": 200,
    }.items()):
        raise RuntimeError(f"Frozen product receipt mismatch: {name}; use a new campaign for changed inputs")
    if path.exists() and pinned:
        if (path.stat().st_size == pinned["bytes"] and
                hashlib.sha256(path.read_bytes()).hexdigest() == pinned["raw_sha256"]):
            print("cached", name, flush=True)
            return pinned
        raise RuntimeError(f"Cached product failed its pinned checksum: {name}")
    receipt = {"product_name": name, "dataset": row["fileSetName"],
               "url": url, "expected_bytes": product["size"],
               "started_utc": dt.datetime.now(dt.timezone.utc).isoformat()}
    temporary = path.with_suffix(path.suffix + ".part")
    try:
        request = urllib.request.Request(url, headers={
            "User-Agent": "Open-Space-Roman-commissioning-research/0.1"})
        digest = hashlib.sha256()
        count = 0
        with urllib.request.urlopen(request, timeout=55) as response, temporary.open("wb") as output:
            receipt["status"] = response.status
            if response.status != 200:
                raise ValueError(f"Unexpected HTTP status: {response.status}")
            while True:
                block = response.read(1024 * 1024)
                if not block:
                    break
                count += len(block)
                if count > product["size"] + 1048576:
                    raise ValueError("Download exceeds frozen product size")
                digest.update(block)
                output.write(block)
        if count != product["size"]:
            raise ValueError(f"Expected {product['size']} bytes; received {count}")
        with temporary.open("rb") as content:
            if content.read(4) != b"PAR1":
                raise ValueError("Archive response is not Parquet")
            content.seek(-4, 2)
            if content.read(4) != b"PAR1":
                raise ValueError("Parquet footer missing")
        receipt.update(bytes=count, raw_sha256=digest.hexdigest())
        if pinned and digest.hexdigest() != pinned["raw_sha256"]:
            receipt["pinned_sha256"] = pinned["raw_sha256"]
            raise ValueError("Archive bytes differ from the frozen receipt")
        temporary.replace(path)
        receipt["outcome"] = "retrieved"
    except Exception as exc:
        receipt.update(outcome="failed", error=repr(exc))
        if temporary.exists():
            temporary.unlink()
    receipt["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    # Preserve a successful frozen receipt even when a later restoration fails.
    output_receipt = receipt_path.with_suffix(".retry.json") if pinned else receipt_path
    temporary_receipt = output_receipt.with_suffix(output_receipt.suffix + ".partial")
    temporary_receipt.write_text(json.dumps(receipt, indent=2) + "\n")
    temporary_receipt.replace(output_receipt)
    print(receipt["outcome"], name, receipt.get("bytes", 0), receipt.get("error", ""), flush=True)
    return receipt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    selection = json.loads((ROOT / "selection.json").read_text())
    rows = selection["rows"]
    if len(rows) > 20 or sum(r["product"]["size"] for r in rows) > 1_000_000_000:
        raise ValueError("Frozen LMC download budget exceeded")
    names = [r["product"]["filename"] for r in rows]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate product in frozen selection")
    args.cache.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(max(args.workers, 1), 4)) as pool:
        receipts = list(pool.map(lambda row: fetch(row, args.cache), rows))
    summary = {"selected": len(rows), "retrieved": sum(r.get("outcome") == "retrieved" for r in receipts),
               "failed": sum(r.get("outcome") != "retrieved" for r in receipts),
               "bytes": sum(r.get("bytes", 0) for r in receipts if r.get("outcome") == "retrieved")}
    (ROOT / "acquisition_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)
    if summary["failed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
