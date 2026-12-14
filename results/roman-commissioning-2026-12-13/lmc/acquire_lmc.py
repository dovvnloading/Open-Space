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
import urllib.parse
import urllib.request


ROOT = pathlib.Path(__file__).resolve().parent
API = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"


def fetch(row, destination):
    product = row["product"]
    name = product["filename"]
    path = destination / name
    receipt_path = ROOT / "receipts" / (name + ".json")
    if path.exists() and receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        if (receipt.get("status") == 200 and path.stat().st_size == receipt["bytes"]
                and hashlib.sha256(path.read_bytes()).hexdigest() == receipt["raw_sha256"]):
            print("cached", name, flush=True)
            return receipt
    url = API + "?" + urllib.parse.urlencode({"product_name": name})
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
        temporary.replace(path)
        receipt.update(bytes=count, raw_sha256=digest.hexdigest(), outcome="retrieved")
    except Exception as exc:
        receipt.update(outcome="failed", error=repr(exc))
        if temporary.exists():
            temporary.unlink()
    receipt["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")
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
               "bytes": sum(r.get("bytes", 0) for r in receipts)}
    (ROOT / "acquisition_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)
    if summary["failed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
