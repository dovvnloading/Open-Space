#!/usr/bin/env python3
"""Freeze and acquire public Roman COSMOS commissioning catalogs from MAST.

Run from any directory. Inventories and receipts are committed under this file's
directory; full catalogs go to the ignored runs directory. No credentials or
expiring signed download URLs are written. This script does not assign scientific
dispositions. The exact source catalogs remain the observational inputs.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1] / "runs" / ROOT.name / "catalogs"
API = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/"
COLUMNS = [
    "fileSetName", "dataset_category", "productLevel", "optical_element",
    "detector", "program", "visit_id", "exposure_start_time", "exposure_end_time",
    "exposure_time", "ra", "dec", "program_category", "calibration_software_version",
    "exposure_data_problem", "engineering_quality", "hga_move", "skycell_name", "product_type",
]
SAFE_HEADERS = {"content-type", "content-length", "etag", "last-modified", "date",
                "x-amz-version-id", "x-amz-meta-filetype", "x-amz-meta-reprocessingid"}


def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def digest(body):
    return hashlib.sha256(body).hexdigest()


def atomic(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".partial")
    temp.write_bytes(body)
    temp.replace(path)


def write_json(path, obj):
    atomic(path, (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode())


def fetch_bytes(url, payload=None, timeout=55, expected_size=None):
    """GET a product or POST metadata, preserving failures and actual byte counts."""
    receipt = {"url": url, "method": "GET" if payload is None else "POST",
               "payload": payload, "started_utc": stamp(), "attempts": []}
    encoded = None if payload is None else json.dumps(payload).encode()
    headers = {"User-Agent": "Open-Space-Roman-commissioning-research/0.1"}
    if encoded is not None:
        headers["Content-Type"] = "application/json"
    body = b""
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, data=encoded, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as response:
                # Read incrementally to bound memory and reject implausible size changes.
                limit = 128 * 1024**2 if expected_size is None else expected_size + 1
                body = response.read(limit)
                if len(body) >= limit:
                    raise ValueError("Response exceeds expected or bounded size")
                receipt["status"] = response.status
                receipt["headers"] = {k.lower(): v for k, v in response.headers.items()
                                      if k.lower() in SAFE_HEADERS}
            receipt["attempts"].append({"attempt": attempt + 1, "status": receipt["status"]})
            if expected_size is not None and len(body) != expected_size:
                raise ValueError(f"Size mismatch: expected {expected_size}, got {len(body)}")
            receipt["complete"] = True
            break
        except (urllib.error.URLError, TimeoutError, ValueError) as exc:
            status = exc.code if isinstance(exc, urllib.error.HTTPError) else None
            receipt["attempts"].append({"attempt": attempt + 1, "status": status,
                                        "error": str(exc)})
            receipt["complete"] = False
            if status is not None and status not in (408, 429, 500, 502, 503, 504):
                break
            if attempt < 2:
                time.sleep(attempt + 1)
    receipt.update(bytes=len(body), sha256=digest(body), finished_utc=stamp())
    return body, receipt


def query(name, endpoint, payload):
    """Reuse only a byte-verified response for the identical frozen query."""
    raw_path = ROOT / "receipts" / f"{name}.response.json"
    receipt_path = ROOT / "receipts" / f"{name}.receipt.json"
    url = API + endpoint
    if raw_path.exists() and receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        body = raw_path.read_bytes()
        if (receipt["url"] != url or receipt["payload"] != payload or
                receipt["sha256"] != digest(body)):
            raise RuntimeError(f"Frozen query receipt mismatch: {name}; use a new campaign for changed inputs")
        if receipt.get("complete"):
            return json.loads(body)
        # An interrupted/failed transport is retryable, but its evidence survives.
        failed = f"{name}.failed-{receipt['sha256']}"
        atomic(raw_path.with_name(failed + ".response.json"), body)
        write_json(receipt_path.with_name(failed + ".receipt.json"), receipt)
    body, receipt = fetch_bytes(url, payload)
    write_json(receipt_path, receipt)
    atomic(raw_path, body)
    if not receipt["complete"]:
        raise RuntimeError(f"MAST query failed; inspect {receipt_path}")
    return json.loads(body)


def inventory():
    rows, offset, expected = [], 0, None
    while True:
        payload = {"limit": 5000, "offset": offset, "conditions": [{"program": 1049}],
                   "select_cols": COLUMNS, "skip_count": False,
                   "sort_by": ["fileSetName"], "sort_desc": [False]}
        response = query(f"cosmos_inventory_{offset:05d}", "search", payload)
        page = response["results"]
        total = int(response["totalResults"])
        if expected is None:
            expected = total
        if total != expected:
            raise RuntimeError("Archive inventory changed during pagination; create a new snapshot")
        rows.extend(page)
        if len(rows) >= expected:
            break
        if not page:
            raise RuntimeError("Empty page before inventory exhaustion")
        offset += len(page)
    names = [row["fileSetName"] for row in rows]
    if len(rows) != expected or len(set(names)) != expected:
        raise RuntimeError("Inventory row count or uniqueness mismatch")
    result = {"program": 1049, "count": len(rows), "complete": True, "rows": rows}
    write_json(ROOT / "cosmos_inventory.json", result)
    print(f"Frozen {len(rows)} unique COSMOS datasets", flush=True)
    return result


def products():
    inv = json.loads((ROOT / "cosmos_inventory.json").read_text())
    chosen = [r for r in inv["rows"] if r["dataset_category"] == "skycell"]
    datasets = sorted(r["fileSetName"] for r in chosen)
    source_map = {r["fileSetName"]: r for r in chosen}
    found = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {}
        for offset in range(0, len(datasets), 100):
            ids = datasets[offset:offset + 100]
            job = pool.submit(query, f"cosmos_products_{offset:05d}", "post_list_products", {"dataset_ids": ids})
            jobs[job] = ids
        completed = 0
        for job in concurrent.futures.as_completed(jobs):
            group = job.result()["products"]
            if group and isinstance(group[0], list):
                group = [p for subgroup in group for p in subgroup]
            if any(p["dataset"] not in jobs[job] for p in group):
                raise RuntimeError("Unexpected dataset returned by product query")
            found.extend(p for p in group if p["filename"].endswith("_cat.parquet"))
            completed += len(jobs[job])
            print(f"Product metadata {completed}/{len(datasets)}", flush=True)
    names = [p["filename"] for p in found]
    matched = [p["dataset"] for p in found]
    if len(set(names)) != len(names) or set(matched) != set(datasets) or len(matched) != len(datasets):
        raise RuntimeError("Expected exactly one unique catalog for every selected dataset")
    if any(p["access"] != "PUBLIC" for p in found):
        raise RuntimeError("Non-public product in selected data")
    result = {"selection": "All PID 1049 skycell datasets in the frozen inventory",
              "count": len(found), "expected_bytes": sum(int(p["size"]) for p in found),
              "products": [dict(p, observation=source_map[p["dataset"]]) for p in sorted(found, key=lambda p: p["filename"])]}
    write_json(ROOT / "cosmos_catalog_plan.json", result)
    print(f"Frozen {len(found)} catalogs; {result['expected_bytes'] / 1e6:.2f} MB advertised", flush=True)
    return result


def download_one(product, cache):
    name = product["filename"]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or ".." in name:
        raise ValueError(f"Unsafe product filename: {name}")
    path = cache / name
    receipt_path = ROOT / "receipts" / "catalogs" / (name + ".json")
    url = API + "retrieve_product?" + urllib.parse.urlencode({"product_name": name})
    old = json.loads(receipt_path.read_text()) if receipt_path.exists() else None
    pinned = old if old and old.get("complete") else None
    if pinned and any(pinned.get(k) != v for k, v in {
        "filename": name, "dataset": product["dataset"], "url": url,
        "expected_bytes": int(product["size"]), "bytes": int(product["size"]),
    }.items()):
        raise RuntimeError(f"Frozen product receipt mismatch: {name}; use a new campaign for changed inputs")
    if path.exists() and pinned:
        if path.stat().st_size == int(product["size"]) and digest(path.read_bytes()) == pinned["sha256"]:
            return old
        raise RuntimeError(f"Cached product failed its pinned checksum: {name}")
    body, receipt = fetch_bytes(url, expected_size=int(product["size"]))
    try:
        local_path = str(path.resolve().relative_to(ROOT.parents[1]))
    except ValueError:
        local_path = str(path.resolve())
    receipt.update(filename=name, dataset=product["dataset"], expected_bytes=int(product["size"]),
                   local_path=local_path)
    if receipt["complete"] and (body[:4] != b"PAR1" or body[-4:] != b"PAR1"):
        receipt.update(complete=False, format_error="Missing Parquet framing")
    if receipt["complete"] and pinned and receipt["sha256"] != pinned["sha256"]:
        receipt.update(complete=False, pinned_sha256=pinned["sha256"],
                       checksum_error="Archive bytes differ from the frozen receipt")
    if receipt["complete"]:
        atomic(path, body)
    # A failed restoration must never replace the checksum that pinned the input.
    write_json(receipt_path.with_suffix(".retry.json") if pinned else receipt_path, receipt)
    return receipt


def download(cache=CACHE, workers=4, budget=1_000_000_000):
    plan = json.loads((ROOT / "cosmos_catalog_plan.json").read_text())
    if plan["expected_bytes"] > budget:
        raise RuntimeError(f"Plan requires {plan['expected_bytes']} bytes, above explicit {budget}-byte budget")
    cache.mkdir(parents=True, exist_ok=True)
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(download_one, p, cache): p for p in plan["products"]}
        for future in concurrent.futures.as_completed(jobs):
            results.append(future.result())
            if len(results) % 10 == 0 or len(results) == plan["count"]:
                good = sum(r["complete"] for r in results)
                print(f"Catalog acquisition {len(results)}/{plan['count']}; complete {good}", flush=True)
                # A completed-page snapshot survives interruption and each file has its own receipt.
                write_json(ROOT / "cosmos_download_manifest.json", {
                    "selected": plan["count"], "attempted": len(results), "complete": good,
                    "files": sorted(results, key=lambda r: r["filename"])})
    if not all(r["complete"] for r in results):
        raise RuntimeError("Some downloads failed; preserve the failure manifest and rerun to retry missing files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["inventory", "products", "download", "all"])
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    parser.add_argument("--budget-bytes", type=int, default=1_000_000_000)
    args = parser.parse_args()
    if args.stage in ("inventory", "all"):
        inventory()
    if args.stage in ("products", "all"):
        products()
    if args.stage in ("download", "all"):
        download(args.cache, args.workers, args.budget_bytes)


if __name__ == "__main__":
    main()
