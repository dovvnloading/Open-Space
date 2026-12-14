#!/usr/bin/env python3
"""Recount the four frozen TESS pages without downloading or classifying signals."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BATCHES = (
    "tess-r152-20261213",
    "tess-s108-s109-20261213",
    "tess-s108-s109-r128-20261213",
    "tess-s108-s109-r384-20261213",
)


def main() -> None:
    products = {}
    tics = set()
    pages = []
    receipts = []
    for name in BATCHES:
        folder = HERE.parent / name
        evidence = json.loads((folder / "evidence.json").read_text())
        selection = json.loads((folder / "selection.json").read_text())
        plan_hash = hashlib.sha256((folder / "plan.json").read_bytes()).hexdigest()
        assert plan_hash == evidence["plan_sha256"], name
        for filename in ("evidence.json", "plan.json", "selection.json"):
            receipts.append({"path": f"../{name}/{filename}",
                             "sha256": hashlib.sha256((folder / filename).read_bytes()).hexdigest()})
        selected = {int(t["tic_id"]) for t in selection["targets"]}
        targets = evidence["targets"]
        assert selected == {int(t["tic_id"]) for t in targets}, name
        exploration = [t for t in targets if t["role"] == "exploration"]
        ids = {int(t["tic_id"]) for t in exploration}
        assert len(ids) == len(exploration) and not ids.intersection(tics), name
        tics.update(ids)
        acquired = sum(len(t["sources"]) == 2 for t in exploration)
        measured = sum(bool(t.get("validation")) for t in exploration)
        assert acquired == measured, f"Separate acquisition and measurement counts differ: {name}"
        disposition = Counter(t["disposition"] for t in exploration)
        pages.append({"batch": name, "exploration": len(exploration),
                      "acquired_pairs": acquired, "measured_pairs": measured,
                      "discovery_only": len(exploration) - measured,
                      "unvetoed": disposition["two_sector_periodic_dip"],
                      "vetoed": disposition["periodic_dip_with_veto"],
                      "dispositions": dict(sorted(disposition.items())),
                      "rank_start": selection["selection"]["offset"],
                      "rank_end_exclusive": selection["selection"]["offset"] + len(exploration)})
        for target in targets:
            for source in target["sources"]:
                identity = {k: source[k] for k in ("filename", "tic_id", "sector", "sha256", "bytes",
                                                    "total_cadences", "valid_cadences")}
                old = products.setdefault(source["filename"], identity)
                assert old == identity, f"Reused product changed: {source['filename']}"
    totals = {k: sum(p[k] for p in pages) for k in
              ("exploration", "acquired_pairs", "measured_pairs", "discovery_only", "unvetoed", "vetoed")}
    totals["threshold_triggers"] = totals["unvetoed"] + totals["vetoed"]
    totals["unique_light_curve_products"] = len(products)
    for key in ("bytes", "total_cadences", "valid_cadences"):
        totals[key] = sum(p[key] for p in products.values())
    assert len(tics) == totals["exploration"] == 672
    assert totals["measured_pairs"] == 218 and totals["discovery_only"] == 454
    assert totals["threshold_triggers"] == 54 and len(products) == 892
    tpf_path = HERE.parent / BATCHES[-1] / "tpf-acquisition.json"
    tpf = json.loads(tpf_path.read_text())["products"]
    receipts.append({"path": f"../{BATCHES[-1]}/tpf-acquisition.json",
                     "sha256": hashlib.sha256(tpf_path.read_bytes()).hexdigest()})
    output = {"schema": "open-space/tess-campaign-accounting/1", "pages": pages, "totals": totals,
              "target_pixel_followup": {"products": len(tpf), "bytes": sum(p["bytes"] for p in tpf),
                                         "additional_exposures": False},
              "source_receipts": receipts,
              "scope": "Recomputed counts from deposited evidence; excludes the original pre-existing 152-target survey. The shared control is counted once in product totals and never in exploration. Pixel products reuse exposures and are separate from light-curve totals. No scientific classification or completeness is proved."}
    path = HERE / "campaign-summary.json"
    path.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    main()
