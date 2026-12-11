#!/usr/bin/env python3
"""Recount the NICER timing sample from the pinned ledger. Python 3.10+."""
import argparse
import json
from collections import Counter
from pathlib import Path

import openspace_audit_v2 as audit


LEDGER = "results/nicer-magnetar-microbursts/catalog-clock/windows.csv"
SGR = "SGR 1935+2154"
FLASHES = ("1020240141", "5505010502")

# Chu et al., Table 1, arXiv:2512.12291v3.
# ASCII minus signs follow windows.csv. Zero-burst targets need no ledger rows.
PUBLISHED = {
    "CXOU J010043.1-721134": 4, "4U 0142+61": 4, "1E 1048.1-5937": 1,
    "Swift J1555.2-5402": 74, "1RXS J170849.0-400910": 1, "SGR 1806-20": 4,
    "XTE J1810-197": 1, "Swift J1818.0-1607": 27, "Swift J1822.3-1606": 1,
    "SGR 1830-0645": 128, "1E 1841-045": 15, SGR: 865, "1E 2259+586": 1,
    "PSR J1846-0258": 4,
}


def recount(rows):
    audit.unique(rows, lambda r: (r["obsid"], r["number"]), "observation-burst key")
    counts = Counter(r["source"] for r in rows)
    audit.check_equal(sum(PUBLISHED.values()), 1130, "published total")
    audit.check_equal(counts, Counter(PUBLISHED) + Counter({SGR: 2}), "per-source counts")
    paired = [r for r in rows if r["narrow_literal"] != "" and r["narrow_plus69"] != ""]
    audit.check_equal(len(paired), 944, "narrow paired rows")
    flash_counts = {}
    for obsid in FLASHES:
        selected = [r for r in rows if r["obsid"] == obsid]
        audit.check_equal(len(selected), 1, "Figure 3 row count for " + obsid)
        row = selected[0]
        audit.check_equal(row["narrow_literal"], "", "literal coverage for " + obsid)
        flash_counts[obsid] = int(row["narrow_plus69"])
    audit.check_equal(flash_counts, dict(zip(FLASHES, (8, 33))), "shifted flash counts")
    # This is a diagnostic. A shared start does not identify a physical duplicate.
    starts = Counter((r["obsid"], r["start"]) for r in rows)
    repeated = [
        {key: r[key] for key in ("obsid", "number", "start", "t90_ms")}
        for r in rows if starts[r["obsid"], r["start"]] > 1
    ]
    return {
        "revision": audit.REV,
        "ledger_blob": audit.BLOBS[LEDGER],
        "comparison": "https://arxiv.org/pdf/2512.12291v3#page=3",
        "published_bursts": sum(PUBLISHED.values()),
        "deposited_rows": len(rows),
        "by_source": {k: {"table_1": v, "deposited": counts[k]} for k, v in PUBLISHED.items()},
        "narrow_pairs": len(paired),
        "figure_3_paired": sum(r["obsid"] in FLASHES for r in paired),
        "figure_3_shifted_counts": flash_counts,
        "rows_sharing_a_start_within_an_observation": repeated,
        "scope": "All rows retained. The reason for the two-row difference is unknown.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, nargs="?", default=Path("."))
    args = parser.parse_args()
    print(json.dumps(recount(audit.read_rows(audit.read_blob(args.repo, LEDGER))), indent=2))
