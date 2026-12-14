#!/usr/bin/env python3
"""Recount the pinned NICER sample and test the Figure 3 flash dates. Python 3.10+."""
import argparse
import json
from collections import Counter
from datetime import datetime
from pathlib import Path

import openspace_audit_v2 as audit


LEDGER = "results/nicer-magnetar-microbursts/catalog-clock/windows.csv"
SGR = "SGR 1935+2154"
# Figure 3 label dates used in check_nicer_events.py and shifted counts.
# Keep this check independent of the current checkout's claims.json.
FLASHES = {"1020240141": ("2018-11-22", 8), "5505010502": ("2022-07-24", 33)}

# Chu et al., Table 1, arXiv:2512.12291v3.
# ASCII minus signs follow windows.csv. Zero-burst targets need no ledger rows.
PUBLISHED = {
    "CXOU J010043.1-721134": 4, "4U 0142+61": 4, "1E 1048.1-5937": 1,
    "Swift J1555.2-5402": 74, "1RXS J170849.0-400910": 1, "SGR 1806-20": 4,
    "XTE J1810-197": 1, "Swift J1818.0-1607": 27, "Swift J1822.3-1606": 1,
    "SGR 1830-0645": 128, "1E 1841-045": 15, SGR: 865, "1E 2259+586": 1,
    "PSR J1846-0258": 4,
}


class FlashDateMismatch(ValueError):
    """The uniquely identified flash is on a different calendar date."""


def flash_row(rows, obsid, claimed_date):
    selected = [r for r in rows if r["obsid"] == obsid]
    audit.check_equal(len(selected), 1, "Figure 3 row count for " + obsid)
    row = selected[0]
    ledger_date = datetime.fromisoformat(row["start"]).date().isoformat()
    if claimed_date != ledger_date:
        raise FlashDateMismatch(f"ObsID {obsid} has ledger date {ledger_date}, claimed {claimed_date}")
    return row


def check_historical_substitution(rows):
    # At 38f8a49, offset-equals-tt-minus-utc-2020 used 1 May 2020.
    # TT minus UTC is 69.184 s on both dates, so the numeric check alone passed.
    try:
        flash_row(rows, "5505010502", "2020-05-01")
    except FlashDateMismatch:
        return
    raise ValueError("Date guard accepted 2020-05-01 for ObsID 5505010502")


def recount(rows):
    audit.unique(rows, lambda r: (r["obsid"], r["number"]), "observation-burst key")
    counts = Counter(r["source"] for r in rows)
    audit.check_equal(sum(PUBLISHED.values()), 1130, "published total")
    audit.check_equal(counts, Counter(PUBLISHED) + Counter({SGR: 2}), "per-source counts")
    paired = [r for r in rows if r["narrow_literal"] != "" and r["narrow_plus69"] != ""]
    audit.check_equal(len(paired), 944, "narrow paired rows")
    flash_counts = {}
    for obsid, (claimed_date, expected_count) in FLASHES.items():
        row = flash_row(rows, obsid, claimed_date)
        audit.check_equal(row["narrow_literal"], "", "literal coverage for " + obsid)
        flash_counts[obsid] = int(row["narrow_plus69"])
        audit.check_equal(flash_counts[obsid], expected_count, "shifted flash count for " + obsid)
    check_historical_substitution(rows)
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
        "figure_3_verified_dates": {obsid: date for obsid, (date, _) in FLASHES.items()},
        "rows_sharing_a_start_within_an_observation": repeated,
        "scope": "All rows retained. The reason for the two-row difference is unknown.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, nargs="?", default=Path("."))
    args = parser.parse_args()
    print(json.dumps(recount(audit.read_rows(audit.read_blob(args.repo, LEDGER))), indent=2))
