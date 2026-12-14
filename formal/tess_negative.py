"""Six false TESS propositions must reach Lean and fail in its kernel.

Only ephemeral encoded copies are altered, after the trusted adapter has read
the deposited files. This intentionally exercises Lean, not JSON/hash rejection.
"""
import argparse
from dataclasses import replace
from pathlib import Path
import subprocess

import tess_generate as g


def reject(work: Path, name: str, definitions: list[str], proposition: str):
    path = work / f"NegativeTess{name}.lean"
    path.write_text("\n".join([
        *g.preamble(), *definitions,
        f"example : {proposition} := by decide",
        "end OpenSpace.Tess", "",
    ]))
    result = subprocess.run(
        ["lean", "-j", "1", "-DwarningAsError=true", f"--root={work}", str(path)],
        capture_output=True, text=True, timeout=60,
    )
    output = result.stdout + result.stderr
    if (result.returncode == 0 or "error:" not in output or
            "decide" not in output or "false" not in output):
        raise AssertionError(f"{name}: expected Lean false-proposition rejection, got:\n{output}")
    print(f"TESS {name}: Lean rejected the false proposition")


def main(work: Path, claims: Path):
    campaign = g.load_campaign(claims)
    rows = [row for batch in campaign.batches for row in batch]
    trigger = next(row for row in rows if row.gate_used and not row.control
                   and row.raw in {"unvetoed", "vetoed"})
    missing = next(row for row in rows if row.raw == "belowDiscovery")
    mutations = {
        "DiscoveryScore": replace(trigger, discovery=replace(trigger.discovery, snr=(6999, 1000))),
        "SupportedEvents": replace(trigger, discovery=replace(trigger.discovery, supported=2)),
        "SkippedTrigger": replace(trigger, validation=None, validation_acquired=False,
                                  recorded_gate=False, sources=trigger.sources[:1], raw="belowDiscovery"),
        "MissingValidation": replace(missing, raw="belowTwoSector"),
    }
    for name, row in mutations.items():
        reject(work, name, [f"def altered : Row := {g.row_literal(row)}"], "rowCorrect altered")
    ids = [row.tic for row in rows if not row.control]
    ids[1] = ids[0]
    reject(work, "DuplicateTarget", [f"def alteredIds : List Nat := {ids}"], "distinctKeys alteredIds = true")
    definitions = ["def alteredRows : List Row := [",
                   ",\n".join(g.row_literal(row) for row in rows), "]"]
    reject(work, "FalseTotal", definitions,
           f"(summarize alteredRows).exploration = {campaign.claims['totals']['exploration'] + 1}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--claims", type=Path, default=g.DEFAULT_CLAIMS)
    args = parser.parse_args()
    main(args.work.resolve(), args.claims)
