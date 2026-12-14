"""Require every TESS axiom report; exact finite certificates use no axioms."""
import argparse
from pathlib import Path
import re

import tess_generate as g

GENERAL = {
    "signalRequiresDiscovery", "qualifiedPairForcesFetch", "skippedCannotQualify",
    "namedControlAlwaysFetched", "missingValidationUnmeasured",
    "measurementAccounting", "missingValidationAddsOnlyUnmeasured",
    "distinctKeysSound",
}
EXACT = {
    "tessCampaignCounts", "tessExplorationTicsUnique", "tessRepeatedControl",
    "tessOutcomeCounts", "tessProductIdentitiesUnique", "tessProductTotals",
}
PATTERN = re.compile(
    r"^'OpenSpace\.Tess\.([A-Za-z0-9_]+)' "
    r"(?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])$"
)


def audit(paths, batches):
    exact = EXACT | {f"tessBatch{i}{suffix}" for i in range(batches)
                     for suffix in ("RowsCorrect", "Counts")}
    expected = GENERAL | exact
    reports = {}
    for path in paths:
        for line in Path(path).read_text().splitlines():
            match = PATTERN.fullmatch(line.strip())
            if match:
                name, dependencies = match.groups()
                if name in reports:
                    raise ValueError(f"Duplicate TESS axiom report: {name}")
                reports[name] = {x.strip() for x in (dependencies or "").split(",") if x.strip()}
    if set(reports) != expected:
        raise ValueError(f"Missing/unexpected TESS axiom reports: {expected-set(reports)}, {set(reports)-expected}")
    for name, dependencies in reports.items():
        allowed = set() if name in exact else {"propext", "Quot.sound"}
        if dependencies - allowed:
            raise ValueError(f"{name}: forbidden axioms {dependencies-allowed}")
    print(f"TESS axiom audit passed: {len(GENERAL)} general theorems, {len(exact)} axiom-free finite certificates.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", nargs="+", type=Path)
    parser.add_argument("--claims", type=Path, default=g.DEFAULT_CLAIMS)
    args = parser.parse_args()
    audit(args.logs, len(g.read_json(args.claims)["batches"]))
