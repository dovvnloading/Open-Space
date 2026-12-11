"""Require every exported manuscript certificate and audit its axioms."""
import re
import sys
from pathlib import Path

GENERAL = {"manuscriptRoundedMembershipStable"}
EXACT = {"manuscriptGaiaRecoveryRounded", "manuscriptCatalogExact",
         "manuscriptNICERExact", "manuscriptMeerKATExact", "manuscriptSDSSExact",
         "manuscriptSDSSPerPrediction", "manuscriptGaiaBenchmarkExact",
         "manuscriptGaiaConfigurationsExact"}
PATTERN = re.compile(r"^'OpenSpace\.Manuscript\.([A-Za-z0-9_]+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])$")

def audit(paths):
    seen = {}
    for path in paths:
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            match = PATTERN.fullmatch(line.strip())
            if match:
                name, deps = match.groups()
                if name in seen:
                    raise ValueError(f"Duplicate report: {name}")
                seen[name] = {x.strip() for x in (deps or "").split(",") if x.strip()}
    if set(seen) != GENERAL | EXACT:
        raise ValueError(f"Missing or unexpected reports: {(GENERAL | EXACT) ^ set(seen)}")
    for name, deps in seen.items():
        allowed = {"propext", "Classical.choice", "Quot.sound"} if name in GENERAL else set()
        if deps - allowed:
            raise ValueError(f"Forbidden axioms: {name}: {deps - allowed}")
    print(f"Manuscript axiom audit passed: {len(EXACT)} exact and {len(GENERAL)} general theorems.")

if __name__ == "__main__":
    audit(sys.argv[1:])
