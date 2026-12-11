#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
version=$(cat lean-toolchain)
version=${version#leanprover/lean4:v}
case "$(lean --version)" in
  "Lean (version $version,"*) ;;
  *) echo "Lean version must match lean-toolchain ($version)" >&2; exit 1 ;;
esac
work=$(mktemp -d "$PWD/.lean-check.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/OpenSpace"
lean -DwarningAsError=true -o "$work/OpenSpace/Manuscript.olean" OpenSpace/Manuscript.lean | tee "$work/foundations.log"
export LEAN_PATH="$work"
python3 -B manuscript_generate.py "$work/OpenSpace/ManuscriptEvidence.lean"
lean -DwarningAsError=true --root="$work" "$work/OpenSpace/ManuscriptEvidence.lean" | tee "$work/evidence.log"
python3 -B manuscript_axioms.py "$work/foundations.log" "$work/evidence.log"
for case in Catalog NICER MeerKAT SDSS GaiaBenchmark GaiaConfigurations; do
  python3 -B manuscript_generate.py "$work/Negative.lean" --case "$case" --negative
  if lean -DwarningAsError=true --root="$work" "$work/Negative.lean" >"$work/negative.log" 2>&1; then
    echo "ERROR: altered $case evidence passed the Lean certificate" >&2
    exit 1
  fi
  if ! grep -q 'error:' "$work/negative.log" || ! grep -q 'decide' "$work/negative.log" || ! grep -q 'false' "$work/negative.log"; then
    cat "$work/negative.log" >&2
    echo "ERROR: $case did not fail by a false proposition" >&2
    exit 1
  fi
  echo "$case: Lean rejected altered evidence"
done
echo "Manuscript exact certificates and six negative controls passed."
