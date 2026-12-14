#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
toolchain=$(cat lean-toolchain)
version=${toolchain#leanprover/lean4:v}
case "$(lean --version)" in
  "Lean (version $version,"*) ;;
  *) echo "Lean version must match lean-toolchain ($version)" >&2; exit 1 ;;
esac
claims=${1:-tess-claims.json}
work=$(mktemp -d "$PWD/.lean-check.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/OpenSpace"
python3 -B -m unittest discover -s ../tests -p 'test_tess_formal.py' -v
lean -j 1 -DwarningAsError=true -o "$work/OpenSpace/Tess.olean" OpenSpace/Tess.lean | tee "$work/tess.log"
export LEAN_PATH="$work"
python3 -B tess_generate.py "$work/OpenSpace/TessEvidence.lean" \
  --claims "$claims" --receipt "$work/input-receipts.json"
lean -j 1 -DwarningAsError=true --root="$work" "$work/OpenSpace/TessEvidence.lean" | tee "$work/evidence.log"
python3 -B tess_axioms.py "$work/tess.log" "$work/evidence.log" --claims "$claims"
python3 -B tess_negative.py "$work" --claims "$claims"
echo "Lean checked TESS gate logic, missing-data accounting, exact evidence and six negative controls."
