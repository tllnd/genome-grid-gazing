#!/bin/bash
# Work in a fresh unpacked copy. The saved results are replaced by this optional refit.
set -eu
s=gazing/studies/generalization
t=$s/transfer
w=$s/expansion
d=local-data/generalization/transfer-v1
a=local-data/generalization/expansion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if test -e "$d/build/scan.dylib" || test -e "$d/predictions.lock"; then
  echo "Use a fresh copy of the unzipped bundle for refitting." >&2
  exit 2
fi
shared=-shared
if test "$(uname -s)" = Darwin; then shared=-dynamiclib; fi
clang++ -O3 -ffp-contract=off -std=c++17 -fPIC "$shared" "$t/scan.cpp" -o "$d/build/scan.dylib"
clang++ -O3 -std=c++17 "$w/motifs.cpp" -o "$a/build/motifscan"
python3 "$t/base.py"
python3 "$w/compare.py" PLS dELS denseTF pELS CTCF-only promVsDistal wormClass wormLocal
python3 "$w/motifs.py" denseTF PLS dELS pELS CTCF-only promVsDistal
python3 "$w/null.py"
python3 "$w/crowding.py"
python3 "$w/yeast.py"
python3 "$w/wormcheck.py"
python3 "$w/checks.py"
if command -v Rscript >/dev/null; then Rscript "$w/phase.R"; fi
