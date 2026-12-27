#!/bin/bash
# Work in a disposable extraction of the complete evidence package.
set -euo pipefail
cd "$(dirname "$0")/../../.."
p=gazing/studies/retrospective
t=gazing/studies/generalization/transfer
w=gazing/studies/generalization/expansion
d=local-data/generalization/transfer-v1
z=local-data/retrospective
py=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
case "${1:-verify}" in
  verify) "$py" "$p/verify.py"; exit 0 ;;
  check|refit|scan|full) ;;
  *) echo 'Expected verify, check, refit, scan or full'; exit 2 ;;
esac
if [[ $(uname -s) == Darwin ]]; then shared=-dynamiclib; else shared=-shared; fi
clang++ -O3 -ffp-contract=off -std=c++17 -fPIC "$shared" "$t/scan.cpp" -o "$d/build/scan.dylib"
"$py" "$t/base.py"
if [[ $1 == full || $1 == refit ]]; then
  "$py" "$p/inputs.py"
  "$py" "$w/compare.py" PLS pELS dELS CTCF-only denseTF promVsDistal wormClass wormLocal
  "$py" "$p/panel.py"
  "$py" "$p/scans.py"
fi
if [[ $1 == scan || $1 == full ]]; then
  "$py" "$p/rediscovery.py"
  "$py" "$p/ciliates.py"
else
  "$py" "$p/rediscovery.py" evaluate
  "$py" "$p/ciliates.py" evaluate
fi
"$py" "$p/audit.py"
"$py" "$p/scans.py" tandem
"$py" "$p/sensitivity.py"
"$py" "$p/regions.py"
"$py" "$p/compare_expected.py"
