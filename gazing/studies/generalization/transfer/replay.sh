#!/bin/bash
# Invoke from a clean, unpacked transfer-audit directory. Never overwrite a locked run.
set -euo pipefail
t=gazing/studies/generalization/transfer
d=local-data/generalization/transfer-v1
if [[ -e "$d/protocol.lock" || -e "$d/predictions.lock" || -d "$d/dev" ]]; then
  echo "Results already exist. Use a fresh unpacked copy." >&2
  exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$d"/{build,fit,dev,blind,results,inputs}
python3 -B "$t/prepare.py" --fetch
python3 -m venv "$d/build/venv"
py="$d/build/venv/bin/python"
"$py" -m pip install --disable-pip-version-check -r "$t/requirements.txt"
bash "$t/getRNA.sh" > "$d/build/logan.sha256"
cmp "$d/inputs/logan.sha256" "$d/build/logan.sha256"
if [[ $(uname -s) = Darwin ]]; then shared=-dynamiclib; else shared=-shared; fi
clang++ -O3 -ffp-contract=off -std=c++17 -fPIC "$shared" "$t/scan.cpp" -o "$d/build/scan.dylib"
clang++ -O3 -std=c++17 "$t/cgmap.cpp" -lz -o "$d/build/cgmap"
clang++ -O3 -std=c++17 gazing/studies/peritrich/match.cpp -o "$d/build/match"
node "$t/bank.mjs" "$d/build"
"$py" "$t/base.py"
"$py" "$t/scan.py" 1 153
"$py" "$t/windows.py" 1 153
"$py" "$t/dist.py" 153 1
"$py" "$t/freeze.py"
"$py" "$t/scan.py" 92 186
"$py" "$t/windows.py" 92 186
"$py" "$t/dist.py" 119
"$py" "$t/maps.py"
"$py" "$t/sites.py"
"$py" "$t/methyl.py"
"$py" "$t/lock.py"
for step in fungi eval audit rna support flanks export demo; do "$py" "$t/$step.py"; done
if command -v Rscript >/dev/null; then Rscript "$t/figure.R"; fi
if [[ ${RAW:-0} == 1 ]]; then
  "$py" "$t/raw.py" replay
  "$py" "$t/rna.py" available
fi
"$py" "$t/check.py" "$d"
