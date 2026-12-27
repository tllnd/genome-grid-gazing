#!/bin/bash
set -eu
# From the project root with its cached public reference data.
s=gazing/studies/arrays
d=local-data/arrays
mkdir -p "$d"
node "$s/kernels.mjs" "$d"
clang++ -std=c++17 -O3 -ffp-contract=off "$s/scan.cpp" -o "$d/scan"
clang++ -std=c++20 -O3 "$s/rank.cpp" -o "$d/rank"
python3 "$s/read.py" E sacCer3 hg38
python3 "$s/exons.py"
python3 "$s/rank.py" E sacCer3 hg38
node "$s/verify.mjs" sacCer3 hg38
python3 "$s/audit.py"
python3 "$s/check.py"
