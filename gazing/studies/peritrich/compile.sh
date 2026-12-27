#!/bin/bash
set -euo pipefail
d=$1
mkdir -p "$d"
a=gazing/studies/arrays
clang++ -O3 -ffp-contract=off -std=c++17 "$a/scan.cpp" -o "$d/scan"
sed 's/y\[j-lo\]=mag;/V z={};z[x[j]]=1;y[j-lo]=z;/' "$a/scan.cpp" >"$d/dna.cpp"
grep -Fq 'z[x[j]]=1' "$d/dna.cpp"
clang++ -O3 -ffp-contract=off -std=c++17 "$d/dna.cpp" -o "$d/dna"
clang++ -O3 -std=c++20 "$a/rank.cpp" -o "$d/rank"
node "$a/kernels.mjs" "$d"
