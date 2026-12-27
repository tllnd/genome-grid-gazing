#!/bin/bash
# Run at repository or archive root. Point src to the Stage 2 input cache.
set -euo pipefail
s=gazing/studies/unprompted
src=$1
d=$2
mkdir "$d"
node "$s/kernels.mjs" "$d"
clang++ -O3 -std=c++17 -ffp-contract=off "$s/discover.cpp" -o "$d/discover"
clang++ -O3 -std=c++17 "$s/match.cpp" -o "$d/match"
for t in E C; do
 "$d/discover" "$d" "$t" < "$src/old/$t.fa"
 shasum -a 256 "$d/$t-picks.tsv" "$d/$t-panel.bin" "$d/$t-pos.tsv" > "$d/$t.lock"
done
python3 "$s/summarize.py" "$d" "$src"
python3 "$s/cross.py" "$d" "$src"
python3 "$s/stability.py" "$d" "$src"
python3 "$s/shorter.py" "$d" "$src"
python3 "$s/probes.py" "$d" "$src"
python3 "$s/search.py" "$d" "$src" E C
python3 "$s/evidence.py" "$d" "$src"
zstd -dc "$src/inputs/SRR38064071.contigs.fa.zst" | awk '/^>SRR38064071_(53601|415618|494505|380494|412962|480158) /{print;getline;print}' > "$d/EA079.fa"
python3 "$s/anchor.py" "$d" "$src"
# The targeted follow-up uses extra sequence beyond the Stage 2 cache.
# Specify a third argument in MiB for the first mate and optional fourth for the second mate.
if [ "$#" -gt 2 ]; then
 python3 "$s/extend.py" "$d" "$src" "$3"
 if [ "$#" -gt 3 ]; then python3 "$s/extend.py" "$d" "$src" "$4" 2; fi
 python3 "$s/anchor.py" "$d" "$src" "$3" "${4:-0}"
fi
