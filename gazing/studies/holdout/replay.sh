#!/bin/bash
# Run from the unzipped project root. Outputs go into replay/, separate from results/.
set -euo pipefail
s=gazing/studies/holdout
d=replay
mkdir -p "$d"
shasum -a 256 -c results/lock.sha256
python3 "$s/fetch.py" "$d"
clang++ -O3 -ffp-contract=off -std=c++17 gazing/studies/arrays/scan.cpp -o "$d/scan"
clang++ -O3 -std=c++20 gazing/studies/arrays/rank.cpp -o "$d/rank"
node gazing/studies/arrays/kernels.mjs "$d"
while IFS=$'\t' read -r tag file sum url; do
    case "$file" in
        C.fa|E.fa|A.fna.gz|F.fasta.gz)
            node "$s/score.mjs" "$tag" "$d/input/$file" "$d/$tag"
            ;;
    esac
done < "$s/sources.tsv"
for tag in C F A; do
    python3 "$s/screen.py" "$d" "$tag"
    python3 "$s/evaluate.py" "$d" "$tag"
done
python3 "$s/confirm.py" "$d"
python3 "$s/overlap.py" "$d"
python3 "$s/audit.py" "$d" --write
cmp "$d/comparison.tsv" results/comparison.tsv
cmp "$d/C/summary.tsv" results/C/summary.tsv
for tag in C F A E; do
    cmp "$d/$tag/blind.sha256" "results/$tag/blind.sha256"
done
for tag in C F A; do
    cmp "$d/$tag/stats.json" "results/$tag/stats.json"
done
echo "Replayed the locked calls and matched the archived outcomes."
