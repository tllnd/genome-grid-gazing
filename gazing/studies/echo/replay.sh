#!/usr/bin/env bash
# From any directory. If supplied, paths resolve from the invoking directory.
set -euo pipefail
d="$(cd "$(dirname "$0")" && pwd)"
base="$(cd "$d/../../.." && pwd)"
ref="${1:-$base/local-data/conjectures/inputs/Epistylis_hentscheli_genome.fasta}"
out="${2:-$base/local-data/echo-replay}"
mode="${3:-all}"
if [[ ! -f "$ref" ]]; then echo "Supply the uncompressed E assembly as argument 1" >&2; exit 1; fi
if [[ -e "$out" ]]; then echo "Choose a fresh output directory" >&2; exit 1; fi
if [[ "$mode" != panel && "$mode" != all ]]; then echo "Expected panel or all" >&2; exit 1; fi
node --test "$d/echo.test.mjs"
for t in dev test; do
  node "$d/run.mjs" "$ref" "$d/panel.tsv" "$out" "$t"
  python3 "$d/analyze.py" "$out" "$t"
done
node "$d/sensitivity.mjs" "$ref" "$d/panel.tsv" "$out"
if [[ "$mode" == all ]]; then
  node "$d/genome.mjs" "$ref" "$d/loci.tsv" "$out"
  node "$d/genome.mjs" "$ref" "$d/loci.tsv" "$out" --combined
  node "$d/genome.mjs" "$ref" "$d/loci.tsv" "$out" --audit
fi
python3 "$d/verify.py" "$out" "$mode"
