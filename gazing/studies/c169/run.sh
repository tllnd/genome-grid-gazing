#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
case "${1-}" in ""|--fetch) ;; *) echo 'Usage: sh gazing/studies/c169/run.sh [--fetch]' >&2; exit 1 ;; esac
src=gazing/studies/c169
out=local-data/c169
node "$src/reference.mjs" "$@"
node "$src/scan.mjs"
Rscript --vanilla "$src/rank.R"
shasum -a 256 "$out/windows.tsv.gz" "$out/blind-peaks.tsv" > "$out/blind.sha256"
node "$src/tracks.mjs" "$@"
Rscript --vanilla "$src/evaluate.R"
node "$src/audit.mjs"
node "$src/followup.mjs"
node "$src/compare.mjs"
shasum -a 256 -c "$out/blind.sha256"
Rscript --vanilla "$src/figures.R"
shasum -a 256 "$out"/*.tsv "$out"/*.bed "$out/windows.tsv.gz" "$src"/*.mjs "$src"/*.R "$src"/*.sh "$src/frozen.tsv" > "$out/SHA256SUMS"
