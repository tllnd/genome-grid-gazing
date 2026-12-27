#!/bin/sh
# From the repository root. Optional arguments: output and unpacked hg38 directory.
set -eu
out=${1:-local-data/fourier}
node --test gazing/tests/fourier.test.mjs
node gazing/studies/scan.mjs "$out" "${2:-}"
for stage in fit edges figures
do
  Rscript --vanilla "gazing/studies/$stage.R" "$out"
done
shasum -a 256 gazing/studies/*.mjs gazing/studies/*.R gazing/studies/run.sh \
  gazing/tests/fourier.test.mjs "$out"/manifest.json "$out"/audio-power.f32le \
  "$out"/*.tsv "$out"/*.tsv.gz "$out"/fit-session.txt "$out"/*.pdf "$out"/*.png > "$out"/SHA256SUMS
