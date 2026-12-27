#!/bin/bash
set -eu
src=gazing/studies/transfer
if test -d expected; then shasum -a 256 -c SHA256SUMS; fi
node "$src/panels.mjs"
node "$src/phase.mjs"
node "$src/coding.mjs"
Rscript "$src/metrics.R"
Rscript "$src/combine.R"
Rscript "$src/regions.R"
if test -d expected; then python3 "$src/check.py"; fi
