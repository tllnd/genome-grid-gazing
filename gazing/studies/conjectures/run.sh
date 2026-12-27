#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
D=gazing/studies/conjectures
export ROOT="${1:-local-data/conjectures/replay}"
export INPUT="${INPUT:-local-data/conjectures/inputs}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$D/verify.py" --before
python3 "$D/fixture.py"
node "$D/stage0.mjs"
python3 "$D/checks.py"
node "$D/scan.mjs"
node "$D/rank.mjs"
node "$D/phase.mjs"
node "$D/lags.mjs"
python3 "$D/labels.py" --portable
python3 "$D/retrieve.py"
python3 "$D/mix.py"
cp "$INPUT/replay/"{genes.tsv,pfam.txt} "$ROOT/S/"
python3 "$D/skew.py"
mkdir "$ROOT/H"
cp "$INPUT/replay/panel.tsv" "$ROOT/H/"
node "$D/human.mjs"
cp "$INPUT/replay/"{key,isoforms}.tsv "$ROOT/H/"
python3 "$D/human_result.py"
node "$D/robust.mjs"
node "$D/contrast.mjs"
python3 "$D/joined.py" --portable
python3 "$D/verify.py"
cp "$D/coverage.tsv" "$ROOT/"
if [ -f "$D/summary.py" ]; then python3 "$D/summary.py"; fi
if command -v Rscript >/dev/null && [ -f "$D/figure.R" ]; then Rscript "$D/figure.R"; fi
