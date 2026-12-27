#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
if [[ $# != 2 ]]; then echo "Use bash run.sh FASTA NEW_OUTPUT_DIRECTORY" >&2; exit 1; fi
if [[ -e "$2" ]]; then echo "Choose a fresh directory." >&2; exit 1; fi
node "$src/scan.mjs" "$1" "$2"
node "$src/controls.mjs" "$2"
python3 "$src/summarize.py" "$2"
python3 "$src/check.py" "$2"
if command -v Rscript >/dev/null; then Rscript "$src/plot.R" "$2"; fi
