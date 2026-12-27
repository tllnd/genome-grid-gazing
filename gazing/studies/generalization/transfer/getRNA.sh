#!/bin/bash
set -euo pipefail
d=local-data/generalization/transfer-v1/inputs
mkdir -p "$d"
for run in SRR11922316 SRR11922315 SRR11922314; do
 f="$d/$run.contigs.fa.zst"
 if [[ ! -f "$f" ]]; then
    curl --proto '=https' -fsSL --max-filesize 12000000 --max-time 120 --retry 2 "https://s3.amazonaws.com/logan-pub/c/$run/$run.contigs.fa.zst" -o "$f.part"
    zstd -qt "$f.part"
    mv "$f.part" "$f"
 fi
 shasum -a 256 "$f"
done
