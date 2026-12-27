#!/bin/sh
# Run from any directory. All local results live below the ignored pilot folder.
set -eu
cd "$(dirname "$0")/../../../.."
src=gazing/studies/c169/identity
out=local-data/c169/identity
case "${1-}" in ""|--fetch|--summarize) ;; *) echo "Usage: sh $src/run.sh [--fetch|--summarize]" >&2; exit 1 ;; esac
export PYTHONDONTWRITEBYTECODE=1
shasum -a 256 -c local-data/c169/blind.sha256
python3 "$src/inputs.py" "$@"
if [ "${1-}" != "--summarize" ]; then
    python3 "$src/prepare.py"
    python3 "$src/proteins.py"
    python3 "$src/domains.py"
    python3 "$src/search.py"
    python3 "$src/family.py"
    (
        cd "$out"
        pkg=infernal-1.1.5
        if [ ! -x "$pkg/src/cmsearch" ] || [ ! -x "$pkg/hmmer/src/hmmsearch" ]; then
            tar -xzf "ref/$pkg.tar.gz"
            (cd "$pkg" && ./configure && make -j4)
        fi
        gzip -dc ref/Rfam.cm.gz > Rfam.cm
        "$pkg/src/cmsearch" --cpu 3 --cut_ga --noali --tblout rfam.tbl Rfam.cm rna.fa > rfam.log
        gzip -dc ref/Pfam-A.hmm.gz | "$pkg/hmmer/src/hmmsearch" --cpu 0 --cut_ga --noali --domtblout pfam.dom - proteins.fa > pfam.log
    )
fi
python3 "$src/domains.py" parse
python3 "$src/evidence.py"
python3 "$src/follow.py"
python3 "$src/strain.py"
python3 "$src/introns.py"
python3 "$src/neighborhood.py"
node "$src/perturb.mjs"
python3 "$src/classify.py"
Rscript --vanilla "$src/figure.R"
python3 "$src/verify.py"
shasum -a 256 "$out"/*.tsv "$out"/*.bed "$out"/*.fa "$src"/*.py "$src"/*.mjs "$src"/*.sh "$src"/*.R "$src"/*.tsv > "$out/SHA256SUMS"
