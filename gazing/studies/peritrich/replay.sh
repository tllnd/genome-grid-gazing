#!/bin/bash
# Run at the archive root. Usage: bash gazing/studies/peritrich/replay.sh results replay [input-cache Figshare-folder]
set -euo pipefail
s=gazing/studies/peritrich
seed=$1
d=$2
mkdir "$d"
mkdir "$d/old" "$d/original"
cp "$seed"/old/*.tsv "$d/old/"
cp "$seed"/{peritrich.tsv,previous.tsv,ssu.fa,ref18.fa,ssuid.txt} "$d/"
shasum -c "$seed/lock.sha256"
bash "$s/compile.sh" "$d"
clang++ -O3 -std=c++17 "$s/match.cpp" -o "$d/match"
if [ "$#" = 4 ]; then
    ln -s "$(cd "$3" && pwd)" "$d/inputs"
    sources=$4
else
    mkdir "$d/inputs"
    python3 "$s/zoothamnium.py" "$d"
    python3 "$s/logan.py" "$d" $(awk -F '\t' 'NR>1&&$3~/^SRR/{print $3}' "$seed/stage2-results.tsv") $(cat "$seed/rna-runs.txt")
    awk -F '\t' 'FNR>1&&$1~/^raw_/{print substr($1,5),$2/1048576}' "$seed/RNA-inputs.tsv" "$seed/screened.tsv" | sort -u |
    while read -r run block; do python3 "$s/reads.py" "$d" "$block" "$run"; done
    sources="$d/original"
    for item in E.fa:64130725 C.fa:64130572 Epistylis_hentschel_genome.gff3:64132657; do
        file=$(echo "$item" | cut -d: -f1)
        id=$(echo "$item" | cut -d: -f2)
        curl -fsSL --retry 3 "https://ndownloader.figshare.com/files/$id" -o "$sources/$file"
    done
fi
gff=$sources/Epistylis_hentschel_genome.gff3
tags="U Z O T P A N H D B K V L I X Y"
python3 "$s/scan.py" "$d" $tags
python3 "$s/loci.py" "$d" $tags
python3 "$s/frame.py" "$d"
python3 "$s/queries.py" "$d" U P H A N L B V
python3 "$s/queries.py" "$d" X Y
python3 "$s/extend.py" "$d" U H A N L B V P Z T O
python3 "$s/search.py" "$d" rna dna=UHAPNLBV SRR1768423=144 SRR6486650=64 SRR6486646=64 ERR13669952=64 SRR6486644=64 SRR23937117=64 SRR36166457=64 SRR36166453=32 SRR6486654=32
python3 "$s/report.py" "$d"
python3 "$s/original.py" "$d" "$sources"
ORIGINAL=1 python3 "$s/search.py" "$d" dna=ECXY rna SRR6486645=64 SRR1768423=144 SRR6486650=64 SRR6486646=64 SRR6486654=32 ERR13669952=64 SRR6486644=64 SRR38064071=32 SRR38064072=32 SRR38054595=32 SRR38054597=32 SRR6486652=24 SRR10512982=24
python3 "$s/ledger.py" "$d"
python3 "$s/outside.py" "$d" "$gff"
python3 "$s/anchored.py" "$d"
python3 "$s/markers.py" "$d"
python3 "$s/augment.py" "$d"
python3 "$s/boundary.py" "$d" "$gff"
for table in ciliate-summary.csv ciliate-evidence.csv RNA-inputs.tsv screened.tsv concordance.tsv frame.tsv genomic-evidence.tsv bridges.tsv quality.tsv boundary/verified.tsv boundary/full-joins.tsv markers.tsv; do
    cmp "$seed/$table" "$d/$table"
done
echo 'Verified the full set of primary tables.'
