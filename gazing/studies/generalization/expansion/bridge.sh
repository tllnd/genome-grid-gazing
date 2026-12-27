#!/bin/bash
set -euo pipefail
w=gazing/studies/generalization/expansion
a=local-data/generalization/expansion
clang++ -O3 -std=c++17 "$w/junction.cpp" -o "$a/build/junction"
gzip -dc local-data/generalization/indexed/holdout/113/reference.fa.gz | awk '/^>/{if(n++)print ""; printf "%s\t",substr($1,2);next}{printf "%s",toupper($0)}END{print ""}' > "$a/build/worm.tsv"
zstd -dc "$a"/raw/*.zst | "$a/build/junction" "$a/build/worm.tsv" "$a/build/cov.bin" > "$a/build/gaps.tsv"
