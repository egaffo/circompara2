#!/usr/bin/env bash
## trim_install (cleanup of the Docker image) on a fake installation: files
## needed to run and licences are kept, the others removed; it stops when an
## expected file is missing. No tools needed. From the repo root:
##   bash tests/test_trim_install.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

sp=py2.7venv/lib/python2.7/site-packages
keep="tools/bedtools2/bin/bedtools tools/bedtools2/LICENSE tools/bedtools2/README.md
tools/samtools-1/samtools tools/samtools-1/bin/samtools tools/samtools-1/misc/x tools/samtools-1/LICENSE tools/samtools-1/README
tools/htslib-1/lib/libhts.so.3 tools/htslib-1/LICENSE tools/htslib-1/README
tools/segemehl-0/segemehl.x tools/segemehl-0/haarz.x tools/segemehl-0/licence.txt
tools/STAR-2/bin/Linux_x86_64_static/STAR tools/STAR-2/LICENSE tools/STAR-2/README.md tools/STAR-2/CHANGES.md
tools/bwa.kit/bwa tools/bwa.kit/README.md
tools/cufflinks-2/cufflinks tools/cufflinks-2/cuffdiff tools/cufflinks-2/LICENSE
tools/bowtie2-2/bowtie2-align-s tools/hisat2-2/hisat2-align-s tools/bowtie-1/bowtie-align-s
tools/CIRI_v2/CIRI2.pl tools/find_circ-8/find_circ.py
tools/R_libs/BH/DESCRIPTION tools/R_libs/ccp2tools/R/ccp2tools tools/R_libs/ccp2tools/libs/a.so tools/R_libs/ccp2tools/scripts/include/x
$sp/numpy/__init__.py $sp/numpy/testing/__init__.py"
gone="tools/bedtools2/src/a.cpp tools/samtools-1/sam.c tools/htslib-1/hts.c tools/htslib-1/lib/libhts.a tools/htslib-1/lib/pkgconfig/htslib.pc
tools/segemehl-0/libs/a.c tools/STAR-2/source/a.cpp tools/STAR-2/bin/MacOSX_x86_64/STAR tools/bwa.kit/resource-GRCh38/a.fa
tools/cufflinks-2/cuffnorm tools/cufflinks-2/cuffquant tools/cufflinks-2/gtf_to_sam
tools/bowtie2-2/bowtie2-align-s-debug tools/bowtie2-2/example/a tools/bowtie2-2/doc/a
tools/hisat2-2/hisat2-align-s-debug tools/hisat2-2/example/a tools/hisat2-2/doc/a
tools/bowtie-1/bowtie-align-s-debug tools/bowtie-1/genomes/a tools/bowtie-1/indexes/a tools/bowtie-1/reads/a tools/bowtie-1/doc/a tools/bowtie-1/SeqAn-1.1/a
tools/CIRI_v2/data/a tools/find_circ-8/test_data/a
tools/R_libs/BH/include/a.hpp tools/R_libs/ccp2tools/help/a $sp/numpy/core/tests/a.py"
for f in $keep $gone; do mkdir -p "$tmp/i/$(dirname "$f")"; echo x > "$tmp/i/$f"; done
cp -r "$tmp/i" "$tmp/broken"

"$repo/src/utils/bash/trim_install" "$tmp/i" > "$tmp/log" 2>&1 && ok "runs" || { bad "exit status"; cat "$tmp/log"; }
for f in $keep; do [ -e "$tmp/i/$f" ] || bad "removed: $f"; done
for f in $gone; do [ ! -e "$tmp/i/$f" ] || bad "not removed: $f"; done
[ $fail -eq 0 ] && ok "keeps the programs and licences, removes the rest"

## a tool update that changes the layout: error, with the missing path
mv "$tmp/broken/tools/segemehl-0/segemehl.x" "$tmp/broken/tools/segemehl-0/segemehl"
if "$repo/src/utils/bash/trim_install" "$tmp/broken" > "$tmp/log" 2>&1; then bad "no error for a missing program"
else grep -q 'not found: .*/segemehl-0/segemehl.x' "$tmp/log" && ok "stops when a program is missing" || bad "unclear error"; fi
[ -e "$tmp/broken/tools/segemehl-0/segemehl" ] && ok "does not remove the renamed program" || bad "removed the renamed program"

mkdir "$tmp/empty"
"$repo/src/utils/bash/trim_install" "$tmp/empty" > /dev/null 2>&1 && bad "accepts an empty directory" || ok "refuses a directory that is not an installation"
exit $fail
