#!/usr/bin/env bash
## Regression test: introns derived in collect_circrnas.py must not be whole
## gene bodies (bedtools merge -s must keep the strand in BED column 6).
## Requires bedtools on PATH. Run from the repository root:
##   bash tests/test_introns.sh
set -euo pipefail

GTF=test_circompara/annotation/CFLAR_HIPK3.gtf
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

## extract the commands from collect_circrnas.py would require SCons; keep
## them in sync by grepping the merge options used there
merge_opts=$(grep -o "bedtools merge -s[^|]*-i stdin" src/sconstructs/collect_circrnas.py)

grep -w exon "$GTF" | sort -k1,1 -k4,4n | eval "$merge_opts" | \
    sed -r 's/([^\t]+)\t([^\t]+)\t([^\t]+)\t([^\t]+)/\1\t\2\t\3\t\.\t\.\t\4/' \
    > "$tmp/merged_exons.bed"

strands=$(cut -f6 "$tmp/merged_exons.bed" | sort -u | tr '\n' ' ')
case "$strands" in
    *.*|"") echo "FAIL: merged exons have no strand in column 6 ($strands)"; exit 1;;
esac

## gene spans as in collect_circrnas.py
python2 src/utils/python/gtf_gene_spans.py -m genes "$GTF" > "$tmp/genes.gtf"
bedtools subtract -s -a "$tmp/genes.gtf" -b "$tmp/merged_exons.bed" \
    > "$tmp/introns.gtf"

gene_bp=$(awk '{s+=$5-$4+1} END{print s}' "$tmp/genes.gtf")
intron_bp=$(awk '{s+=$5-$4+1} END{print s}' "$tmp/introns.gtf")

if [ "$intron_bp" -ge "$gene_bp" ]; then
    echo "FAIL: intron bp ($intron_bp) >= gene bp ($gene_bp)"
    exit 1
fi
echo "OK: intron bp $intron_bp < gene bp $gene_bp; merged exon strands: $strands"
