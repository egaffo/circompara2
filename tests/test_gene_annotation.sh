#!/usr/bin/env bash
## gene_annotation.R with and without intergenic circRNAs. Without any
## intergenic circRNA it stopped ("Item 2 has 7 columns, inconsistent with
## item 1 which has 8 columns"), and so did the whole run.
## Requires Rscript with data.table, optparse and bedr (an installation or the
## Docker image). From the repo root: bash tests/test_gene_annotation.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }
t=$'\t'
## bedtools intersect -loj of the circRNA ends with the exons and introns
exonic () { for p in 101 200; do printf "chr1\t.\t.\t$p\t$p\t.\t$1\t.\tgene_id \"chr1:101-200:$1\";\tchr1\tx\texon\t50\t300\t.\t$1\t.\tgene_id \"G1\"; gene_name \"N1\"; gene_biotype \"protein_coding\";\n"; done; }
interg () { for p in 9001 9200; do printf "chr1\t.\t.\t$p\t$p\t.\t+\t.\tgene_id \"chr1:9001-9200:+\";\t.\t.\t.\t-1\t-1\t.\t.\t.\t.\n"; done; }
exonic + > "$tmp/exonic.gtf"
interg   > "$tmp/intergenic.gtf"
{ exonic -; interg; } > "$tmp/both.gtf"
{ interg; exonic -; } > "$tmp/intfirst.gtf"
for x in exonic:1 intergenic:1 both:2 intfirst:2; do
    n=${x#*:}; x=${x%:*}
    if Rscript "$repo/src/utils/R/gene_annotation.R" -c "$tmp/$x.gtf" -o "$tmp/$x" > "$tmp/log" 2>&1 \
       && [ "$(tail -n +2 "$tmp/$x/circ_to_genes.tsv" | wc -l)" -eq "$n" ] \
       && [ "$(tail -n +2 "$tmp/$x/gene_to_circ.tsv" | wc -l)" -eq "$n" ]; then ok "$x: $n circRNA(s) annotated"
    else bad "$x"; cat "$tmp/log"; head "$tmp/$x"/*.tsv; fi
done
grep -q "^chr1:100-200${t}.*G1" "$tmp/exonic/circ_to_genes.tsv" 2>/dev/null && ok "exonic: host gene" || bad "exonic: host gene"
## the biotype was read only if the first row of the table had one
for x in both intfirst; do
    grep '^chr1:100-200' "$tmp/$x/circ_to_genes.tsv" | grep -q protein_coding && ok "$x: gene biotype" || bad "$x: gene biotype lost"
done
exit $fail
