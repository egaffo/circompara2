#!/usr/bin/env bash
## Test for gtf_gene_spans.py (decision D2): host gene/intron annotation must
## work with GTFs lacking 'gene' records and with GENCODE attributes
## (gene_type instead of gene_biotype, different attribute order).
## Uses the test GTF and two GTFs derived from it. Requires python2 and
## bedtools on PATH. Run from the repo root: bash tests/test_gene_spans.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
gs="python2 $repo/src/utils/python/gtf_gene_spans.py"
GTF=$repo/test_circompara/annotation/CFLAR_HIPK3.gtf
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $1"; }
ko ()  { echo "FAIL $1"; fail=1; }

## gene-record-free GTF (UCSC/RefSeq-like)
awk -F'\t' '$3 != "gene"' "$GTF" > "$tmp/nogene.gtf"
## GENCODE-like: gene_type instead of gene_biotype, gene_type before gene_name
awk 'BEGIN{FS=OFS="\t"} {
       n = ""; t = ""
       if (match($9, /gene_name "[^"]+"; ?/)) { n = substr($9, RSTART, RLENGTH); sub(/gene_name "[^"]+"; ?/, "", $9); sub(/ ?$/, " ", n) }
       if (match($9, /gene_biotype "[^"]+"; ?/)) { t = substr($9, RSTART, RLENGTH); sub(/gene_biotype "[^"]+"; ?/, "", $9); sub(/ ?$/, " ", t) }
       sub(/gene_biotype/, "gene_type", t)
       sub(/; /, "; " t n, $9); print }' "$GTF" > "$tmp/gencode.gtf"
grep -q 'gene_biotype' "$tmp/gencode.gtf" && { ko "GENCODE-like GTF still has gene_biotype"; exit 1; }

for g in GTF nogene gencode; do
    f=$GTF; [ "$g" != GTF ] && f=$tmp/$g.gtf
    $gs -m genes "$f" > "$tmp/$g.genes.gtf"
    $gs -m exons "$f" | sort -u > "$tmp/$g.exons.gtf"
    ## same commands as collect_circrnas.py
    grep -w exon "$f" | sort -k1,1 -k4,4n | bedtools merge -s -c 7 -o distinct -i stdin | \
        sed -r 's/([^\t]+)\t([^\t]+)\t([^\t]+)\t([^\t]+)/\1\t\2\t\3\t\.\t\.\t\4/' > "$tmp/$g.merged.bed"
    bedtools subtract -s -a "$tmp/$g.genes.gtf" -b "$tmp/$g.merged.bed" | \
        sed 's/\tgene\t/\tintron\t/' > "$tmp/$g.introns.gtf"
done

## CFLAR and HIPK3 have no 'gene' record in the test GTF: spans from exons
grep -q $'^CFLAR\tjunk2\tgene\t50\t48175\t.\t+\t.\tgene_id "CFLAR_ENSG00000003402"; gene_name "CFLAR"; gene_biotype "protein_coding";$' "$tmp/GTF.genes.gtf" \
    && ok "CFLAR span derived from its transcripts" || ko "CFLAR span derived from its transcripts"
grep -q $'^HIPK3\tjunk2\tgene\t915\t96896\t' "$tmp/GTF.genes.gtf" \
    && ok "HIPK3 span derived from its transcripts" || ko "HIPK3 span derived from its transcripts"
[ "$(wc -l < "$tmp/GTF.genes.gtf")" -eq 7 ] && ok "7 genes" || ko "7 genes (got $(wc -l < "$tmp/GTF.genes.gtf"))"
grep -q 'CFLAR_ENSG00000003402' "$tmp/GTF.introns.gtf" \
    && ok "CFLAR has introns" || ko "CFLAR has introns"

## the three GTF flavours must give the same annotation
for g in nogene gencode; do
    for x in genes exons introns; do
        if diff -q "$tmp/GTF.$x.gtf" "$tmp/$g.$x.gtf" > /dev/null; then ok "$g: same $x as Ensembl GTF"
        else ko "$g: same $x as Ensembl GTF"; diff "$tmp/GTF.$x.gtf" "$tmp/$g.$x.gtf" | head -4; fi
    done
done

## fallbacks: gene_name -> gene -> gene_id; gene_biotype -> gene_type -> '.'
printf 'c1\ts\texon\t10\t20\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene "SYM1";\n'  > "$tmp/min.gtf"
printf 'c1\ts\texon\t30\t40\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene "SYM1";\n' >> "$tmp/min.gtf"
printf 'c2\ts\texon\t5\t9\t.\t-\t.\tgene_id "G2"; transcript_id "T2";\n'                  >> "$tmp/min.gtf"
printf 'c1\ts\texon\t5\t9\t.\t-\t.\tgene_id "G2"; transcript_id "T3";\n'                  >> "$tmp/min.gtf"
exp=$(printf 'c1\ts\tgene\t5\t9\t.\t-\t.\tgene_id "G2"; gene_name "G2"; gene_biotype ".";\nc1\ts\tgene\t10\t40\t.\t+\t.\tgene_id "G1"; gene_name "SYM1"; gene_biotype ".";\nc2\ts\tgene\t5\t9\t.\t-\t.\tgene_id "G2"; gene_name "G2"; gene_biotype ".";')
[ "$($gs "$tmp/min.gtf")" = "$exp" ] && ok "attribute fallbacks; same gene_id on 2 chromosomes" \
    || { ko "attribute fallbacks"; $gs "$tmp/min.gtf"; }

exit $fail
