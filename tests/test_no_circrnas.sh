#!/usr/bin/env bash
## No circRNA in any sample, as in a run of a single sample without circRNAs:
## the last steps must write their usual tables, with the header only.
## Requires Rscript with data.table, optparse and bedr. From the repo root:
##   bash tests/test_no_circrnas.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
R="$repo/src/utils/R"
check () { ## description, file, expected content
    if [ "$(cat "$2" 2>/dev/null)" = "$3" ]; then echo "ok   $1"
    else echo "FAIL $1: got"; cat "$2" 2>/dev/null; tail -3 "$tmp/log"; fail=1; fi
}

## backsplice read counts: empty files of two kinds (0 size, empty gzip)
d="$tmp/samples/s1/processings/circRNAs"; mkdir -p "$d/dcc" "$d/ciri_out"
: > "$d/dcc/s1.circular.reads.bed.gz"
gzip -c < /dev/null > "$d/ciri_out/s1.circular.reads.bed.gz"
ls "$d"/*/*.gz > "$tmp/reads.txt"; : > "$tmp/gtf.txt"
for s in "" -s; do
    o="$tmp/counts$s."; st=${s:+strand}
    Rscript "$R/get_circompara_counts.R" -i "$tmp/reads.txt" -t UN_IN_IU_MD -c "$tmp/gtf.txt" -q 2 -o "$o" $s > "$tmp/log" 2>&1 || { echo "FAIL get_circompara_counts.R $s: exit status"; fail=1; }
    check "collected reads $s" "${o}collected_reads.csv" '"sample_id","chr","start","end","read_id","strand","circ_method"'
    for t in union intersect union.intersected; do
        check "$t counts $s" "$o$t.csv" "$(printf 'sample_id\tchr\tstart\tend\t%sread.count\tn_methods\tcirc_methods' "${st:+$st	}")"
    done
    check "median counts $s" "${o}median.csv" "$(printf 'sample_id\tcirc_id\tread.count\tn_methods\tcirc_methods')"
    Rscript "$R/filter_and_cast_circexp.R" -i "${o}union.csv" -r 2 -m 2 -s "$tmp/reads.txt" -o "$tmp/rel$s.csv" > "$tmp/log" 2>&1
    check "reliable_circexp.csv $s" "$tmp/rel$s.csv" "$(printf 'circ_id\ts1')"
done

## gene annotation of no circRNA
gzip -c < /dev/null > "$tmp/anno.gtf.gz"
Rscript "$R/gene_annotation.R" -c "$tmp/anno.gtf.gz" -o "$tmp/anno" > "$tmp/log" 2>&1
check "circ_to_genes.tsv" "$tmp/anno/circ_to_genes.tsv" "$(printf 'circ_id\tcirc_strand\tgene_ids\tgene_names\tgene_biotypes\tgene_region\tsimple_gene_region\tgene_strand')"
check "gene_to_circ.tsv" "$tmp/anno/gene_to_circ.tsv" "$(printf 'gene_id\tgene_name\tcirc_id\tcirc_strand\tsimple_gene_region\tgene_biotype\tgene_strand\tgene_region')"

## read statistics: no read in the circRNA mappings
printf 'samples/s1/processings/fastqc/s1_fastqc/fastqc_data.txt:Total Sequences\t100\nsamples/s1/processings/hisat2_out/s1_hisat2.log:    40 (40.00%%) aligned 0 times\n' > "$tmp/stats.txt"
gzip -c < /dev/null > "$tmp/maps.gz"; mkdir "$tmp/rs"
Rscript "$R/collect_read_stats.R" -o "$tmp/rs" -r "$tmp/stats.txt" -l hisat2 -c "$tmp/maps.gz" > "$tmp/log" 2>&1
check "read statistics" "$tmp/rs/processing_and_mapped_read_counts.csv" "$(printf 'Sample\tRaw reads\tClean reads\tDropped\tLinearly unmapped\tLinearly mapped\ns1\t100\t100\t0\t40\t60')"
exit $fail
