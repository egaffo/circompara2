#!/usr/bin/env bash
## find_circ steps on a sample without (filtered) circRNAs. The grep in
## filter_findcirc_res.R exits 1 when no row has the required flags: fread()
## took it for an error and one such sample stopped the whole run.
## Also cfinder_compare.R: read.table() stops on an empty file.
## Requires Rscript with data.table, optparse and plyr. From the repo root:
##   bash tests/test_empty_circrna_results.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }
R="$repo/src/utils/R"
row () { printf 'chr1\t%s\t%s\ts1_%s\t3\t+\t3\t3\t%s\t40\ts1\t3\t0\tGTAG\t%s\t0\t0\t10\n' "$@"; }
hdr='#chrom\tstart\tend\tname\tn_reads\tstrand\tn_uniq\tuniq_bridges\tbest_qual_left\tbest_qual_right\ttissues\ttiss_counts\tedits\tanchor_overlap\tflags\n'
good='CIRCULAR,UNAMBIGUOUS_BP,ANCHOR_UNIQUE'

printf "$hdr" > "$tmp/none.bed"; : > "$tmp/none.reads"
{ printf "$hdr"; row 100 200 norm_1 40 LINEAR; } > "$tmp/linear.bed"
printf '>s1_norm_1 r1_1\nACGT\n' > "$tmp/linear.reads"
{ printf "$hdr"; row 100 200 circ_1 10 "$good"; } > "$tmp/lowqual.bed"
printf '>s1_circ_1 r1_1\nACGT\n' > "$tmp/lowqual.reads"
{ printf "$hdr"; row 100 200 circ_1 40 "$good"; row 300 400 norm_2 40 LINEAR; } > "$tmp/one.bed"
printf '>s1_circ_1 r1_1\nACGT\n>s1_norm_2 r2_1\nACGT\n' > "$tmp/one.reads"

for x in none:0 linear:0 lowqual:0 one:1; do
    n=${x#*:}; x=${x%:*}
    if Rscript "$R/filter_findcirc_res.R" -i "$tmp/$x.bed" -o "$tmp/$x.cand" -q 40 -f "$good" > "$tmp/log" 2>&1 \
       && [ "$(wc -l < "$tmp/$x.cand")" -eq "$n" ]; then ok "$x: $n filtered circRNA(s)"
    else bad "$x: filter_findcirc_res.R"; cat "$tmp/log"; touch "$tmp/$x.cand"; fi
    if Rscript "$R/get_findcirc_bks_reads.R" -s "$tmp/$x.reads" -c "$tmp/$x.cand" -r "$tmp/$x.gz" -l "$tmp/$x.list" > "$tmp/log" 2>&1 \
       && [ "$(zcat "$tmp/$x.gz" | grep -c .)" -eq "$n" ]; then ok "$x: $n backsplice read(s)"
    else bad "$x: get_findcirc_bks_reads.R"; cat "$tmp/log"; fi
done
[ "$(zcat "$tmp/one.gz" 2>/dev/null)" = $'chr1\t100\t200\tr1\t3\t+' ] && ok "one: read and strand reported" || bad "one: read record"

## circRNA_finder: empty result of one sample (b), or of all the samples
printf 'chr1\t100\t200\t0\t3\t+\n' > "$tmp/a.cf"; : > "$tmp/b.cf"
for x in a:b:1 b:a:1 b:b:0; do
    IFS=: read -r i j n <<< "$x"
    if Rscript "$R/cfinder_compare.R" -l "$i,$j" -i "$tmp/$i.cf,$tmp/$j.cf" -o "$tmp/cf.csv" > "$tmp/log" 2>&1 \
       && [ "$(tail -n +2 "$tmp/cf.csv" | grep -c .)" -eq "$n" ]; then ok "cfinder_compare.R $i,$j: $n row(s)"
    else bad "cfinder_compare.R $i,$j"; cat "$tmp/log"; fi
done

## DCC without circRNAs: header-only counts, empty coordinates
printf 'Chr\tStart\tEnd\tChimeric.out.junction\n' > "$tmp/dcc.n"; : > "$tmp/dcc.c"; : > "$tmp/chim"
if Rscript "$R/dcc_fix_strand.R" -c "$tmp/dcc.n" -d "$tmp/dcc.c" -o "$tmp/dcc.s" > "$tmp/log" 2>&1 \
   && [ "$(cat "$tmp/dcc.s")" = $'Chr\tStart\tEnd\tStrand\tChimeric.out.junction' ]; then ok "dcc_fix_strand.R: header only"
else bad "dcc_fix_strand.R"; cat "$tmp/log"; fi
if Rscript "$R/get_dcc_bks_reads.R" -r "$tmp/chim" -c "$tmp/dcc.s" -o "$tmp/dcc.gz" -s > "$tmp/log" 2>&1 \
   && [ -f "$tmp/dcc.gz" ] && [ ! -s "$tmp/dcc.gz" ]; then ok "get_dcc_bks_reads.R: no reads"
else bad "get_dcc_bks_reads.R"; cat "$tmp/log"; fi
exit $fail
