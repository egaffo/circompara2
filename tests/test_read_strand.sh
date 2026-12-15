#!/usr/bin/env bash
## Strand of the backsplice reads in stranded libraries. The strand of an
## alignment is the circRNA strand only for sense reads: the antisense mate
## (mate 1 of RF, mate 2 of FR) or read (R) must be switched. Each case below
## is a circRNA on the + strand, seen by a sense and by an antisense read.
## Requires python2, gawk/awk, Rscript with data.table, optparse and R.utils;
## pysam for the BWA part (skipped without it).
## From the repo root: bash tests/test_read_strand.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
U="$repo/src/utils"; fail=0
check () { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2' expected '$3'"; fail=1; fi; }
strands () { awk '{print $4 $6}' | sort | tr '\n' ' '; }

## segemehl: r1 read by mate 1 (antisense, -) and r2 by mate 2 (sense, +);
## r3 and r4 the same in the trans-split file, with the mate only in the SAM flag
t=$'\t'
printf 'track name="x"\nchr1\t100\t200\tA1;C;r1;1\t9\t-\nchr1\t100\t200\tA1;C;r2;2\t9\t+\n' > "$tmp/s.bed"
printf 'chr1,101,-,1,50,0,9\tchr1,30151,-,51,50,0,9\tr3\nchr1,30151,+,1,50,0,9\tchr1,101,+,51,50,0,9\tr4\n' > "$tmp/t.txt"
{ printf '@HD\tVN:1.0\n'
  printf 'r3\t83\tchr1\t101\t9\t50M\t=\t1\t0\t*\t*\tXC:Z:chr1,30151,-\n'
  printf 'r3\t163\tchr1\t1\t9\t100M\t=\t1\t0\t*\t*\tNH:i:1\n'
  printf 'r4\t163\tchr1\t30151\t9\t50M\t=\t1\t0\t*\t*\tXC:Z:chr1,101,+\n'; } | gzip -c > "$tmp/a.sam.gz"
seg () { Rscript "$U/R/filter_segemehl.R" -i "$tmp/s.bed" -t "$tmp/t.txt" -q median_0 -o "$tmp/o" -r "$tmp/r.gz" -l "$tmp/l" "$@" > "$tmp/log" 2>&1 || cat "$tmp/log"; zcat "$tmp/r.gz" | strands; }
check "segemehl, strand of the alignments by default" "$(seg)" "r1- r2+ r3- r4+ "
check "segemehl, mate 1 antisense (RF, R)" "$(seg -a 1 -b "$tmp/a.sam.gz")" "r1+ r2+ r3+ r4+ "
check "segemehl, mate 2 antisense (FR)"    "$(seg -a 2 -b "$tmp/a.sam.gz")" "r1- r2- r3- r4- "

## DCC: Chimeric.out.junction strand is that of the antisense read 1, DCC
## (first-strand mode, no -ss) gives the circRNA strand
rm -f "$tmp/r.gz"
printf 'Chr\tStart\tEnd\tStrand\tChimeric.out.junction\nchr1\t101\t200\t+\t1\n' > "$tmp/dcc"
printf 'chr1\t100\t-\tchr1\t201\t-\t1\t0\t0\tr1\t101\t50M50S\t151\t50S50M\n' > "$tmp/chim"
dcc () { rm -f "$tmp/r.gz"; Rscript "$U/R/get_dcc_bks_reads.R" -r "$tmp/chim" -c "$tmp/dcc" -o "$tmp/r.gz" -s "$@" > "$tmp/log" 2>&1 || cat "$tmp/log"; zcat "$tmp/r.gz" | strands; }
check "DCC, antisense reads" "$(dcc -i)" "r1+ "

## circRNA_finder assumes antisense reads (dUTP): not with sense reads
printf 'chr1\t201\t+\tchr1\t100\t+\t1\t0\t0\tr1\t151\t50M50S\t101\t50S50M\n' > "$tmp/chim"
cf () { awk "$@" -f "$U/bash/cf_filterChimout.awk" "$tmp/chim" | cut -d' ' -f1-4,6; }
check "circRNA_finder, antisense reads (default)" "$(cf)" "chr1 100 200 r1 -"
check "circRNA_finder, sense reads" "$(cf -v sense=1)" "chr1 100 200 r1 +"

## BWA: backsplice read r1 as mate 1, reverse; r2 as mate 2, forward
if python2 -c 'import pysam' 2> /dev/null; then
    S=$(printf 'A%.0s' $(seq 100))
    { printf '@HD\tVN:1.0\n@SQ\tSN:chr1\tLN:1000\n'
      printf 'r1\t81\tchr1\t151\t60\t50M50S\t=\t1\t0\t%s\t*\tSA:Z:chr1,101,-,50S50M,60,0;\n' "$S"
      printf 'r2\t161\tchr1\t151\t60\t50M50S\t=\t1\t0\t%s\t*\tSA:Z:chr1,101,+,50S50M,60,0;\n' "$S"
      printf 'r3\t16\tchr1\t151\t60\t50M50S\t*\t0\t0\t%s\t*\tSA:Z:chr1,101,-,50S50M,60,0;\n' "$S"; } > "$tmp/b.sam"
    bwa () { python2 "$U/python/get_ce2_bwa_circ_reads.py" -i "$tmp/b.sam" "$@" | strands; }
    check "BWA, strand of the alignments by default" "$(bwa)" "r1- r2+ r3- "
    check "BWA, mate 1 antisense (RF, R)" "$(bwa -a 1)" "r1+ r2+ r3+ "
    check "BWA, mate 2 antisense (FR)" "$(bwa -a 2)" "r1- r2- r3- "
else
    echo "skip BWA: no pysam"
fi
exit $fail
