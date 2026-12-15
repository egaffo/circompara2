#!/usr/bin/env bash
## filter_segemehl.R (testrealign / CIRCexplorer2-segemehl input) must keep
## every backsplice record of segemehl's .sngl.bed. It used to read
## `grep ";B\|C;" sngl.bed` with skip = 1: the grep already drops the track
## line, so the first backsplice record was lost, and since segemehl's
## multithreaded output order varies, a different read was lost in each run.
## Requires Rscript with data.table and optparse (e.g. R_LIBS of an
## installation). From the repo root: bash tests/test_filter_segemehl.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

## segemehl .sngl.bed: track line, then backsplice (B), circular split (C)
## and collinear split (R) records; the first record is a backsplice
t=$'\t'
cat > "$tmp/sngl.bed" << EOF
track name="SingleSplit:A1" description="segemehl sngl pred for /x/sample_unmapped.fastq.gz" visibility=2 itemRgb="On"
chr1${t}100${t}200${t}A1;B;read1;1${t}60${t}+
chr1${t}300${t}400${t}A1;R;read2;1${t}60${t}+
chr1${t}500${t}600${t}A1;C;read3;1${t}60${t}+
chr1${t}500${t}600${t}A1;C;read4;1${t}60${t}+
EOF
## transplice file with no same-chromosome backsplice
printf 'chr1,10,+,1,30,0,60\tchr2,50,+,31,30,0,60\tread9\n' > "$tmp/trns.txt"

run () {
    Rscript "$repo/src/utils/R/filter_segemehl.R" -i "$1" -t "$tmp/trns.txt" -q median_0 \
        -o "$tmp/splicesites.bed" -r "$tmp/reads.bed.gz" -l "$tmp/legacy.bed" > "$tmp/log" 2>&1 \
        || { echo "FAIL filter_segemehl.R exited non-zero"; cat "$tmp/log"; exit 1; }
}

run "$tmp/sngl.bed"
grep -qP '^chr1\t100\t200\t1\t' "$tmp/splicesites.bed" \
    && ok "first backsplice record kept (splicesites.bed)" \
    || { bad "first backsplice record lost"; cat "$tmp/splicesites.bed"; }
grep -qP '^chr1\t500\t600\t2\t' "$tmp/splicesites.bed" \
    && ok "circular split with 2 reads" || bad "chr1:500-600 should have 2 reads"
grep -qP '^chr1\t300\t' "$tmp/splicesites.bed" \
    && bad "collinear split reported as backsplice" || ok "collinear split not reported"
[ "$(zcat "$tmp/reads.bed.gz" | cut -f4 | sort | tr '\n' ' ')" = "read1 read3 read4 " ] \
    && ok "reads output: read1 read3 read4" || { bad "reads output"; zcat "$tmp/reads.bed.gz"; }
[ "$(wc -l < "$tmp/legacy.bed")" -eq 2 ] && ok "legacy output: 2 backsplices" \
    || { bad "legacy output"; cat "$tmp/legacy.bed"; }

## the result does not depend on the order of the records
{ head -1 "$tmp/sngl.bed"; tail -n +2 "$tmp/sngl.bed" | tac; } > "$tmp/sngl_rev.bed"
cp "$tmp/splicesites.bed" "$tmp/splicesites_1.bed"
run "$tmp/sngl_rev.bed"
cmp -s "$tmp/splicesites.bed" "$tmp/splicesites_1.bed" \
    && ok "same result with the records in another order" \
    || { bad "result depends on the record order"; diff "$tmp/splicesites_1.bed" "$tmp/splicesites.bed"; }

## no backsplice at all (e.g. a sample without circRNAs): empty tables, no error
head -1 "$tmp/sngl.bed" > "$tmp/sngl_empty.bed"
sed -n 3p "$tmp/sngl.bed" >> "$tmp/sngl_empty.bed"
run "$tmp/sngl_empty.bed"
[ "$(wc -l < "$tmp/splicesites.bed")" -eq 1 ] && [ ! -s "$tmp/legacy.bed" ] \
    && [ -z "$(zcat "$tmp/reads.bed.gz")" ] \
    && ok "no backsplice: header-only splicesites.bed, empty reads and legacy outputs" \
    || bad "no backsplice: unexpected outputs"

## empty trans-split file (it used to stop: "object 'V1' not found")
: > "$tmp/trns.txt"
run "$tmp/sngl.bed"
[ "$(wc -l < "$tmp/splicesites.bed")" -eq 3 ] && ok "empty trans-split file: 2 backsplices" \
    || { bad "empty trans-split file"; cat "$tmp/splicesites.bed"; }
run "$tmp/sngl_empty.bed"
[ "$(wc -l < "$tmp/splicesites.bed")" -eq 1 ] && ok "no splits at all: header only" || bad "no splits at all"

## a long backsplice (trans-split file) and no other one: it was ignored
printf 'chr1,30151,+,1,50,0,60\tchr1,101,+,51,50,0,60\tread9\n' > "$tmp/trns.txt"
run "$tmp/sngl_empty.bed"
[ "$(zcat "$tmp/reads.bed.gz")" = "chr1${t}100${t}30200${t}read9${t}60${t}+" ] \
    && ok "long backsplice only: reported" || { bad "long backsplice only"; zcat "$tmp/reads.bed.gz"; }

[ $fail -eq 0 ] && echo "test_filter_segemehl: all passed" || echo "test_filter_segemehl: FAILED"
exit $fail
