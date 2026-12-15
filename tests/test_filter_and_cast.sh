#!/usr/bin/env bash
## Regression test for filter_and_cast_circexp.R (decision D1): a circRNA that
## passes the MIN_READS/MIN_METHODS filter in at least one sample must keep its
## real read count in every sample (0 only where it was not detected at all).
## Requires Rscript with optparse and data.table. Run from the repo root:
##   bash tests/test_filter_and_cast.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0

## circA: passes in S1 (5 reads, 3 methods), detected below threshold in S2
##        (1 read) and S3 (4 reads but 1 method) -> real counts kept
## circB: never passes (1 read / 1 method) -> dropped; its sample S4 has no
##        passing circRNA but must still be a column (all 0)
## circC: passes in S2 only, absent from S1/S3 -> 0
printf 'sample_id\tchr\tstart\tend\tread.count\tn_methods\tcirc_methods\n' > "$tmp/in.csv"
printf 'S1\tchr1\t100\t200\t5\t3\ta|b|c\n'  >> "$tmp/in.csv"
printf 'S2\tchr1\t100\t200\t1\t3\ta|b|c\n'  >> "$tmp/in.csv"
printf 'S3\tchr1\t100\t200\t4\t1\ta\n'      >> "$tmp/in.csv"
printf 'S4\tchr1\t300\t400\t1\t1\ta\n'      >> "$tmp/in.csv"
printf 'S2\tchr2\t10\t50\t7\t2\ta|b\n'      >> "$tmp/in.csv"

Rscript "$repo/src/utils/R/filter_and_cast_circexp.R" -i "$tmp/in.csv" -r 2 -m 2 -o "$tmp/out.csv"

expected=$(printf 'circ_id\tS1\tS2\tS3\tS4\nchr1:100-200\t5\t1\t4\t0\nchr2:10-50\t0\t7\t0\t0')
if [ "$(cat "$tmp/out.csv")" = "$expected" ]; then
    echo "ok   unstranded: real counts kept in every sample"
else
    echo "FAIL unstranded: got"; cat "$tmp/out.csv"; echo "expected"; echo "$expected"; fail=1
fi

## stranded table: same circRNA coordinates on two strands are distinct
printf 'sample_id\tchr\tstart\tend\tstrand\tread.count\tn_methods\tcirc_methods\n' > "$tmp/ins.csv"
printf 'S1\tchr1\t100\t200\t+\t5\t2\ta|b\n' >> "$tmp/ins.csv"
printf 'S2\tchr1\t100\t200\t+\t1\t1\ta\n'   >> "$tmp/ins.csv"
printf 'S2\tchr1\t100\t200\t-\t3\t1\ta\n'   >> "$tmp/ins.csv"
Rscript "$repo/src/utils/R/filter_and_cast_circexp.R" -i "$tmp/ins.csv" -r 2 -m 2 -o "$tmp/outs.csv"
expected=$(printf 'circ_id\tS1\tS2\nchr1:100-200:+\t5\t1')
if [ "$(cat "$tmp/outs.csv")" = "$expected" ]; then
    echo "ok   stranded: strands kept apart, real counts kept"
else
    echo "FAIL stranded: got"; cat "$tmp/outs.csv"; echo "expected"; echo "$expected"; fail=1
fi

## nothing passes: header-only output, no error
printf 'sample_id\tchr\tstart\tend\tread.count\tn_methods\tcirc_methods\nS1\tchr1\t1\t9\t1\t1\ta\n' > "$tmp/none.csv"
if Rscript "$repo/src/utils/R/filter_and_cast_circexp.R" -i "$tmp/none.csv" -r 2 -m 2 -o "$tmp/none.out" \
   && [ "$(head -c 7 "$tmp/none.out")" = "circ_id" ]; then
    echo "ok   no circRNA passes: header-only table"
else
    echo "FAIL no circRNA passes"; cat "$tmp/none.out" 2>/dev/null; fail=1
fi

## -s: samples without any circRNA (no row in the input) get a column of 0.
## Sample names are text: 001 must not become 1
for x in 001 S2 S0; do for m in dcc ciri_out; do
    echo "samples/$x/processings/circRNAs/$m/$x.circular.reads.bed.gz"
done; done > "$tmp/reads.txt"
printf 'sample_id\tchr\tstart\tend\tread.count\tn_methods\tcirc_methods\n001\tchr1\t100\t200\t5\t2\ta|b\n' > "$tmp/in0.csv"
Rscript "$repo/src/utils/R/filter_and_cast_circexp.R" -i "$tmp/in0.csv" -r 2 -m 2 -s "$tmp/reads.txt" -o "$tmp/out0.csv" || true
expected=$(printf 'circ_id\t001\tS0\tS2\nchr1:100-200\t5\t0\t0')
if [ "$(cat "$tmp/out0.csv" 2>/dev/null)" = "$expected" ]; then
    echo "ok   samples without circRNAs: columns of 0"
else
    echo "FAIL samples without circRNAs: got"; cat "$tmp/out0.csv" 2>/dev/null; fail=1
fi
head -1 "$tmp/in0.csv" > "$tmp/in1.csv"
Rscript "$repo/src/utils/R/filter_and_cast_circexp.R" -i "$tmp/in1.csv" -r 2 -m 2 -s "$tmp/reads.txt" -o "$tmp/out1.csv" || true
if [ "$(cat "$tmp/out1.csv" 2>/dev/null)" = "$(printf 'circ_id\t001\tS0\tS2')" ]; then
    echo "ok   no circRNA in any sample: header with all the samples"
else
    echo "FAIL no circRNA in any sample: got"; cat "$tmp/out1.csv" 2>/dev/null; fail=1
fi
exit $fail
