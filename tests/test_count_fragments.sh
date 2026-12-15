#!/usr/bin/env bash
## get_circompara_counts.R: a fragment found by several methods counts once,
## whatever the suffix of its read ID. The single-end reads of some methods
## have a suffix: "\1" and "\2" for the mates of paired-end samples, a bare
## "\" for single-end samples. The bare "\" was not removed: in single-end
## samples a read found by e.g. CIRI (r1) and DCC (r1\) counted twice.
## Requires Rscript with data.table, optparse and R.utils.
## From the repo root: bash tests/test_count_fragments.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
mk () { ## <method> <start> <read>...: circular.reads.bed.gz of sample s
    local d="$tmp/samples/s/processings/circRNAs/$1" st=$2; shift 2; mkdir -p "$d"
    for r in "$@"; do printf 'chr1\t%s\t200\t%s\t0\t+\n' "$st" "$r"; done | gzip -c > "$d/s.circular.reads.bed.gz"
    echo "$d/s.circular.reads.bed.gz" >> "$tmp/list.txt"
}
check () { ## <label> <expected fragments>
    rm -f "$tmp"/out.*
    Rscript "$repo/src/utils/R/get_circompara_counts.R" -i "$tmp/list.txt" -q 2 -t UN_IN -o "$tmp/out." $3 > "$tmp/log" 2>&1 || cat "$tmp/log"
    for t in union intersect; do
        n=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="read.count")c=i} NR>1{print $c}' "$tmp/out.$t.csv" 2>/dev/null)
        if [ "$n" = "$2" ]; then echo "ok   $1 ($t): $2 fragments"; else echo "FAIL $1 ($t): '$n' fragments, expected $2"; fail=1; fi
    done
}
for s in "" "-s"; do
    rm -rf "$tmp"/samples "$tmp"/list.txt
    mk ciri_out 100 r1 r2; mk dcc 101 'r1\' 'r2\'; mk find_circ_out 100 'r1\' 'revcomp_of_r2\'
    check "single-end${s:+, stranded}" 2 "$s"
    rm -rf "$tmp"/samples "$tmp"/list.txt
    mk ciri_out 100 r1 r2; mk dcc 101 'r1\1' 'r2\2'; mk find_circ_out 100 'r1\2' 'revcomp_of_r2\1'
    check "paired-end${s:+, stranded}" 2 "$s"
done
exit $fail
