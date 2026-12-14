#!/usr/bin/env bash
## get_ce2_segemehl_bks_reads.R (CIRCexplorer2-segemehl): backsplice reads
## of each circRNA of CIRCexplorer2 annotate, on inputs whose answer is known
## by construction.
## - unstranded (default): reads are matched by coordinates only and get the
##   circRNA strand (the read strand is random); a read aligned on both
##   strands is reported once. Matching also by strand used to drop the
##   reads on the other strand (68 of 92 reads of a test circRNA).
## - stranded (-s): reads on the circRNA strand only; a circRNA with reads
##   only on the other strand is still rescued by the strand switch.
## - circRNAs whose coordinates CIRCexplorer2 adjusted (column 5 != 0) get
##   the reads within +-10 bp (-g), with the circRNA coordinates.
## Requires Rscript with data.table, optparse and R.utils (e.g. R_LIBS of an
## installation, or the Docker image). SCRIPT=<path> tests another version.
## From the repo root: bash tests/test_ce2_segemehl_bks_reads.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT=${SCRIPT:-$repo/src/utils/R/get_ce2_segemehl_bks_reads.R}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

## circularRNA_known.txt (CIRCexplorer2 annotate, 18 columns)
##   C1 chr1:1000-2000 +, coordinates kept (column 5 = 0)
##   C2 chr1:3000-4000 -, coordinates kept
##   C3 chr1:5000-6000 +, coordinates adjusted by CIRCexplorer2 (column 5 = 1)
known () { printf '%s\t%s\t%s\tcircular_RNA/1\t%s\t%s\t%s\t%s\t0,0,0\t1\t1000\t0\t1\tcircRNA\tG\tG_T\t1\tx\n' \
               "$1" "$2" "$3" "$4" "$5" "$2" "$2"; }
{ known chr1 1000 2000 0 +; known chr1 3000 4000 0 -; known chr1 5000 6000 1 +; } > "$tmp/known.txt"

## backsplice reads (testrealign circular reads: chr start end read score strand)
t=$'\t'
cat > "$tmp/reads.bed" <<EOF
chr1${t}1000${t}2000${t}r1${t}0${t}+
chr1${t}1000${t}2000${t}r2${t}0${t}-
chr1${t}1000${t}2000${t}r4${t}0${t}+
chr1${t}1000${t}2000${t}r4${t}0${t}-
chr1${t}3000${t}4000${t}r5${t}0${t}+
chr1${t}5003${t}6003${t}r6${t}0${t}-
chr1${t}8000${t}9000${t}r9${t}0${t}+
EOF
##   r1 C1 same strand; r2 C1 other strand; r4 C1 both strands (one read);
##   r5 C2, only on the other strand; r6 C3 shifted by 3 bp, other strand;
##   r9 no circRNA

run () {  # run <name> [options]; result: sorted chr start end read strand
    local name=$1; shift
    Rscript "$SCRIPT" -r "$tmp/reads.bed" -c "$tmp/known.txt" \
        -o "$tmp/$name.bed.gz" "$@" > "$tmp/$name.log" 2>&1 \
        || { echo "FAIL get_ce2_segemehl_bks_reads.R $* exited non-zero"; cat "$tmp/$name.log"; exit 1; }
    zcat "$tmp/$name.bed.gz" | cut -f 1-4,6 | sort > "$tmp/$name.txt"
}
expect () {  # expect <name> <description> <expected lines...>
    local name=$1 what=$2; shift 2
    printf '%s\n' "$@" | tr ' ' '\t' | sort > "$tmp/$name.exp"
    if diff "$tmp/$name.exp" "$tmp/$name.txt" > "$tmp/$name.diff"; then ok "$what"
    else bad "$what (< expected, > got)"; cat "$tmp/$name.diff"; fi
}

run unstr
expect unstr "unstranded: reads on both strands, circRNA strand, one line per read" \
    "chr1 1000 2000 r1 +" "chr1 1000 2000 r2 +" "chr1 1000 2000 r4 +" \
    "chr1 3000 4000 r5 -" \
    "chr1 5000 6000 r6 +"

run str -s
expect str "stranded (-s): same-strand reads, strand-switch rescue, adjusted coordinates" \
    "chr1 1000 2000 r1 +" "chr1 1000 2000 r4 +" \
    "chr1 3000 4000 r5 -" \
    "chr1 5000 6000 r6 +"

## no circRNAs: empty output, no error
: > "$tmp/empty.txt"
if Rscript "$SCRIPT" -r "$tmp/reads.bed" -c "$tmp/empty.txt" -o "$tmp/none.bed.gz" > "$tmp/none.log" 2>&1 \
   && [ -e "$tmp/none.bed.gz" ] && [ ! -s "$tmp/none.bed.gz" ]; then
    ok "no circRNAs: empty output"
else bad "no circRNAs"; cat "$tmp/none.log"; fi

[ $fail -eq 0 ] && echo "test_ce2_segemehl_bks_reads: all passed"
exit $fail
