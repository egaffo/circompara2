#!/usr/bin/env bash
## D3: the genePred-with-gene-names file for CIRCexplorer2 (.genePred.wgn)
## must use gene IDs both when built by make_indexes.py and by the pipeline
## (check_indexes.py), and the gene of each transcript must be found by
## transcript ID. Runs make_indexes.py for real (INDEXES=GENEPRED: only
## gtfToGenePred) and compares its command with the pipeline's dry-run one.
## Requires scons 3.1.2/python2 and gtfToGenePred on PATH. From the repo root:
##   bash tests/test_genepred.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
GTF=$repo/test_circompara/annotation/CFLAR_HIPK3.gtf

## a GTF whose transcripts are not grouped by gene, plus a transcript
## without gene_name and one whose gene_id is empty
{ cat "$GTF"
  printf 'HIPK3\ts\texon\t100\t200\t.\t+\t.\tgene_id "GX"; transcript_id "TX1";\n'
  printf 'HIPK3\ts\texon\t300\t400\t.\t+\t.\tgene_id ""; transcript_id "TX2";\n'
} > "$tmp/ann.gtf"

( cd "$tmp" && CIRCOMPARA_HOME="$repo" scons -f "$repo/src/sconstructs/make_indexes.py" \
    INDEXES=GENEPRED GENOME="$repo/test_circompara/annotation/CFLAR_HIPK3.fa" \
    ANNOTATION="$tmp/ann.gtf" > "$tmp/make_indexes.log" 2>&1 ) \
    || { echo "FAIL make_indexes.py"; tail "$tmp/make_indexes.log"; exit 1; }
wgn=$tmp/annotation/ann.genePred.wgn

## expected: gene_id of each transcript_id from the GTF (transcript id if none)
awk -F'\t' '$3=="exon"{t=$9; sub(/.*transcript_id "/,"",t); sub(/".*/,"",t)
              g=$9; if (g ~ /gene_id "[^"]+"/) {sub(/.*gene_id "/,"",g); sub(/".*/,"",g)} else g=t
              print t"\t"g}' "$tmp/ann.gtf" | sort -u > "$tmp/expected"
cut -f1,2 "$wgn" | awk '{print $2"\t"$1}' | sort -u > "$tmp/got"
if diff "$tmp/expected" "$tmp/got" > "$tmp/diff"; then
    echo "ok   make_indexes.py: genePred.wgn column 1 = gene ID of each transcript"
else
    echo "FAIL make_indexes.py: genePred.wgn gene column"; head "$tmp/diff"; fail=1
fi
[ "$(cut -f2- "$wgn")" = "$(cat "$tmp/annotation/ann.genePred")" ] \
    && echo "ok   genePred.wgn columns 2.. are the genePred" \
    || { echo "FAIL genePred.wgn columns 2.. differ from the genePred"; fail=1; }

## the pipeline builds the same file with the same command
## compare commands with paths reduced to file names
norm () { sed -r 's#[^ ]*/([^ /]*genePred[^ /]*)#\1#g; s#CFLAR_HIPK3#ann#g'; }
cmd_mi=$(grep -A1 '^gtfToGenePred' "$tmp/make_indexes.log" | tail -1 | norm)
work=$(mktemp -d); cp -rL "$repo/test_circompara/." "$work/"
( cd "$work/analysis" && CIRCOMPARA_HOME="$repo" scons -n -f "$repo/src/sconstructs/main.py" > "$tmp/pipe.log" 2>&1 ) || true
cmd_ci=$(grep -A1 '^gtfToGenePred' "$tmp/pipe.log" | tail -1 | norm)
rm -rf "$work"
if [ -n "$cmd_ci" ] && [ "$cmd_mi" = "$cmd_ci" ]; then
    echo "ok   check_indexes.py uses the same command"
else
    echo "FAIL check_indexes.py command differs"; echo "  make_indexes: $cmd_mi"; echo "  pipeline:     $cmd_ci"; fail=1
fi
exit $fail
