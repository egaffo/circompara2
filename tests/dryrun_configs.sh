#!/usr/bin/env bash
## Parse the whole SCons build graph ('scons -n', nothing is executed) for
## several configurations of the test dataset. Catches Python/SCons errors in
## the SConscripts without needing the aligners or real data.
## Requires: python2.7 + scons 3.1.2 on PATH. Usage, from the repo root:
##   bash tests/dryrun_configs.sh [outdir]
## The commands of each configuration are saved in <outdir>/<label>.txt
## (sorted) so they can be diffed between two commits.
set -uo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
outdir=${1:-$(mktemp -d)}
mkdir -p "$outdir"
fail=0

run () {
    local label=$1 ds=$2 expect=$3; shift 3
    local work; work=$(mktemp -d)
    cp -rL "$repo/test_circompara/." "$work/"
    ( cd "$work/$ds" && \
      CIRCOMPARA_HOME="$repo" scons -n -f "$repo/src/sconstructs/main.py" "$@" \
      > "$outdir/$label.log" 2>&1 )
    local rc=$?
    grep -v '^scons:' "$outdir/$label.log" | sort > "$outdir/$label.txt"
    if [ "$rc" -ne "$expect" ]; then
        echo "FAIL $label: exit $rc (expected $expect)"; tail -5 "$outdir/$label.log"; fail=1
    else
        echo "ok   $label"
    fi
    rm -rf "$work"
}

run pe_unstranded   analysis    0
run pe_RF           analysis    0 "HISAT2_EXTRA_PARAMS=--rna-strandness RF"
run pe_FR           analysis    0 "HISAT2_EXTRA_PARAMS=--rna-strandness FR"
run pe_RF_eq        analysis    0 "HISAT2_EXTRA_PARAMS=--rna-strandness=RF"
run pe_RF_allPE     analysis    0 "HISAT2_EXTRA_PARAMS=--rna-strandness RF" "CIRC_MAPPING=PE"
run se_unstranded   analysis_se 0
run se_R            analysis_se 0 "HISAT2_EXTRA_PARAMS=--rna-strandness R"
run se_F            analysis_se 0 "HISAT2_EXTRA_PARAMS=--rna-strandness F"
run empty_methods   analysis    0 "CIRCRNA_METHODS="
run bypass_circular analysis    0 "BYPASS=circular"
run bypass_linear   analysis    0 "BYPASS=linear"
run transcriptome   analysis    0 "TOGGLE_TRANSCRIPTOME_RECONSTRUCTION=True"
run trimmomatic     analysis    0 "PREPROCESSOR=trimmomatic"
run typo_method     analysis    1 "CIRCRNA_METHODS=ciri,cirri"
run pe_nofixheader  analysis    0 "FIX_READ_HEADER=False"
run se_nofixheader  analysis_se 0 "FIX_READ_HEADER=False"

## strand parameters that must hold
chk () { if grep -q -- "$2" "$outdir/$1.txt"; then echo "ok   $1: $3"; else echo "FAIL $1: $3"; fail=1; fi; }
nchk () { if grep -q -- "$2" "$outdir/$1.txt"; then echo "FAIL $1: $3"; fail=1; else echo "ok   $1: $3"; fi; }
chk  pe_RF       'tophat2 .*--library-type fr-secondstrand' 'TopHat2 SE stream is sense'
chk  pe_FR       'tophat2 .*--library-type fr-secondstrand' 'TopHat2 SE stream is sense (FR)'
chk  pe_RF       '^DCC .* -ss '                             'DCC second-strand on sense SE stream'
nchk pe_FR       '^DCC .* -N '                              'DCC not unstranded for FR'
chk  pe_RF_allPE 'tophat2 .*--library-type fr-firststrand'  'TopHat2 PE mode RF is first-strand'
nchk pe_RF_allPE '^DCC .* -ss '                             'DCC first-strand on original RF pairs'
chk  se_R        'fastq_rev_comp.py'                        'SE R reads reverse complemented'
chk  se_R        'bedtools coverage -counts -sorted -S'     'linear counts on sense strand for SE R'
chk  pe_RF_eq    'fastq_rev_comp.py'                        "'--rna-strandness=RF' recognized"
chk  pe_unstranded '^DCC .* -N '                            'DCC unstranded for unstranded data'

## gene/intron annotation (D2): gene spans from gtf_gene_spans.py, not 'grep -w gene'
chk  pe_unstranded 'gtf_gene_spans.py -m genes .* > .*genes.gtf'  'gene spans by gtf_gene_spans.py'
nchk pe_unstranded 'grep -w gene '                                 'no grep for gene records'

## D6: mates get distinct IDs in the SE stream also with FIX_READ_HEADER=False
chk  pe_nofixheader "trim_read_header.py -k -s '.' -f .*unmapped_1.fastq.gz -r .*unmapped_2.fastq.gz" 'PE mate IDs made unique, header kept'
chk  pe_unstranded  "trim_read_header.py -s '.' -f .*unmapped_1.fastq.gz -r "                         'PE header trimmed by default'
nchk se_nofixheader 'trim_read_header.py'                                                              'SE reads concatenated as they are'

echo "outputs in $outdir"
exit $fail
