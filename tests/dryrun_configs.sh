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
    ## forget the build state of earlier runs in the copied test dirs (if any),
    ## so every command of the configuration is listed
    rm -f "$work"/*/.sconsign.dblite
    ( cd "$work/$ds" && \
      CIRCOMPARA_HOME="$repo" scons -n -f "$repo/src/sconstructs/main.py" "$@" \
      > "$outdir/$label.log" 2>&1 )
    local rc=$?
    ## temporary work dir path made constant, so configurations can be diffed
    grep -v '^scons:' "$outdir/$label.log" | sed "s#$work#WORK#g" | sort > "$outdir/$label.txt"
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
run pe_RF_unstrcircs analysis   0 "HISAT2_EXTRA_PARAMS=--rna-strandness RF" "UNSTRANDED_CIRCS=True"
run lin_dcc         analysis    0 "LIN_COUNTER=dcc"
run lin_typo        analysis    1 "LIN_COUNTER=bedtools"
run bypass_lin_linmap analysis  0 "BYPASS=linear,linmap"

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
chk  pe_RF_eq    'fastq_rev_comp.py'                        "'--rna-strandness=RF' recognized"
chk  pe_unstranded '^DCC .* -N '                            'DCC unstranded for unstranded data'

## gene/intron annotation (D2): gene spans from gtf_gene_spans.py, not 'grep -w gene'
chk  pe_unstranded 'gtf_gene_spans.py -m genes .* > .*genes.gtf'  'gene spans by gtf_gene_spans.py'
nchk pe_unstranded 'grep -w gene '                                 'no grep for gene records'

## D6: mates get distinct IDs in the SE stream also with FIX_READ_HEADER=False
chk  pe_nofixheader "trim_read_header.py -k -s '.' -f .*unmapped_1.fastq.gz -r .*unmapped_2.fastq.gz" 'PE mate IDs made unique, header kept'
chk  pe_unstranded  "trim_read_header.py -s '.' -f .*unmapped_1.fastq.gz -r "                         'PE header trimmed by default'
nchk se_nofixheader 'trim_read_header.py'                                                              'SE reads concatenated as they are'

## linear fragments on the backsplice ends (phase 02): ccp2tools via
## ccp_bks_linear_counts.R; strandedness 0/1/2 as in featureCounts; circRNA
## IDs without strand (-n) unless the circRNAs are stranded
lin='ccp_bks_linear_counts.R -c .*circrna_collection/unique_circ_ids.gtf.gz -b .*circrna_linexp/bam_files.tsv'
chk  pe_unstranded    "$lin -s 0 -n -t 4 -o .*circrna_linexp/bks_lin_frag_counts.csv"  'linear counts unstranded, unstranded IDs'
chk  se_unstranded    "$lin -s 0 -n -t "  'linear counts unstranded (SE)'
chk  pe_RF            "$lin -s 2 -t "     'linear counts reverse-stranded for RF, stranded IDs'
chk  pe_RF_eq         "$lin -s 2 -t "     'linear counts reverse-stranded for RF (=)'
chk  pe_RF_allPE      "$lin -s 2 -t "     'linear counts reverse-stranded for RF (CIRC_MAPPING=PE)'
chk  pe_FR            "$lin -s 1 -t "     'linear counts forward-stranded for FR'
chk  se_R             "$lin -s 2 -t "     'linear counts reverse-stranded for SE R'
chk  se_F             "$lin -s 1 -t "     'linear counts forward-stranded for SE F'
chk  pe_RF_unstrcircs "$lin -s 2 -n -t "  'UNSTRANDED_CIRCS: unstranded IDs, both strands counted'
chk  lin_dcc          "$lin -s 0 -n -t "  'LIN_COUNTER=dcc falls back to ccp'
chk  lin_dcc          'LIN_COUNTER=dcc is deprecated'  'LIN_COUNTER=dcc deprecation message'
nchk lin_dcc          '^DCC .* -G '       'no DCC linear counting'
chk  lin_typo         'unknown LIN_COUNTER' 'unknown LIN_COUNTER rejected'
for cfg in pe_unstranded se_R pe_RF; do
    nchk $cfg 'bedtools coverage -counts' 'old bedtools linear counting gone'
    nchk $cfg 'parallel --pipepart'       'no chunked input for bedtools -sorted'
    chk  $cfg 'ccp_circrna_expression.R -c .* -l .*circrna_analyze/bks_lin_frag_counts.csv.list.txt' 'ccp_bks_linexp.csv made from bks_lin_frag_counts.csv'
done

chk  bypass_lin_linmap "trim_read_header.py -s '.' -f [^ ]*reads/readsA_1.fastq.gz -r [^ ]*reads/readsA_2.fastq.gz" 'BYPASS=linear,linmap without LINMAPS: circRNAs on the input reads'

echo "outputs in $outdir"
exit $fail
