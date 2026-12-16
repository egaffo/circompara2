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
outdir=$(cd "$outdir" && pwd)   # absolute: scons runs in other directories
fail=0

run () {
    local label=$1 ds=$2 expect=$3; shift 3
    local work; work=$(mktemp -d)
    cp -rL "$repo/test_circompara/." "$work/"
    ## forget the build state of earlier runs in the copied test dirs (if any),
    ## so every command of the configuration is listed
    rm -f "$work"/*/.sconsign.dblite
    ## mixed single-end and paired-end samples (PE_AS_SE checks)
    { cat "$work/analysis/meta.csv"; echo "../reads/readsA_1.fastq.gz,sample_S,"; } \
        > "$work/analysis/meta_mixed.csv"
    ## pre-computed alignments for the LINMAPS configurations
    touch "$work/reads/a.bam" "$work/reads/a.bam.bai" "$work/reads/b.bam" "$work/reads/b.bam.bai"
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
run lin_spliced     analysis    0 "LIN_COUNT_UNSPLICED=False"
run lin_unspl_typo  analysis    1 "LIN_COUNT_UNSPLICED=yes"
run bypass_lin_linmap analysis  0 "BYPASS=linear,linmap"
## BYPASS=linmap with the linear analysis needs the alignments of all samples
run linmap_none     analysis    1 "BYPASS=linmap"
run linmap_none_se  analysis_se 1 "BYPASS=linmap"
run linmap_none_circ analysis   1 "BYPASS=linmap,circular"
run linmap_partial  analysis    1 "BYPASS=linmap" "LINMAPS={'sample_A': '../reads/a.bam'}"
run linmap_all      analysis    0 "BYPASS=linmap" "LINMAPS={'sample_A': '../reads/a.bam', 'sample_B': '../reads/b.bam'}"
## paired-end reads processed as single-end reads (phase 03)
run pas             analysis    0 "PE_AS_SE=True"
run pas_RF          analysis    0 "PE_AS_SE=True" "HISAT2_EXTRA_PARAMS=--rna-strandness RF" "STRINGTIE_PARAMS=--rf"
run pas_FR          analysis    0 "PE_AS_SE=True" "HISAT2_EXTRA_PARAMS=--seed 1 --rna-strandness=FR"
run pas_trim        analysis    0 "PE_AS_SE=True" "PREPROCESSOR=trimmomatic"
run pas_trim_RF     analysis    0 "PE_AS_SE=True" "PREPROCESSOR=trimmomatic" "HISAT2_EXTRA_PARAMS=--rna-strandness RF"
run pas_nofixheader analysis    0 "PE_AS_SE=True" "FIX_READ_HEADER=False"
run pas_se          analysis_se 0 "PE_AS_SE=True"
run pas_mixed       analysis    0 "PE_AS_SE=True" "META=meta_mixed.csv"
run pas_bp_circular analysis    0 "PE_AS_SE=True" "BYPASS=circular"
run pas_bp_linear   analysis    0 "PE_AS_SE=True" "BYPASS=linear"
run pas_bp_linmap   analysis    0 "PE_AS_SE=True" "BYPASS=linear,linmap" "PREPROCESSOR=trimmomatic"
run pas_linmaps     analysis    0 "PE_AS_SE=True" "BYPASS=linmap" "LINMAPS={'sample_A': '../reads/a.bam', 'sample_B': '../reads/b.bam'}"
run pas_sp          analysis    0 "PE_AS_SE=True" "HISAT2_EXTRA_PARAMS=--sp 2,1"
run pas_bad_value   analysis    1 "PE_AS_SE=yes"
run pas_strip_id    analysis    0 "PE_AS_SE=True" "PE_AS_SE_STRIP_MATE_ID=True"
run pas_strip_bad   analysis    1 "PE_AS_SE=True" "PE_AS_SE_STRIP_MATE_ID=1"
run pas_R_on_pe     analysis    1 "PE_AS_SE=True" "HISAT2_EXTRA_PARAMS=--rna-strandness R"
run pas_mixed_RF    analysis    1 "PE_AS_SE=True" "META=meta_mixed.csv" "HISAT2_EXTRA_PARAMS=--rna-strandness RF"
run pas_linmaps_RF  analysis    1 "PE_AS_SE=True" "BYPASS=linmap" "HISAT2_EXTRA_PARAMS=--rna-strandness RF" "LINMAPS={'sample_A': '../reads/a.bam', 'sample_B': '../reads/b.bam'}"

## strand parameters that must hold
chk () { if grep -q -- "$2" "$outdir/$1.txt"; then echo "ok   $1: $3"; else echo "FAIL $1: $3"; fail=1; fi; }
nchk () { if grep -q -- "$2" "$outdir/$1.txt"; then echo "FAIL $1: $3"; fail=1; else echo "ok   $1: $3"; fi; }
chk  pe_RF       'tophat2 .*--library-type fr-secondstrand' 'TopHat2 SE stream is sense'
chk  pe_FR       'tophat2 .*--library-type fr-secondstrand' 'TopHat2 SE stream is sense (FR)'
chk  pe_RF       'then DCC .* -ss '                             'DCC second-strand on sense SE stream'
nchk pe_FR       'then DCC .* -N '                              'DCC not unstranded for FR'
chk  pe_RF_allPE 'tophat2 .*--library-type fr-firststrand'  'TopHat2 PE mode RF is first-strand'
nchk pe_RF_allPE 'then DCC .* -ss '                             'DCC first-strand on original RF pairs'
chk  se_R        'fastq_rev_comp.py'                        'SE R reads reverse complemented'
chk  pe_RF_eq    'fastq_rev_comp.py'                        "'--rna-strandness=RF' recognized"
chk  pe_unstranded 'then DCC .* -N '                            'DCC unstranded for unstranded data'
## CIRI2 input without the @PG line (paths), so that -T splits do not depend on the project path
chk  pe_unstranded 'zcat .*_bwa.sam.gz | grep -v "^@PG" > .*_bwa.sam.temp && perl .*CIRI' 'CIRI2 input SAM without @PG'

## BYPASS=linmap without (all) the pre-computed alignments: clear error
for cfg in linmap_none linmap_none_se linmap_none_circ linmap_partial; do
    chk  $cfg 'Error: BYPASS=linmap needs the pre-computed alignments' 'missing LINMAPS reported'
    nchk $cfg 'TypeError' 'no Python error'
done
chk  linmap_partial 'LINMAPS) of every sample.* Missing for: sample_B$' 'only the sample without alignments listed'

## CIRCexplorer2-segemehl backsplice reads: by strand only for stranded data
chk  pe_RF         'get_ce2_segemehl_bks_reads.R .*-o [^ ]* -s'  'CE2-segemehl reads matched by strand (RF)'
chk  se_R          'get_ce2_segemehl_bks_reads.R .*-o [^ ]* -s'  'CE2-segemehl reads matched by strand (SE R)'
chk  pe_unstranded 'get_ce2_segemehl_bks_reads.R '               'CE2-segemehl reads step present'
nchk pe_unstranded 'get_ce2_segemehl_bks_reads.R .* -s'          'CE2-segemehl reads by coordinates only (unstranded)'

## strand of the backsplice reads: which mate is antisense in the reads each
## aligner gets (original reads, or the sense single-end stream)
chk  pe_RF         'filter_segemehl.R .* -a 1 -b [^ ]*unsorted.sam.gz '  'segemehl RF pairs: mate 1 antisense'
chk  pe_FR         'filter_segemehl.R .* -a 2 -b [^ ]*unsorted.sam.gz '  'segemehl FR pairs: mate 2 antisense'
chk  se_R          'filter_segemehl.R .* -a 1 -b [^ ]*unsorted.sam.gz '  'segemehl R reads antisense'
chk  pe_RF         'get_ce2_bwa_circ_reads.py -i - -a 1 '   'BWA RF pairs: mate 1 antisense'
chk  pe_FR         'get_ce2_bwa_circ_reads.py -i - -a 2 '   'BWA FR pairs: mate 2 antisense'
chk  se_R          'get_ce2_bwa_circ_reads.py -i - -a 1 '   'BWA R reads antisense'
for cfg in pe_unstranded se_F se_unstranded pas_RF pe_RF_unstrcircs; do
    nchk $cfg 'filter_segemehl.R .* -a \|get_ce2_bwa_circ_reads.py -i - -a' 'no antisense mate'
done
run cf_RF          analysis    0 "CIRCRNA_METHODS=circrna_finder,dcc" "HISAT2_EXTRA_PARAMS=--rna-strandness RF"
run cf_RF_allPE    analysis    0 "CIRCRNA_METHODS=circrna_finder,dcc" "HISAT2_EXTRA_PARAMS=--rna-strandness RF" "CIRC_MAPPING=PE"
run cf_unstranded  analysis    0 "CIRCRNA_METHODS=circrna_finder,dcc"
chk  cf_RF         'awk -v sense=1 -f [^ ]*cf_filterChimout.awk' 'circRNA_finder: sense reads'
chk  cf_RF         'cfinder_switch_strand.py'     'circRNA_finder: strand switched'
nchk cf_RF         'get_dcc_bks_reads.R .* -i'    'DCC: sense reads'
nchk cf_RF_allPE   'awk -v sense=1\|cfinder_switch_strand.py' 'circRNA_finder: antisense original reads'
chk  cf_RF_allPE   'get_dcc_bks_reads.R .* -s -i' 'DCC: antisense original reads'
nchk cf_unstranded 'awk -v sense=1\|cfinder_switch_strand.py\|get_dcc_bks_reads.R .* -[si]$' 'unstranded: no strand settings'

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
## FastQC >= 0.13.0 takes --outdir, not -o
chk  pe_unstranded    'fastqc .*readsA_1.fastq.gz --outdir .* --extract'  'FastQC output directory as --outdir'
nchk pe_unstranded    'fastqc [^|;&]* -o '  'FastQC without -o'
chk  pe_unstranded    "$lin -s 0 -n -u -t 4 -o .*circrna_linexp/bks_lin_frag_counts.csv"  'linear counts unstranded, unstranded IDs'
chk  se_unstranded    "$lin -s 0 -n -u -t "  'linear counts unstranded (SE)'
chk  pe_RF            "$lin -s 2 -u -t "     'linear counts reverse-stranded for RF, stranded IDs'
chk  pe_RF_eq         "$lin -s 2 -u -t "     'linear counts reverse-stranded for RF (=)'
chk  pe_RF_allPE      "$lin -s 2 -u -t "     'linear counts reverse-stranded for RF (CIRC_MAPPING=PE)'
chk  pe_FR            "$lin -s 1 -u -t "     'linear counts forward-stranded for FR'
chk  se_R             "$lin -s 2 -u -t "     'linear counts reverse-stranded for SE R'
chk  se_F             "$lin -s 1 -u -t "     'linear counts forward-stranded for SE F'
chk  pe_RF_unstrcircs "$lin -s 2 -n -u -t "  'UNSTRANDED_CIRCS: unstranded IDs, both strands counted'
chk  lin_dcc          "$lin -s 0 -n -u -t "  'LIN_COUNTER=dcc falls back to ccp'
chk  lin_spliced      "$lin -s 0 -n -t "  'LIN_COUNT_UNSPLICED=False: spliced fragments only'
chk  lin_dcc          'LIN_COUNTER=dcc is deprecated'  'LIN_COUNTER=dcc deprecation message'
nchk lin_dcc          'then DCC .* -G '       'no DCC linear counting'
chk  lin_typo         'unknown LIN_COUNTER' 'unknown LIN_COUNTER rejected'
chk  lin_unspl_typo   'LIN_COUNT_UNSPLICED must be True or False' 'invalid LIN_COUNT_UNSPLICED rejected'
for cfg in pe_unstranded se_R pe_RF; do
    nchk $cfg 'bedtools coverage -counts' 'old bedtools linear counting gone'
    nchk $cfg 'parallel --pipepart'       'no chunked input for bedtools -sorted'
    chk  $cfg 'ccp_circrna_expression.R -c .* -l .*circrna_analyze/bks_lin_frag_counts.csv.list.txt' 'ccp_bks_linexp.csv made from bks_lin_frag_counts.csv'
done

## PE_AS_SE (phase 03): mates merged into one single-end stream, aligned and
## processed as single-end reads; stranded data made sense (strandness F)
pas='pe_as_se_reads.py'
chk  pas            "$pas -1 [^ ]*reads/readsA_1.fastq.gz -2 [^ ]*reads/readsA_2.fastq.gz | gzip -c > samples/sample_A/processings/pe_as_se/sample_A.pe_as_se.fq.gz" 'raw mates merged (no preprocessing)'
nchk pas            "$pas --revcomp-mate"  'unstranded: no reverse complement'
chk  pas            'hisat2 .* -U [^ ]*sample_A.pe_as_se.fq.gz --un-gz [^ ]*sample_A_unmapped.fastq.gz' 'HISAT2 single-end on the stream'
nchk pas            'hisat2 .* -1 '        'no paired-end HISAT2'
chk  pas            'hisat2 .* --no-softclip .* -U '  'HISAT2 without soft clipping'
nchk pe_unstranded  '--no-softclip'        'option off: HISAT2 soft clipping as before'
nchk pas_mixed      'hisat2 .*--no-softclip.* -U [^ ]*/reads/readsA_1.fastq.gz' 'mixed: single-end sample soft clipping as before'
chk  pas_sp         'hisat2 .* --sp 2,1 .* -U '  'user soft clipping penalty kept'
nchk pas_sp         '--no-softclip'        'user soft clipping penalty: no --no-softclip'
nchk pas            'samtools fastq -f 12' 'unaligned reads from --un-gz, not samtools fastq'
chk  pas            "trim_read_header.py -m -s '.' -f samples/sample_A/processings/hisat2_out/sample_A_unmapped.fastq.gz | gzip" 'mate number -> ID suffix for the circRNA stream'
nchk pas            'fastq_rev_comp.py'    'no further reverse complement'
chk  pas            'bwa mem .* [^ ]*sample_A.unmappedSE.fq.gz |'      'BWA on the single-end stream'
chk  pas            'segemehl.x .* -q [^ ]*sample_A.unmappedSE.fq.gz'  'segemehl on the single-end stream'
nchk pas            'segemehl.x .* -p '    'segemehl not paired-end'
chk  pas            'CIRCexplorer2 parse .* -t TopHat-Fusion '          'TopHat2 single-end'
nchk pas            'circexplorer2_tophat_pe\|tophat_pe'               'no TopHat2 paired-end mode'
chk  pas            'fastqc [^ ]*sample_A.pe_as_se.fq.gz'                'FastQC on the stream'
chk  pas            'get_stringtie_rawcounts.R .* -f [^ ]*sample_A.pe_as_se_fastqc/fastqc_data.txt ' 'StringTie raw counts with the stream read length'
chk  pas            'collect_read_stats.R .* --pe_as_se'  'read statistics count reads'
chk  pas            "$lin -s 0 -n -u -t "     'linear counts unstranded'
chk  pas            'then DCC .* -N '          'DCC unstranded'
nchk pe_unstranded  "$pas"                 'option off: no stream'
nchk pe_unstranded  '--pe_as_se'           'option off: read statistics as before'
chk  pas_RF         "$pas --revcomp-mate 1 -1 " 'RF: mate 1 reverse complemented'
chk  pas_RF         'hisat2 .* --rna-strandness F .* -U '       'RF: HISAT2 forward-stranded single-end'
nchk pas_RF         'rna-strandness RF'    'RF: no paired-end strandness left'
chk  pas_RF         'tophat2 .*--library-type fr-secondstrand' 'RF: TopHat2 sense reads'
chk  pas_RF         'then DCC .* -ss '         'RF: DCC second-strand'
nchk pas_RF         'then DCC .* -N '          'RF: DCC stranded'
chk  pas_RF         'find_circ.py .*--stranded'    'RF: find_circ stranded'
chk  pas_RF         "$lin -s 1 -u -t "        'RF: linear counts forward-stranded, stranded IDs'
chk  pas_RF         'stringtie .* --fr '   'RF: StringTie --rf -> --fr'
nchk pas_RF         'stringtie .* --rf '   'RF: no StringTie --rf'
nchk pas_RF         'fastq_rev_comp.py'    'RF: no second reverse complement'
chk  pas_FR         "$pas --revcomp-mate 2 -1 " 'FR: mate 2 reverse complemented'
chk  pas_FR         'hisat2 .* --seed 1 --rna-strandness=F .* -U ' 'FR (=): HISAT2 forward-stranded single-end'
chk  pas_FR         "$lin -s 1 -u -t "        'FR: linear counts forward-stranded'
chk  pas_trim       "$pas -1 [^ ]*readsA_1.fq.P.qtrim.gz [^ ]*readsA_1.fq.U.qtrim.gz -2 [^ ]*readsA_2.fq.P.qtrim.gz [^ ]*readsA_2.fq.U.qtrim.gz |" 'Trimmomatic: paired and unpaired survivors'
chk  pas_trim       'trimmomatic.* PE '    'Trimmomatic PE mode'
chk  pas_trim_RF    "$pas --revcomp-mate 1 -1 [^ ]*readsA_1.fq.P.qtrim.gz " 'Trimmomatic + RF'
chk  pas_nofixheader "trim_read_header.py -m -k -s '.' -f " 'FIX_READ_HEADER=False keeps the description'
chk  pas_mixed      "$pas -1 [^ ]*readsA_1.fastq.gz -2 "  'mixed: paired-end sample merged'
chk  pas_mixed      'hisat2 .* -U [^ ]*/reads/readsA_1.fastq.gz --un-gz [^ ]*sample_S_unmapped' 'mixed: single-end sample as before'
nchk pas_mixed      "trim_read_header.py -m [^|]*sample_S"  'mixed: no mate parsing for the single-end sample'
chk  pas_se         'no effect'            'only single-end samples: warning'
nchk pas_se         "$pas"                 'only single-end samples: no stream'
chk  pas_bp_circular 'hisat2 .* -U [^ ]*sample_A.pe_as_se.fq.gz' 'BYPASS=circular: HISAT2 single-end'
chk  pas_bp_circular 'stringtie '          'BYPASS=circular: StringTie runs'
nchk pas_bp_circular 'trim_read_header.py' 'BYPASS=circular: no circRNA stream'
chk  pas_bp_linear  "trim_read_header.py -m -s '.' -f [^ ]*sample_A_unmapped.fastq.gz" 'BYPASS=linear: circRNAs on unaligned reads'
nchk pas_bp_linear  '^stringtie '          'BYPASS=linear: no StringTie'
chk  pas_bp_linmap  "trim_read_header.py -m -s '.' -f [^ ]*sample_A.pe_as_se.fq.gz" 'BYPASS=linear,linmap: circRNAs on all the trimmed reads'
nchk pas_bp_linmap  'hisat2 '              'BYPASS=linear,linmap: no HISAT2'
chk  pas_linmaps    "trim_read_header.py -m -s '.' -f [^ ]*sample_A.pe_as_se.fq.gz" 'LINMAPS unstranded: circRNAs on the stream'
chk  pas_linmaps    "$lin -s 0 -n -u -t "     'LINMAPS unstranded: linear counts on the given BAMs'
chk  pas_bad_value  'PE_AS_SE must be True or False' 'invalid value rejected'
nchk pas            'pe_as_se_reads.py.* --strip-mate-id'   'mate IDs not stripped by default'
chk  pas_strip_id   'pe_as_se_reads.py --strip-mate-id -1 '  'PE_AS_SE_STRIP_MATE_ID: mate IDs stripped'
chk  pas_strip_bad  'PE_AS_SE_STRIP_MATE_ID must be True or False' 'invalid PE_AS_SE_STRIP_MATE_ID rejected'
chk  pas_R_on_pe    'needs the paired-end library type' 'single-end strandness with PE samples rejected'
chk  pas_mixed_RF   'mixed'                'stranded mixed SE/PE rejected'
chk  pas_linmaps_RF 'pre-computed alignments' 'stranded LINMAPS rejected'
chk  bypass_lin_linmap "trim_read_header.py -s '.' -f [^ ]*reads/readsA_1.fastq.gz -r [^ ]*reads/readsA_2.fastq.gz" 'BYPASS=linear,linmap without LINMAPS: circRNAs on the input reads'
## the option does not change single-end samples
if diff <(grep -v 'no effect' "$outdir/pas_se.txt") "$outdir/se_unstranded.txt" > /dev/null; then
    echo "ok   pas_se: commands identical to se_unstranded"
else
    echo "FAIL pas_se: commands differ from se_unstranded"; fail=1
fi

## reproducible output order of HISAT2 with several threads (phase 04)
chk  pe_unstranded '^set -o pipefail && cd .* && hisat2 .* -p 4 --reorder -1 ' 'HISAT2 PE --reorder'
chk  se_unstranded '^set -o pipefail && cd .* && hisat2 .* -p 4 --reorder -U ' 'HISAT2 SE --reorder'
chk  pas           'hisat2 .* --reorder -U .*pe_as_se.fq.gz'                   'HISAT2 PE_AS_SE --reorder'
## BWA-MEM results independent of CPUS
chk  pe_unstranded 'bwa mem -t 4 -K 100000000 -T 19 ' 'BWA-MEM fixed batch size'

echo "outputs in $outdir"
exit $fail
