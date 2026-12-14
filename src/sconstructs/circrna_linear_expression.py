'''
COMPUTE BACKSPLICES' LINEAR COUNTS FOR CLR (CIRCULAR TO LINEAR RATIO)

For each circRNA and sample, count the fragments that are linearly spliced
on the backsplice ends: a read has an intron ending on the base just before
the circRNA start, or starting on the base just after the circRNA end
(ccp2tools::write_lin_bks_counts(), called by ccp_bks_linear_counts.R).
With LIN_COUNT_UNSPLICED (default) the unspliced fragments with an aligned
block across a circRNA end (read-through/intronic reads) are counted too.
Mates of a pair count once (fragments are identified by read name), so
single-end and paired-end samples need no different setting.

Output: bks_lin_frag_counts.csv (long table: sample_id, circ_id, lin_start,
lin_end, lin_any, method, strand_specific, count_unspliced).
'''

import os, re
Import('*')

try:
    env = env_circrna_linexp.Clone()
except NameError as ne:
    vars = Variables('vars.py')
    vars.Add('CIRCRNAS', 'A GTF file with circRNA predictions', '')
    vars.Add('RUNS_DICT', '', '')


    env = Environment(ENV=os.environ, SHELL = '/bin/bash',
                      variables=vars)
    Help(vars.GenerateHelpText(env))
    unknown = vars.UnknownVariables()
    if unknown:
        print("Run sample: unknown variables", list(unknown.keys()))
        Exit(1)

env['CIRCOMPARA_HOME'] = env['ENV']['CIRCOMPARA_HOME']

env.SetDefault(LIN_COUNTER = 'ccp')
env.SetDefault(UNSTRANDED_CIRCS = False)
env.SetDefault(LIN_COUNT_UNSPLICED = True)
env.SetDefault(CPUS = 1)

if 'LIB_STRANDNESS' not in env:
    m = re.search(r'--rna-strandness[\s=]+([FR]{1,2})\b', str(env['HISAT2_EXTRA_PARAMS']))
    env['LIB_STRANDNESS'] = m.group(1) if m else ''

## featureCounts-like strandedness of the HISAT2 alignments:
## 0 unstranded, 1 read 1 (or the single read) on the transcript strand
## (F, FR), 2 read 1 on the opposite strand (R, RF; e.g. dUTP).
strand_specific_codes = {'': 0, 'F': 1, 'FR': 1, 'R': 2, 'RF': 2}
if env['LIB_STRANDNESS'] not in strand_specific_codes:
    print('Error: unknown library strandness "' + str(env['LIB_STRANDNESS']) + \
          '": use one of F, R, FR, RF in HISAT2_EXTRA_PARAMS (--rna-strandness)')
    Exit(1)
strand_specific = strand_specific_codes[env['LIB_STRANDNESS']]

## circRNA IDs carry the strand only for stranded circRNAs, as in
## reliable_circexp.csv (see analyze_circrnas.py): otherwise a circRNA gets
## the linear fragments of both strands.
no_strand_in_ids = ''
if not env['LIB_STRANDNESS'] or env['UNSTRANDED_CIRCS']:
    no_strand_in_ids = ' -n'

def writeBamList(target, source, env):
    ## one line per sample: BAM path <TAB> sample name
    with open(target[0].path, 'w') as listfile:
        for s, bam in zip(env['SAMPLE_NAMES'], source):
            listfile.write(bam.abspath + '\t' + s + '\n')
    return None

samples = sorted(env['RUNS_DICT'].keys())
bam_list = env.Command('bam_files.tsv',
                       [env['RUNS_DICT'][s]['LINEAR_ALIGNMENTS'] for s in samples],
                       writeBamList,
                       SAMPLE_NAMES = samples)
## the file content depends on the sample names too
env.Depends(bam_list, env.Value(samples))

count_unspliced = ' -u' if env['LIN_COUNT_UNSPLICED'] else ''

linexp_cmd = 'ccp_bks_linear_counts.R -c ${SOURCES[0]} -b ${SOURCES[1]} '\
             '-s ' + str(strand_specific) + no_strand_in_ids + count_unspliced + \
             ' -t $CPUS -o $TARGET'
linexp = env.Command('bks_lin_frag_counts.csv',
                     [env['CIRCRNAS'], bam_list,
                      [env['RUNS_DICT'][s]['LINEAR_ALIGNMENTS'] for s in samples]],
                     linexp_cmd)

Return('linexp')
