'''
This SConscript performs RNA-seq analysis for each sample specified in the metadata file.
In addition, it merges transcript annotation derived from each sample.
The metadata file given as input must be comma separated and must have the following columns:

file        :the path to the reads file. If paired-end use one row per read file,
             setting the same sample name
sample      :the sample name/ID

meta.csv example:

file,sample,condition,adapter,translocation
/home/user/data/reads/SRR445566.fastq.gz,SRR445566
/home/user/data/reads/SRR534325_1.fastq.gz,SRR534325
/home/user/data/reads/SRR534325_2.fastq.gz,SRR534325
/home/user/data/reads/SRR534326_1.fastq.gz,SRR534325
/home/user/data/reads/SRR534326_2.fastq.gz,SRR534325
'''

import os, csv, itertools, collections, re, errno, ast
from collections import defaultdict

def SymLink(target, source, env):
    try:
        os.symlink(os.path.abspath(str(source[0])), os.path.abspath(str(target[0])))
    except OSError, e:
        if e.errno == errno.EEXIST:
            os.unlink(os.path.abspath(str(target[0])))
            os.symlink(os.path.abspath(str(source[0])), os.path.abspath(str(target[0])))



def get_matching_nodes(nodelist, rexpression, abspath = False):
    files = []        
    for node in Flatten(nodelist):
        path = node.path
        if abspath:
            path = node.abspath
        if re.match(rexpression, path):
            files.append(node)
    return files

## Define an action to write text lines in a file
def writeLines(target, source, env):
    ''' Generate a text file with sources file absolute paths as lines. 
    :param source: the source nodes to be listed in the target file.
    :param target: the output file.'''
    
    with open(target[0].path, 'w') as txtfile:
        for line in source:
            txtfile.write(line.abspath)
            txtfile.write('\n')

    return None

WriteLinesInTxt = Builder(action = writeLines, suffix = '.txt')

## GET PROGRAM ARGUMENTS
variables_file = 'vars.py'
vars = Variables(variables_file)

# basic parameters
vars.Add('META', 
         'The metadata table file where you specify the project samples, etc.', 
         'meta.csv')
vars.Add('ANNOTATION', 
         'Gene annotation file (like Ensembl GTF/GFF)', 
         '')
vars.Add('GENOME_FASTA', 
         'The FASTA file with the reference genome', 
         '')
vars.Add('CIRCRNA_METHODS', 
         'Comma separated list of circRNA detection methods to use. '\
         'Repeated values will be collapsed. Currently supported: ciri, findcirc, '\
         'circexplorer2_star, circexplorer2_bwa, circexplorer2_segemehl, '\
         'circexplorer2_tophat, dcc, testrealign, circrna_finder. ',
         'circexplorer2_bwa,'\
         'circexplorer2_segemehl,'\
         'circexplorer2_star,'\
         'circexplorer2_tophat,'\
         'ciri,'\
         'findcirc,'\
         'dcc')

# non-basic parameters
vars.Add('CPUS', 
         'Set number of CPUs', 
         '1')
vars.Add('GENEPRED', 
         'The genome annotation in GenePred format', 
         '')

## aligners indexes
vars.Add('GENOME_INDEX', 
         '''The index of the reference genome for HISAT2''', 
         '')
vars.Add('SEGEMEHL_INDEX', 
         '''The .idx index for segemehl''', 
         '')
vars.Add('BWA_INDEX', 
         '''The index of the reference genome for BWA''',
         '')
vars.Add('BOWTIE2_INDEX', 
         '''The index of the reference genome for BOWTIE2''',
         '')
vars.Add('BOWTIE_INDEX', 
         '''The index of the reference genome for BOWTIE '''\
         '''when using CIRCexplorer2_tophat''','')

vars.Add('STAR_INDEX', 
         'The directory path where to find Star genome index', 
         '')

## aligners extra parameters
vars.Add('HISAT2_EXTRA_PARAMS', 
         '''Extra parameters to add to the HISAT2 aligner fixed '''\
         '''parameters '--dta --dta-cufflinks --rg-id <SAMPLE> --no-discordant '''\
         '''--no-mixed'. For instance, '--rna-strandness FR' if stranded reads'''\
         ''' are used.''', 
         '--seed 123')
vars.Add('BWA_PARAMS',
         'Extra parameters for BWA',
         '-T 19')
vars.Add('SEGEMEHL_PARAMS', 
         'SEGEMEHL extra parameters', 
         '-D 0')
vars.Add('TOPHAT_PARAMS', 
         'Extra parameters to pass to TopHat', 
         '')
vars.Add('STAR_PARAMS', 
         'Extra parameters to pass to STAR', 
         '--runRNGseed 123 --outSJfilterOverhangMin 15 15 15 15 --alignSJoverhangMin 15 '\
         '--alignSJDBoverhangMin 15 --seedSearchStartLmax 30 --outFilterScoreMin 1 '\
         '--outFilterMatchNmin 1 --outFilterMismatchNmax 2 --chimSegmentMin 15 '\
         '--chimScoreMin 15 --chimScoreSeparation 10 --chimJunctionOverhangMin 15')
vars.Add('BOWTIE2_PARAMS', 
         'Extra parameters to pass to Bowtie2 in addition to '\
         '-p $CPUS --reorder --score-min=C,-15,0 -q', 
         '--seed 123')

## linear transcriptome extra parameters
#vars.Add('CUFFLINKS_PARAMS', 
#         '''Cufflinks extra parameters. '''\
#         '''F.i. '--library-type fr-firststrand' if dUTPs stranded library were used '''\
#         '''for the sequencing''', 
#         '')
#vars.Add('CUFFQUANT_EXTRA_PARAMS',
#         'Cuffquant parameter options to specify. E.g. --frag-bias-correct $GENOME_FASTA '\
#         ' --multi-read-correct --max-bundle-frags 9999999', 
#         '')
#vars.Add('CUFFDIFF_EXTRA_PARAMS',
#         'Cuffdiff parameter options to specify. E.g. --frag-bias-correct $GENOME_FASTA '\
#         ' --multi-read-correct', 
#         '')
#vars.Add('CUFFNORM_EXTRA_PARAMS', 
#        'Extra parameters to use if using Cuffnorm',
#	'--output-format cuffdiff')
vars.Add('STRINGTIE_PARAMS', 
         '''Stringtie extra parameters. '''\
         '''F.i. '--rf' assumes a stranded library fr-firststrand, to be '''\
         '''used if dUTPs stranded library were sequenced''', 
         '')

## circRNA methods' extra parameters
vars.Add('CIRI_EXTRA_PARAMS', 
         'CIRI additional parameters', 
         '')
## DCC extra parameters
vars.Add('DCC_EXTRA_PARAMS', 
         'DCC additional parameters', 
         '-fg -M -F -Nr 1 1 -N')
## CIRCexplorer2 (annotate) parameters
vars.Add('CE2_PARAMS', 
         'Parameters to pass to CIRCexplorer2 annotate', 
         '')
## Segemehl/testrealign extra parameters
vars.Add('TESTREALIGN_PARAMS', 
         'Segemehl/testrealign filtering parameters'\
         '-q indicates the minimum median quality of backsplices ends '\
         '(like the Haarz parameter)', 
         '-q median_1')
## Find_circ parameters
vars.Add('FINDCIRC_EXTRA_PARAMS', 
         'Parameters for find_circ.py. '\
         'Additional parameters: --best-qual INT is used to filter '\
         'find_circ results according to best_qual_left and best_qual_right '\
         'fields >= INT. Default: INT = 40. --filter-tags TAG is used to filter '\
         'lines of find_circ.py output (sites.bed). Repeat it if multiple consecutive '\
         'filter tags has to be applied.', 
         '--best-qual 40 --filter-tags UNAMBIGUOUS_BP --filter-tags ANCHOR_UNIQUE')
## CircRNA_finder parameters
vars.Add('CFINDER_EXTRA_PARAMS', 
         'Parameters for CircRNA_finder', 
         '')

## alternative workflow parameters
vars.Add('PREPROCESSOR', 
         'The read preprocessing tool to use. Currently, only "trimmomatic" is supported.'\
         'Leave empty for no read preprocessing.', 
         '')
vars.Add('PREPROCESSOR_PARAMS',
         'Read preprocessor extra parameters. For Trimmomatic, the empty string '\
         'defaults to '\
         'MAXINFO:40:0.5 LEADING:20 TRAILING:20 SLIDINGWINDOW:4:30 MINLEN:50 AVGQUAL:30 ',
         '')
#vars.Add('LINEAR_EXPRESSION_METHODS', 
#         'The method to be used for the linear expression estimates'\
#         '/transcriptome reconstruction. To run more methods use a comma separated list. '\
#    	 'However, only the first method in the list will be used in downstream processing. '\
#	 'Currently supported methods: stringtie,cufflinks,htseq.', 
#         'stringtie')
vars.Add('TOGGLE_TRANSCRIPTOME_RECONSTRUCTION', 
         'Set True to enable transcriptome '\
         'reconstruction. Default only quantifies genes and transcripts from the given '\
         'annotation GTF file', 
         'False')
vars.Add('READSTAT_METHODS', 
         'Comma separated list of methods to use for read statistics. '\
         'Currently supported: fastqc', 
         'fastqc')
vars.Add('MIN_METHODS', 
         'Number of methods that commmonly detect a circRNA to '\
         'define the circRNA as reliable. If this value exceeds the number '\
         'of methods specified, it will be set to the number of methods.', 
         2)
vars.Add('MIN_READS', 
         'Number of reads to consider a circRNA as expressed', 
         2)
vars.Add('BYPASS', 
         'Skip analysis of linear/circular transcripts. This will also skip '\
         'the analysis of linear-to-circular expression correlation. The circular '\
         'analysis includes the pre-filtering of linearly mapping reads. If you '\
         'want to analyze reads already filtered for linear mappings you should '\
         'set "linear,linmap". Choose among linear and or linmap, circular. '\
         'NB: you still have to set the --rna-strandness '\
         'parameter into the HISAT_EXTRA_PARAMS if you have stranded alignments/reads.',
         '')
vars.Add('LINMAPS', 
         'You can specify here the path to pre-computed files of '\
         'linearly aligned reads. This will skip read pre-processing and linear '\
         'alignments (use jointly to BYPASS linmap to get also circular-to-linear analysis). '\
         'Mind that the alignments must be in BAM format and the .bai mapping file index '\
         'file must be in the same directory. NB: you still have to set the --rna-strandness '\
         'parameter into the HISAT_EXTRA_PARAMS if you have stranded alignments/reads. '\
         'You need to set a Python dict-like string parameter with sampleName and the '\
         'corresponding BAM file. E.g: {"SAMPLE1": "sample1/hisat2.bam", "SAMPLE2": "sample2/hisat2.bam"}', 
         None)
vars.Add('CIRC_MAPPING', 
         '''By default (SE), linearly unmapped reads are'''\
         '''aligned as single-end reads to search for circRNA backsplices. Set PE '''\
         '''to align as paired-end reads by each circRNA method aligner. You can also '''\
         '''specify each aligner's mode, or just which aligner has to use the PE mode, '''\
         ''' with the syntax for Python dictionaries {'SE':['ALN1','ALN2'],'PE':['ALN3','ALN4','ALNn']} '''\
         '''or simply {'PE':['ALN1','ALN2']} if you want just ALN1 and ALN2 tu align as PE. '''\
         '''Supported aligners are BWA,SEGEMEHL,STAR and TOPHAT. BOWTIE2 is also supported but '''\
         '''it is run only in single-end mode as it serves only Findcirc. ''',
         '''{'SE':['STAR','TOPHAT','BOWTIE2'],'PE':['BWA','SEGEMEHL']}''')

vars.Add('LIN_COUNTER', 
         'The method to count the linear fragments on the backsplice ends '\
         '(for the circular-to-linear ratio). Only [ccp] is available: fragments '\
         'with a read linearly spliced at the circRNA start or end '\
         '(ccp2tools R package). [dcc] is deprecated and replaced by [ccp]', 
         'ccp')
vars.Add('LIN_COUNT_UNSPLICED',
         'Linear fragments on the backsplice ends (for the circular-to-linear '\
         'ratio, ccp_bks_linexp.csv). True: count both the fragments linearly '\
         'spliced at a circRNA end and the unspliced fragments that cross it '\
         '(read-through/intronic reads, e.g. pre-mRNA). False: count only the '\
         'linearly spliced fragments (circRNAs whose ends are not splice sites '\
         'then get 0)',
         'True')
vars.Add('FIX_READ_HEADER', 
         'Trim FASTQ headers to the read ids. '\
         'Recommended when processing SRA datasets', 
         'True')
vars.Add('UNSTRANDED_CIRCS', 
         'Force unstranded circRNAs even if stranded library was used', 
         'False')
vars.Add('PE_AS_SE',
         'Set True to process paired-end samples as single-end reads, e.g. for '\
         'degraded/fragmented RNA where trimming often discards one mate. Each mate '\
         'is kept or discarded independently: with PREPROCESSOR=trimmomatic both the '\
         'paired and the unpaired survivors are used, otherwise the two read files as '\
         'given. The reads of both mates are merged into one single-end FASTQ (mate '\
         'number kept, so fragment-level counts still merge the two mates of a '\
         'fragment), aligned with HISAT2 as single-end reads (with --no-softclip, unless '\
         '--sp is set in HISAT2_EXTRA_PARAMS) and given to every circRNA method as '\
         'single-end reads (CIRC_MAPPING is ignored for these samples). '\
         'Stranded libraries: set the paired-end type (--rna-strandness RF or FR in '\
         'HISAT2_EXTRA_PARAMS); the antisense mate is reverse complemented, so all '\
         'reads become sense (forward-stranded single-end, --rna-strandness F) and '\
         'the strand options of HISAT2, TopHat2, DCC, find_circ, StringTie (--rf -> '\
         '--fr) and of the linear backsplice counts are set accordingly. Not '\
         'supported: stranded data with LINMAPS or with a mix of single-end and '\
         'paired-end samples. No effect on single-end samples',
         'False')
vars.Add('PE_AS_SE_STRIP_MATE_ID',
         'With PE_AS_SE: also remove a trailing .1/_1 (mate 1) or .2/_2 (mate 2) '\
         'from the read IDs, so that mates named e.g. SRR.1.1 and SRR.1.2 '\
         '(fastq-dump --readids) count as one fragment. Off by default: the '\
         'mates of such reads count as two fragments (a warning is printed). '\
         'The run stops if the first reads of the two mates do not get the '\
         'same ID, or already have the same ID (e.g. plain SRR.506 IDs, where '\
         'the number is the spot: the option is not needed there)',
         'False')

## provenance (run_info/)
vars.Add('CHECKSUM_READS',
         'Set True to record the md5 checksum of the read files (and of the '\
         'LINMAPS alignments) in run_info/<run>/checksums.tsv. Reference genome, '\
         'annotation and index files given by the user are always checksummed '\
         '(index files larger than 1 GiB by size and date only); read files only '\
         'by size and date unless this option is True',
         'False')

## performance options
vars.Add('SAM_SORT_MM', 
         'Value for samtools sort -m option', 
         '768M')

vars.Add('QRE_FIND', 
         '(Experimental) Set True to toggle analysis of QKI response elements sequences', 
         'False')
vars.Add('CCP_COUNTS', 
         'Set the strategy to estimate circRNA expression', 
         'UN')

env = Environment(ENV=os.environ, SHELL = '/bin/bash',
                  variables=vars)
Help(vars.GenerateHelpText(env))
## -h prints only the parameters: stop here, so that the help works in any
## directory (e.g. without meta.csv, as 'docker run IMAGE -h')
if GetOption('help'):
    Return()
unknown = vars.UnknownVariables()
if unknown:
    print "Run sample: unknown variables", unknown.keys()
    Exit(1)

## RUN PROVENANCE (run_info/, see src/utils/python/ccp2_run_info.py):
## the variables as SCons got them (vars.py, command line or default),
## before the derived values computed below
import sys, copy, json, atexit
sys.path.insert(0, os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'src', 'utils', 'python'))
import ccp2_run_info
run_info_variables = copy.deepcopy(dict((k, env.get(k)) for k in vars.keys()))
run_info_given = sorted((set(ccp2_run_info.read_vars_file(variables_file).keys()) | \
                         set(ARGUMENTS.keys())) & set(vars.keys()))

env.Append(BUILDERS = {'WriteLinesInTxt' : WriteLinesInTxt})

env['CIRCOMPARA_HOME'] = env['ENV']['CIRCOMPARA_HOME']
env['VARS'] = File(variables_file)
env['SCONSCRIPT_HOME'] = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'src', 'sconstructs')
env['CIRI'] = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'bin', 'CIRI.pl')
env['CCP_RMD_DIR'] = os.path.join(env['CIRCOMPARA_HOME'], 'src', 'utils', 'Rmd')

env.SetDefault(TOPHAT_PARAMS = '')

## the CIRC_MAPPING parameter is handled in the circrna_methods.py script
if isinstance(env['BOWTIE2_PARAMS'], str):
    env['BOWTIE2_PARAMS'] = env['BOWTIE2_PARAMS'].split()

if isinstance(env['TESTREALIGN_PARAMS'], str):
    env['TESTREALIGN_PARAMS'] = env['TESTREALIGN_PARAMS'].split()

if isinstance(env['CFINDER_EXTRA_PARAMS'], str):
    env['CFINDER_EXTRA_PARAMS'] = env['CFINDER_EXTRA_PARAMS'].split()

if isinstance(env['SEGEMEHL_PARAMS'], str):
    env['SEGEMEHL_PARAMS'] = env['SEGEMEHL_PARAMS'].split()

if isinstance(env['CIRI_EXTRA_PARAMS'], str):
    env['CIRI_EXTRA_PARAMS'] = env['CIRI_EXTRA_PARAMS'].split()

if isinstance(env['CE2_PARAMS'], str):
    env['CE2_PARAMS'] = env['CE2_PARAMS'].split()

if isinstance(env['TOPHAT_PARAMS'], str):
    env['TOPHAT_PARAMS'] = env['TOPHAT_PARAMS'].split()

if isinstance(env['BWA_PARAMS'], str):
    env['BWA_PARAMS'] = env['BWA_PARAMS'].split()

if isinstance(env['STAR_PARAMS'], str):
    env['STAR_PARAMS'] = env['STAR_PARAMS'].split()

if isinstance(env['DCC_EXTRA_PARAMS'], str):
    env['DCC_EXTRA_PARAMS'] = env['DCC_EXTRA_PARAMS'].split()

if isinstance(env['FINDCIRC_EXTRA_PARAMS'], str):
    env['FINDCIRC_EXTRA_PARAMS'] = env['FINDCIRC_EXTRA_PARAMS'].split()

if isinstance(env['HISAT2_EXTRA_PARAMS'], list):
    env['HISAT2_EXTRA_PARAMS'] = ' '.join(env['HISAT2_EXTRA_PARAMS'])

## Library strandness, as given to HISAT2 with --rna-strandness.
## Single source of truth for all the strand-aware steps:
## '' (unstranded), 'F', 'R' (single-end), 'FR', 'RF' (paired-end).
## Both '--rna-strandness RF' and '--rna-strandness=RF' are recognized.
strandness_match = re.search(r'--rna-strandness[\s=]+([FR]{1,2})\b',
                             env['HISAT2_EXTRA_PARAMS'])
env['LIB_STRANDNESS'] = strandness_match.group(1) if strandness_match else ''

if env['TOGGLE_TRANSCRIPTOME_RECONSTRUCTION'].lower() == 'true':
    env.Replace(TOGGLE_TRANSCRIPTOME_RECONSTRUCTION = True)
else:
    env.Replace(TOGGLE_TRANSCRIPTOME_RECONSTRUCTION = False)

if env['FIX_READ_HEADER'].lower() == 'true':
    env.Replace(FIX_READ_HEADER = True)
else:
    env.Replace(FIX_READ_HEADER = False)

env.SetDefault(UNSTRANDED_CIRCS = False)
if env['UNSTRANDED_CIRCS'].lower() == 'true':
    env.Replace(UNSTRANDED_CIRCS = True)
else:
    env.Replace(UNSTRANDED_CIRCS = False)

if str(env['PE_AS_SE']).lower() == 'true':
    env.Replace(PE_AS_SE = True)
elif str(env['PE_AS_SE']).lower() == 'false':
    env.Replace(PE_AS_SE = False)
else:
    print('Error: PE_AS_SE must be True or False, not "' + str(env['PE_AS_SE']) + '"')
    Exit(1)

if str(env['LIN_COUNT_UNSPLICED']).lower() == 'true':
    env.Replace(LIN_COUNT_UNSPLICED = True)
elif str(env['LIN_COUNT_UNSPLICED']).lower() == 'false':
    env.Replace(LIN_COUNT_UNSPLICED = False)
else:
    print('Error: LIN_COUNT_UNSPLICED must be True or False, not "' + \
          str(env['LIN_COUNT_UNSPLICED']) + '"')
    Exit(1)

if str(env['PE_AS_SE_STRIP_MATE_ID']).lower() == 'true':
    env.Replace(PE_AS_SE_STRIP_MATE_ID = True)
elif str(env['PE_AS_SE_STRIP_MATE_ID']).lower() == 'false':
    env.Replace(PE_AS_SE_STRIP_MATE_ID = False)
else:
    print('Error: PE_AS_SE_STRIP_MATE_ID must be True or False, not "' + \
          str(env['PE_AS_SE_STRIP_MATE_ID']) + '"')
    Exit(1)

## linear fragments on the backsplice ends: one method left
if env['LIN_COUNTER'].lower() == 'dcc':
    print('Warning: LIN_COUNTER=dcc is deprecated and no longer supported: '\
          'the linear counts on the backsplice ends are computed with the '\
          'ccp method (LIN_COUNTER=ccp).')
    env.Replace(LIN_COUNTER = 'ccp')
elif env['LIN_COUNTER'].lower() != 'ccp':
    print('Error: unknown LIN_COUNTER "' + env['LIN_COUNTER'] + '": use ccp')
    Exit(1)
else:
    env.Replace(LIN_COUNTER = 'ccp')

env['BYPASS'] = env['BYPASS'].split(',')

env.SetDefault(LINMAPS = None)
if env['LINMAPS']:
    try:
        env.Replace(LINMAPS = defaultdict(set, ast.literal_eval(str(env['LINMAPS']))))
    except (ValueError, SyntaxError) as e:
        print e
        print '''Malformed LINMAPS string. Please, set as a Python dictionary, '''\
                '''e.g. {'SAMPLE1': 'path/to/linmaps.bam'}'''
        Exit(1)
else:
    env.Replace(LINMAPS = defaultdict(lambda: None))

SUPPORTED_CIRCRNA_METHODS = ['ciri',
                             'circexplorer2_bwa',
                             'circexplorer2_segemehl',
                             'circexplorer2_star',
                             'circexplorer2_tophat',
                             'findcirc',
                             'testrealign',
                             'dcc',
                             'circrna_finder']

if not 'circular' in env['BYPASS']:
    ## CIRCRNA_METHODS can be given as a comma separated string or as a list
    methods = env['CIRCRNA_METHODS']
    if isinstance(methods, basestring):
        methods = methods.split(',')
    methods = sorted(set([m.strip().lower() for m in methods if m.strip()]))
    if not methods:
        ## empty value: use all supported methods
        methods = sorted(SUPPORTED_CIRCRNA_METHODS)
    unsupported = [m for m in methods if m not in SUPPORTED_CIRCRNA_METHODS]
    if unsupported:
        print 'ERROR: unsupported CIRCRNA_METHODS value(s): ' + ', '.join(unsupported) +\
              '. Supported methods are: ' + ', '.join(SUPPORTED_CIRCRNA_METHODS)
        Exit(1)
    env.Replace(CIRCRNA_METHODS = methods)
else:
    env.Replace(CIRCRNA_METHODS = [])

#env.Replace(LINEAR_EXPRESSION_METHODS = env['LINEAR_EXPRESSION_METHODS'].strip().split(','))
env['LINEAR_EXPRESSION_METHODS'] = ['stringtie'] ## set as the only one supported

#if 'circexplorer2_tophat' in CIRCRNA_METHODS:
#	env.AppendUnique(TOPHAT_PARAMS = ['--bowtie1'])

#env.SetDefault(DIFF_EXP = False)
#if env['DIFF_EXP'].strip() == '':
#    env.Replace(DIFF_EXP = False)

#env.SetDefault(CIRC_DIFF_EXP = False)
#if env['CIRC_DIFF_EXP'].lower() == 'true':
#    env.Replace(CIRC_DIFF_EXP = True)
#else:
#    env.Replace(CIRC_DIFF_EXP = False)

env.SetDefault(CCP_COUNTS = "UN")
env['CCP_COUNTS'] = str(env['CCP_COUNTS'])
if not all(e in ['UN', 'IN', 'IU', 'MD'] for e in env['CCP_COUNTS'].split('_')):
    print 'Warning: CCP_COUNTS value "' + str(env['CCP_COUNTS']) + \
          '" is not valid. Revert to default "UN"'
    env['CCP_COUNTS'] = "UN"

env.SetDefault(ORIGINAL_ANNOTATION = env['ANNOTATION'])

## convert relative paths to absolute
if not env['ANNOTATION'] == '':
    env.Replace(ANNOTATION = File(env['ANNOTATION']).abspath)

if not env['GENOME_FASTA'] == '':
    env.Replace(GENOME_FASTA = File(env['GENOME_FASTA']).abspath)

if not env['GENOME_INDEX'] == '':
    env.Replace(GENOME_INDEX = File(env['GENOME_INDEX']).abspath)

if not env['SEGEMEHL_INDEX'] == '':
    env.Replace(SEGEMEHL_INDEX = File(env['SEGEMEHL_INDEX']).abspath)

if not env['BWA_INDEX'] == '':
    env.Replace(BWA_INDEX = File(env['BWA_INDEX']).abspath)

if not env['BOWTIE2_INDEX'] == '':
    env.Replace(BOWTIE2_INDEX = File(env['BOWTIE2_INDEX']).abspath)

if not env['STAR_INDEX'] == '':
    env.Replace(STAR_INDEX = Dir(env['STAR_INDEX']).abspath)

if not env['BOWTIE_INDEX'] == '':
    env.Replace(BOWTIE_INDEX = File(env['BOWTIE_INDEX']).abspath)

if not env['GENEPRED'] == '':
    env.Replace(GENEPRED = File(env['GENEPRED']).abspath)


samples_dir = 'samples'

## GRUB METADATA
env.Replace(META = File(env['META']).abspath)
samples     = defaultdict(list)
adapters    = defaultdict(str)
#conditions  = defaultdict(set)
#translocations  = set()

with open(env['META']) as csvfile:
    reader = csv.DictReader(csvfile)
    for row in reader:
        samples[row['sample']].append(os.path.abspath(row['file']))
        try:
            adapters[row['sample']] = row['adapter'].strip()
            ##NB:last sample adapter row overwrites the previous
        except KeyError as ke:
            #adapters[row['sample']] = ''
            #print(str(ke) + ' not defined for file ' + row['file'] + ', sample ' +\
            #        row['sample'])
            pass
        #try:
        #    conditions[row['condition']].add(row['sample'])
        #except KeyError as ke:
        #    print(str(ke) + ' not defined for file ' + row['file'] + ', sample ' +\
        #            row['sample'])
        #    pass
        #try:
        #    for tr in row['translocation'].split('#'):
        #        if tr: translocations.add(tr)
        #except KeyError as ke:
        #    #print str(ke) + ' not defined for sample ' + row['sample'] + '. Skipping.'
        #    pass

#env['CONDITIONS'] = conditions

#if len(conditions.keys()) < 2:
#    print str(conditions.keys()) + " is the only "\
#          "condition set for the samples. Differential "\
#          "expression analysis will not be performed."
#    env.Replace(DIFF_EXP = False)

## BYPASS=linmap: no linear alignments are computed, but the linear analysis
## (unless bypassed) needs those of every sample
if 'linmap' in env['BYPASS'] and not 'linear' in env['BYPASS']:
    no_linmaps = sorted([s for s in samples.keys() if not env['LINMAPS'].get(s)])
    if no_linmaps:
        print('Error: BYPASS=linmap needs the pre-computed alignments (LINMAPS) '\
              'of every sample for the linear analysis. Give them in LINMAPS, or '\
              'set BYPASS=linear,linmap to skip also the linear analysis. '\
              'Missing for: ' + ', '.join(no_linmaps))
        Exit(1)

## PAIRED-END SAMPLES PROCESSED AS SINGLE-END READS (PE_AS_SE)
## INPUT_LIB_STRANDNESS is the strandness of the input reads; LIB_STRANDNESS
## is the strandness of the reads as they are aligned, used by every
## strand-aware step. With PE_AS_SE and a stranded paired-end library, the
## antisense mate is reverse complemented before the alignment, so the aligned
## reads are all sense: a forward-stranded single-end library ('F').
env['INPUT_LIB_STRANDNESS'] = env['LIB_STRANDNESS']
if env['PE_AS_SE']:
    pe_samples = sorted([s for s in samples.keys() if len(samples[s]) > 1])
    se_samples = sorted([s for s in samples.keys() if len(samples[s]) == 1])
    many_files = sorted([s for s in samples.keys() if len(samples[s]) > 2])
    if many_files:
        print('Error: PE_AS_SE needs one (single-end) or two (paired-end) read '\
              'files per sample; more files for sample(s): ' + ', '.join(many_files))
        Exit(1)
    if not pe_samples:
        print('Warning: PE_AS_SE has no effect: there are no paired-end samples')
        env.Replace(PE_AS_SE = False)
    elif env['LIB_STRANDNESS']:
        if env['LIB_STRANDNESS'] not in ('FR', 'RF'):
            print('Error: PE_AS_SE with a stranded library needs the paired-end '\
                  'library type in HISAT2_EXTRA_PARAMS (--rna-strandness RF or FR), '\
                  'not "' + env['LIB_STRANDNESS'] + '": the reads are converted to '\
                  'sense single-end reads by CirComPara2')
            Exit(1)
        if se_samples:
            print('Error: PE_AS_SE with a stranded library is not supported when '\
                  'single-end and paired-end samples are mixed (one --rna-strandness '\
                  'value cannot describe both). Single-end samples: ' + \
                  ', '.join(se_samples))
            Exit(1)
        if any([v for v in env['LINMAPS'].values()]):
            print('Error: PE_AS_SE with a stranded library cannot use pre-computed '\
                  'alignments (LINMAPS): they keep the original paired-end read '\
                  'orientation, while PE_AS_SE makes all reads sense')
            Exit(1)
        env['LIB_STRANDNESS'] = 'F'
        env['HISAT2_EXTRA_PARAMS'] = re.sub(r'--rna-strandness([\s=]+)(FR|RF)\b',
                                            r'--rna-strandness\1F',
                                            env['HISAT2_EXTRA_PARAMS'])
        print('PE_AS_SE: ' + env['INPUT_LIB_STRANDNESS'] + ' paired-end reads '\
              'are converted to sense single-end reads: HISAT2_EXTRA_PARAMS = "' + \
              env['HISAT2_EXTRA_PARAMS'] + '"')
        ## StringTie: the user's first-strand option describes the original
        ## library; the aligned reads are now second-strand (sense)
        stringtie_params = env['STRINGTIE_PARAMS']
        if isinstance(stringtie_params, basestring):
            if '--rf' in stringtie_params.split():
                env['STRINGTIE_PARAMS'] = ' '.join(['--fr' if p == '--rf' else p \
                                                    for p in stringtie_params.split()])
                print('PE_AS_SE: StringTie --rf replaced by --fr (sense reads)')
        elif '--rf' in stringtie_params:
            env['STRINGTIE_PARAMS'] = ['--fr' if p == '--rf' else p for p in stringtie_params]
            print('PE_AS_SE: StringTie --rf replaced by --fr (sense reads)')

## PREPARE GENOME AND ANNOTATION FOR TRANSLOCATED SAMPLES
#TODO in F-CirComPara

## BUILD READ ALIGNER PROGRAM GENOME INDEXES IF NOT PROVIDED BY THE USER
indexes_dir = 'dbs'
env_check_indexes = env.Clone()
indexes = SConscript(os.path.join(indexes_dir, 'check_indexes.py'),
                        src_dir = env['SCONSCRIPT_HOME'],
                        variant_dir = indexes_dir, duplicate = 0,
                        exports = '''env_check_indexes''')

env.Replace(GENOME_INDEX   = indexes['ENV']['GENOME_INDEX'])
env.Replace(SEGEMEHL_INDEX = indexes['ENV']['SEGEMEHL_INDEX'])
env.Replace(BWA_INDEX      = indexes['ENV']['BWA_INDEX'])
env.Replace(BOWTIE2_INDEX  = indexes['ENV']['BOWTIE2_INDEX'])
env.Replace(BOWTIE_INDEX   = indexes['ENV']['BOWTIE_INDEX'])
env.Replace(STAR_INDEX     = indexes['ENV']['STAR_INDEX'])
env.Replace(GENEPRED       = indexes['ENV']['GENEPRED'])

## PROCESS SAMPLES
runs = []
runs_dict = {}
for sample in sorted(samples.keys()):
    
    env_circpipe = env.Clone()
    env_circpipe['SAMPLE'] = sample
    env_circpipe['READS'] = [File(f) for f in samples[sample]]
    env_circpipe['ADAPTER_FILE'] = adapters[sample]
    if env['LINMAPS'][sample]:
        env_circpipe['LINMAPS'] = File(env['LINMAPS'][sample])
    else:
        ## no pre-computed alignments for this sample (the cloned value is
        ## the dict of all the samples)
        env_circpipe['LINMAPS'] = None
    ## per-sample flag: PE_AS_SE applies to paired-end samples only
    env_circpipe['PE_AS_SE'] = env['PE_AS_SE'] and len(env_circpipe['READS']) > 1
    if len(env_circpipe['READS']) > 1 and not env_circpipe['PE_AS_SE']:
        env_circpipe.Replace(CIRCRNA_METHODS = [re.sub(r'\bcircexplorer2_tophat\b', 
                                                        'circexplorer2_tophat_pe', m) for \
                                                        m in env_circpipe['CIRCRNA_METHODS']])
        
    sample_dir = os.path.join(samples_dir, sample)
    run_sample = SConscript(os.path.join(sample_dir, 'circpipe.py'),
                            src_dir = env['SCONSCRIPT_HOME'],
                            variant_dir = sample_dir, duplicate = 0,
                            exports = '''env_circpipe get_matching_nodes''')
    runs.append(run_sample[0])
    runs_dict[sample] = run_sample[1]
    
    ## update the linear mapping file list
    ## with the ones computed in the circpipe.py script
    env['LINMAPS'][sample] = runs_dict[sample]['LINEAR_ALIGNMENTS']

    ## dependencies from aligners' genome index
    ## TODO: set these dependencies in each Sconscript command by set
    ## proper command sources
    Depends([f for f in runs_dict[sample]['LINEAR_MAPPING_RES'].values() if f], 
            indexes['INDEXES']['HISAT2'])

    if not 'circular' in env['BYPASS']:
        if runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['SEGEMEHL_MAP']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['SEGEMEHL_MAP'].values(), 
                    indexes['INDEXES']['SEGEMEHL']) 

        if runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['STAR_MAP']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['STAR_MAP'], 
                    indexes['INDEXES']['STAR'])

        if runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['BWA_MAP']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['BWA_MAP'], 
                    indexes['INDEXES']['BWA'])

        if runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['TOPHAT_MAP']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_ALIGNERS']['TOPHAT_MAP'].values(), 
                    indexes['INDEXES']['BOWTIE'])

        ## Findcirc depends on Bowtie2 index. 
        ## N.B: the very find_circ command must be referenced in the dependency declaration,
        ## not the downstream filtering commands. Otherwise, the order 
        ## index -> findcirc -> filter 
        ## could occur also as 
        ## findcirc -> index -> filter
        ## eventually breaking the pipeline
        if runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['FC']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['FC']['UNFILT_RES'], 
                    indexes['INDEXES']['BOWTIE2'])

        ## dependencies from processed gene annotation
        if 'circexplorer2_bwa' in env['CIRCRNA_METHODS']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['CE2_BWA'].values(),
                    env['GENEPRED'])

        if 'circexplorer2_segemehl' in env['CIRCRNA_METHODS']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['CE2_SE'].values(),
                    env['GENEPRED'])

        if 'circexplorer2_star' in env['CIRCRNA_METHODS']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['CE2_ST'].values(),
                    env['GENEPRED'])

        if'circexplorer2_tophat' in env['CIRCRNA_METHODS']:
            Depends(runs_dict[sample]['CIRCULAR_EXPRESSION']['CIRC_METHODS']['CE2_TH'].values(),
                    env['GENEPRED'])

env['RUNS_DICT'] = runs_dict

## LINEAR EXPRESSION: 
## - TRANSCRIPTOME RECONSTRUCTION, 
## - NORMALIZED QUANTIFICATION
## - DIFFERENTIAL EXPRESSION
linexp_dir = 'linear_expression'
if not 'linear' in env['BYPASS']:
    env_linear_expression = env.Clone()
    env_linear_expression['SAMPLES'] = samples
    env_linear_expression['RUNS'] = runs
    env_linear_expression['RUNS_DICT'] = runs_dict
    linexp = env.SConscript(os.path.join(linexp_dir,
                                         'linear_expression.py'),
                            src_dir = env['SCONSCRIPT_HOME'],
                            variant_dir = linexp_dir, duplicate = 0,
                            exports = '''env_linear_expression '''
                                      '''SymLink '''
                                      '''get_matching_nodes''')

    env.Replace(ANNOTATION = linexp['ANNOTATION'])
else:
    ## DO NOT ANALYZE GENE EXPRESSION: USE MOCK EMPTY FILES
    print "BYPASS = " + str(env['BYPASS']) +\
          ": skipping linear transcript analysis"
    
    gene_exp = env.Command(os.path.join(linexp_dir, 'empty_geneexp.csv'), 
                        '', 'touch $TARGET')
    linexp = {'GENE_EXP_ANALYSIS': ['', gene_exp]}

## COLLECT AND REPORT READ PROCESSING STATISTICS
collect_read_stats_dir = 'read_statistics'
env_collect_read_stats = env.Clone()
env_collect_read_stats['RUNS'] = runs
collect_read_stats = env.SConscript(os.path.join(collect_read_stats_dir, 
                                                'collect_read_stats.py'),
                                    src_dir = env['SCONSCRIPT_HOME'],
                                    variant_dir = collect_read_stats_dir,
                                    duplicate = 0, 
                                    exports = '''env_collect_read_stats '''
                                              '''SymLink '''
                                              '''get_matching_nodes''')

### COLLECT AND REPORT CIRCRNA RESULTS
circexp_dir = 'circular_expression'
if not 'circular' in env['BYPASS']:
    env_circular_expression = env.Clone()
    env_circular_expression['SAMPLES'] = samples
    env_circular_expression['RUNS'] = runs
    env_circular_expression['RUNS_DICT'] = runs_dict
    env_circular_expression['LINEXP'] = linexp
    env_circular_expression['PROCESSING_READ_STATS'] = collect_read_stats['PROCESSING_READ_STATS']
    circexp = env.SConscript(os.path.join(circexp_dir,
                                          'circular_expression.py'),
                             src_dir = env['SCONSCRIPT_HOME'],
                             variant_dir = circexp_dir, duplicate = 0,
                             exports = '''env_circular_expression '''
                                       '''SymLink '''
                                       '''get_matching_nodes''')

## ADDITIONAL ANALYSIS
qre_dir = 'qre'
if env['QRE_FIND'] == 'True':
    ## ANALYZE GENE SEQUENCES FOR QKI RESPONSE ELEMENTS
    qre_GTF = env['ANNOTATION'] #cuffmerge
    qre_GENOME = env['GENOME_FASTA']
    qre = SConscript(os.path.join(qre_dir, 'QRE_finder.py'),
                     src_dir = env['SCONSCRIPT_HOME'],
                     variant_dir = qre_dir, duplicate = 0,
                     exports = '''env qre_GTF qre_GENOME''')
    
    Depends(qre, [env['ANNOTATION'], env['GENOME_FASTA']])


## CLEAN DIRS WHEN CLEANING TARGETS
Clean('.', indexes_dir)
Clean('.', samples_dir)
Clean('.', linexp_dir)
Clean('.', circexp_dir)
Clean('.', collect_read_stats_dir)
Clean('.', qre_dir)

## RUN PROVENANCE: write run_info/<run>/ (parameters, checksums) now, and the
## state of every derived file when SCons exits. The circompara wrapper makes
## the run directory (CCP2_RUN_INFO_DIR) and adds the command line, log, exit
## status and tool versions; without the wrapper a directory is made here.
def run_info_path(p):
    p = str(p)
    return p if os.path.isabs(p) else os.path.join(Dir('#').abspath, p)

if not GetOption('help') and os.environ.get('CCP2_RUN_INFO', '1') != '0':
    run_info_top = Dir('#').abspath
    run_info_dir = os.environ.get('CCP2_RUN_INFO_DIR', '')
    if run_info_dir:
        if not os.path.isdir(run_info_dir):
            os.makedirs(run_info_dir)
    else:
        run_info_dir = ccp2_run_info.make_run_dir(run_info_top)
    run_info_id = os.path.basename(os.path.normpath(run_info_dir))
    if GetOption('clean'):
        run_info_mode = 'clean'
    elif GetOption('no_exec') or GetOption('question'):
        run_info_mode = 'dry-run'
    else:
        run_info_mode = 'build'

    run_info_resolved = dict((k, env.get(k)) for k in vars.keys())
    for k in ['LIB_STRANDNESS', 'INPUT_LIB_STRANDNESS', 'LINEAR_EXPRESSION_METHODS',
              'ORIGINAL_ANNOTATION']:
        run_info_resolved[k] = env.get(k)
    run_info_resolved['SAMPLES'] = dict(samples)
    if not 'circular' in env['BYPASS']:
        ## CIRC_MAPPING as resolved for each sample by circrna_methods.py
        run_info_resolved['CIRC_MAPPING_PER_SAMPLE'] = \
            dict((s, runs_dict[s]['CIRCULAR_EXPRESSION'].get('CIRC_MAPPING')) \
                 for s in runs_dict.keys())
    run_info_resolved = ccp2_run_info.jsonable(run_info_resolved)
    run_info_params = {'format': ccp2_run_info.FORMAT,
                       'run': run_info_id,
                       'build_mode': run_info_mode,
                       'variables': ccp2_run_info.jsonable(run_info_variables),
                       'given': run_info_given,
                       'command_line_variables': ccp2_run_info.jsonable(dict(ARGUMENTS)),
                       'resolved': run_info_resolved,
                       'random_seeds': ccp2_run_info.random_seeds(run_info_resolved),
                       'scons_options': {'num_jobs': GetOption('num_jobs'),
                                         'keep_going': GetOption('keep_going')}}
    run_info_params = json.loads(json.dumps(run_info_params))
    ccp2_run_info.write_json(os.path.join(run_info_dir, 'parameters.json'), run_info_params)
    ## copies of vars.py and of the META file, as given
    import shutil
    for f in [run_info_path(variables_file), env['META']]:
        if os.path.isfile(f):
            shutil.copy2(f, os.path.join(run_info_dir, os.path.basename(f)))

    ## warn when the parameters differ from the last build in this directory:
    ## files that are not rebuilt keep the results of the earlier parameters
    run_info_last = os.path.join(run_info_top, 'run_info', 'last_build_parameters.json')
    if run_info_mode != 'clean' and os.path.isfile(run_info_last):
        try:
            run_info_old = ccp2_run_info.read_json(run_info_last)
            run_info_diffs = ccp2_run_info.diff_params(run_info_old, run_info_params)
        except (ValueError, IOError) as e:
            print('Warning: cannot read ' + run_info_last + ': ' + str(e))
            run_info_diffs = []
        if run_info_diffs:
            ccp2_run_info.write_tsv(os.path.join(run_info_dir, 'parameters_changed.tsv'),
                                    ['parameter', 'last_build', 'this_run'],
                                    [(k, json.dumps(o), json.dumps(n)) \
                                     for k, o, n in run_info_diffs])
            print('WARNING: parameters changed since the last build in this '\
                  'directory (run ' + str(run_info_old.get('run')) + '): ' + \
                  ', '.join([d[0] for d in run_info_diffs]) + '. SCons rebuilds '\
                  'the files whose commands changed; files not rebuilt keep the '\
                  'results of earlier runs (see run_info/targets_provenance.tsv '\
                  'and ' + os.path.join('run_info', run_info_id, 'parameters_changed.tsv') + ')')

    ## checksums of the inputs given by the user
    if run_info_mode != 'clean':
        reads_policy = 'md5' if str(env['CHECKSUM_READS']).lower() == 'true' else 'stat'
        cs = [('META', env['META'], 'md5'),
              ('VARS', run_info_path(variables_file), 'md5')]
        if run_info_variables.get('GENOME_FASTA'):
            cs.append(('GENOME_FASTA', run_info_path(run_info_variables['GENOME_FASTA']), 'md5'))
        if run_info_variables.get('ANNOTATION'):
            cs.append(('ANNOTATION', run_info_path(run_info_variables['ANNOTATION']), 'md5'))
        for k in ['GENEPRED', 'GENOME_INDEX', 'SEGEMEHL_INDEX', 'BWA_INDEX',
                  'BOWTIE2_INDEX', 'BOWTIE_INDEX', 'STAR_INDEX']:
            if run_info_variables.get(k):
                for f in ccp2_run_info.index_files(k, run_info_path(run_info_variables[k])):
                    cs.append((k, f, 'md5_small'))
        for s in sorted(samples.keys()):
            for f in samples[s]:
                cs.append(('READS:' + s, f, reads_policy))
        if run_info_variables.get('LINMAPS'):
            try:
                for s, f in sorted(ast.literal_eval(str(run_info_variables['LINMAPS'])).items()):
                    cs.append(('LINMAPS:' + s, run_info_path(f), reads_policy))
            except (ValueError, SyntaxError):
                pass
        ccp2_run_info.write_tsv(os.path.join(run_info_dir, 'checksums.tsv'),
                                ['role', 'path', 'size', 'mtime', 'md5'],
                                ccp2_run_info.checksum_rows(cs, os.path.join(run_info_top,
                                                            'run_info', 'checksum_cache.json')))

    def run_info_at_exit():
        try:
            states = ccp2_run_info.derived_file_states(Dir('#'))
            ccp2_run_info.write_tsv(os.path.join(run_info_dir, 'targets.tsv'),
                                    ['target', 'state'], states)
            with open(os.path.join(run_info_dir, 'targets_rebuilt.txt'), 'w') as fh:
                for t, st in states:
                    if st == 'executed':
                        fh.write(t + '\n')
            if run_info_mode == 'build':
                ccp2_run_info.update_targets_provenance(
                    os.path.join(run_info_top, 'run_info', 'targets_provenance.tsv'),
                    states, run_info_id, ccp2_run_info.iso_time())
                ccp2_run_info.write_json(run_info_last, run_info_params)
        except Exception as e:
            print('Warning: run_info: cannot record the built targets: ' + str(e))
    atexit.register(run_info_at_exit)
