'''
This SConscript performs circRNAs detection on a RNA-seq sample using different
circRNA detection methods.

Software dependencies are inherited from the CIRCOMPARA-SConscripts used:
 * testrealign.py
 * ciri.py
 * findcirc.py
 * tophat.py

Imports:
 * env
 * sample_cpus
 * sample_genome_fasta
 * sample_annotation
 * sample_raw_reads
 * sample_segemehl_index
 * ciri_bwa_index
 * ciri_bwa_extra_parameters
 * ciri_script
 * ciri_extra_parameters
 * bowtie2_index
 * star_index
 * gene_pred

'''

import os, re, ast
from collections import defaultdict

testrealign_scons   = 'testrealign.py'
segemehl_scons = 'segemehl.py'

Import('*')

try:
    env = env_sample_circrna_methods.Clone()
   #TODO
    PRE_FILTER  = False

except NameError:
    varfile = ARGUMENTS.get('VARS', 'vars.py')
    vars = Variables(varfile)
    vars.Add('CPUS', 'Set number of CPUs', '4')
    vars.Add('ANNOTATION', 'Gene annotation (Ensembl GTF)', '')
    vars.Add('GENOME_FASTA', 'The FASTA file with the reference genome', 'genome.fa')
    vars.Add('READS', 'RNA-seq reads. Comma separated list if paired-end', 'reads.fa')
    ## parameters for Segemehl/testrealign
    vars.Add('SEGEMEHL_INDEX', '''The .idx index for segemehl''', 'genome.idx')
    ## parameters for CIRI 
    vars.Add('BWA_INDEX', '''The index of the reference genome for BWA''','/path/to/bwa/index')
    vars.Add('BWA_PARAMS','Extra parameters for BWA','')
    vars.Add('CIRI', 'The full path to the CIRI_vx.x.pl perl script', '')
    ## parameters for find_circ
    vars.Add('BOWTIE2_INDEX', '''The index of the reference genome for BOWTIE2''', 
             '/path/to/bowtie2/index')
    vars.Add('BOWTIE_INDEX', '''The index of the reference genome for BOWTIE''', 
             '/path/to/bowtie/index')
   ## parameters for CIRCexplorer
    vars.Add('STAR_INDEX', 'The directory path where to find Star genome index', 
             '/path/to/Star/index/dir')
    vars.Add('GENEPRED', 'The genome annotation in GenePred format', 'genes.genePred')
    vars.Add('CIRI_EXTRA_PARAMS', 'CIRI additional parameters', '')
    vars.Add('DCC_EXTRA_PARAMS', 'DCC additional parameters', '')

    vars.Add('CIRCRNA_METHODS', 'Comma separated list of circRNA detection methods to use. '\
             'Use all methods available as default', '')
    vars.Add('CIRC_MAPPING', '''By default (SE), linearly unmapped reads are'''\
             '''aligned as single-end reads to search for circRNA backsplices. Set PE '''\
             '''to align as paired-end reads by each circRNA method aligner. You can also '''\
             '''specify each aligner's mode, or just which aligner has to use the PE mode, '''\
             ''' with the syntax for Python dictionaries {'SE':['ALN1','ALN2'],'PE':['ALN3','ALN4','ALNn']} '''\
             '''or simply {'PE':['ALN1','ALN2']} if you want just ALN1 and ALN2 tu align as PE. '''\
             '''Supported aligners are BWA,SEGEMEHL,STAR and TOPHAT. BOWTIE2 is also supported but '''\
             '''it is run only in single-end mode as it serves only Findcirc. ''',
             '''{'SE':['STAR','TOPHAT','BOWTIE2'],'PE':['BWA','SEGEMEHL']}''')

    env = Environment(variables = vars,
                      ENV = os.environ)
    Help(vars.GenerateHelpText(env))
    unknown = vars.UnknownVariables()
    if unknown:
        print "Run sample: unknown variables", unknown.keys()
        Exit(1)

    env['READS'] = env['READS'].split(',')

    env['CIRCRNA_METHODS'] = [m.lower() for m in env['CIRCRNA_METHODS'].strip().split(',')]

SRC_DIR = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'src', 'sconstructs')

default_circ_mapping_val = '''{'SE':['STAR','TOPHAT','BOWTIE2'],'PE':['BWA','SEGEMEHL']}'''
env.SetDefault(CIRC_MAPPING = defaultdict(set, ast.literal_eval(default_circ_mapping_val)))

all_aligners = set(['BOWTIE2','BWA', 'SEGEMEHL','STAR', 'TOPHAT'])

if str(env['CIRC_MAPPING'])== '':
    ## use empty string as alias for default
    env.Replace(CIRC_MAPPING = defaultdict(set, ast.literal_eval(default_circ_mapping_val)))

if not str(env['CIRC_MAPPING']).upper() in ['SE', 'PE']:
    ## mixed mode
    try:
        env.Replace(CIRC_MAPPING = defaultdict(set, ast.literal_eval(str(env['CIRC_MAPPING']))))
    except ValueError as e:
        print e
        print '''Malformed CIRC_MAPPING string. Please, set as a Python dictionary, '''\
                '''e.g. {'SE':['STAR', 'TOPHAT'],'PE':[]}'''
        exit(-1)
else:
    ## all-the-same mode
    env.Replace(CIRC_MAPPING = defaultdict(set, 
                                           {str(env['CIRC_MAPPING']).upper(): all_aligners}))


## By default align in single-end mode. Remove from SE mode the aligners specified as PE
env['CIRC_MAPPING']['PE'] = set(env['CIRC_MAPPING']['PE'])
env['CIRC_MAPPING']['SE'] = set(all_aligners)
env['CIRC_MAPPING']['SE'] -= env['CIRC_MAPPING']['PE']

## PE_AS_SE sample: one read file whose read IDs are unique only with the
## mate number taken from the description (pe_as_se_reads.py): every aligner
## must get the single-end stream built below
env.SetDefault(PE_AS_SE = False)
if env['PE_AS_SE']:
    env['CIRC_MAPPING']['PE'] = set()
    env['CIRC_MAPPING']['SE'] = set(all_aligners)

if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
   'findcirc' in env['CIRCRNA_METHODS']:
    ## if Findcirc has to be run, it requires a single-end alignment mode
    env['CIRC_MAPPING']['SE'].add('BOWTIE2')

results = []

## default values when method is not set
segemap = None
star = None
bwa = None
tophat = None
circexplorer2_bwa = None
circexplorer2_tophat = None
circexplorer2_segemehl = None
circexplorer2_star = None
ciri = None
find_circ = None
testrealign = None
dcc = None
cfinder = None

sample_name = env['SAMPLE']

env.SetDefault(FIX_READ_HEADER = True)

build_dir = 'circRNAs'

## LIBRARY STRANDNESS
## LIB_STRANDNESS is set in main.py from the HISAT2 --rna-strandness value:
## '' (unstranded), 'F', 'R' (single-end), 'FR', 'RF' (paired-end).
## Fall back to parsing HISAT2_EXTRA_PARAMS when run standalone.
if 'LIB_STRANDNESS' not in env:
    m = re.search(r'--rna-strandness[\s=]+([FR]{1,2})\b', str(env['HISAT2_EXTRA_PARAMS']))
    env['LIB_STRANDNESS'] = m.group(1) if m else ''
lib_strandness = env['LIB_STRANDNESS']

env['STRANDED'] = bool(lib_strandness) and not env['UNSTRANDED_CIRCS']

## PREPARE CIRCRNA METHODS' INPUT READS
if len(env['CIRC_MAPPING']['PE']) > 0:
    env['READS_PE'] = [File(f) for f in env['READS']]

if len(env['CIRC_MAPPING']['SE']) > 0:

    ## copy the list: READS_SE items are replaced below and env['READS']
    ## must not be modified
    env['READS_SE'] = list(env['READS'])

    ## Stranded libraries: before concatenating the reads into a single-end
    ## stream, reverse complement the mate (or the single-end reads) that
    ## comes from the strand opposite to the transcript. After this step all
    ## the single-end stream reads are sense to the transcript, i.e. they
    ## behave as an 'fr-secondstrand' single-end library.
    ##  - RF (e.g. dUTP/TruSeq stranded, paired-end): mate 1 is antisense
    ##  - FR (e.g. ligation, paired-end): mate 2 is antisense
    ##  - R  (e.g. dUTP, single-end): reads are antisense
    ##  - F  (single-end): reads are already sense
    revcomp_idx = None
    if len(env['READS_SE']) > 1:
        if lib_strandness == 'RF':
            revcomp_idx = 0
        elif lib_strandness == 'FR':
            revcomp_idx = 1
    elif lib_strandness == 'R':
        revcomp_idx = 0

    if revcomp_idx is not None:
        revcomp_cmd = 'set -o pipefail; fastq_rev_comp.py -f $SOURCE | gzip -c > $TARGET'
        revcomp = env.Command(os.path.join(build_dir,
                                           env['SAMPLE'] +
                                           '_' +
                                           str(revcomp_idx+1) +
                                           '.revcomp.fq.gz'),
                              env['READS_SE'][revcomp_idx],
                              revcomp_cmd)
        env['READS_SE'][revcomp_idx] = revcomp

## Strand-specific parameters of the circRNA methods. They depend on
## whether each aligner gets the single-end stream (made sense above) or
## the original reads.
def gets_sense_reads(aligner):
    if aligner in env['CIRC_MAPPING']['SE']:
        return True
    ## original reads: sense only for forward-stranded libraries
    return lib_strandness in ('F', 'FR')

## Mate (1 or 2; 1 also for single-end reads) that is antisense to the
## transcript in the reads each aligner gets, 0 if none: the strand of its
## alignments is opposite to the circRNA strand
env['ANTISENSE_MATE'] = {}
for aligner in all_aligners:
    antisense_mate = 0
    if env['STRANDED'] and not aligner in env['CIRC_MAPPING']['SE']:
        antisense_mate = {'R': 1, 'RF': 1, 'FR': 2}.get(lib_strandness, 0)
    env['ANTISENSE_MATE'][aligner] = antisense_mate

## circRNA_finder always takes the reads as antisense (dUTP)
env['CFINDER_SENSE_READS'] = env['STRANDED'] and gets_sense_reads('STAR')

if lib_strandness:
    ## TopHat2: respect a --library-type explicitly set by the user
    if not '--library-type' in env['TOPHAT_PARAMS']:
        th2_lib_type = 'fr-secondstrand' if gets_sense_reads('TOPHAT') else 'fr-firststrand'
        env.AppendUnique(TOPHAT_PARAMS = ['--library-type', th2_lib_type])

if env['STRANDED']:
    ## DCC defaults to first-strand stranded data; '-ss' is for
    ## second-strand (sense) reads; '-N' is for non-stranded data.
    while '-N' in env['DCC_EXTRA_PARAMS']:
        env['DCC_EXTRA_PARAMS'].remove('-N')
    if gets_sense_reads('STAR'):
        env.AppendUnique(DCC_EXTRA_PARAMS = ['-ss'])
    else:
        while '-ss' in env['DCC_EXTRA_PARAMS']:
            env['DCC_EXTRA_PARAMS'].remove('-ss')
else:
    ## unstranded library, or UNSTRANDED_CIRCS forced
    while '-ss' in env['DCC_EXTRA_PARAMS']:
        env['DCC_EXTRA_PARAMS'].remove('-ss')
    env.AppendUnique(DCC_EXTRA_PARAMS = ['-N'])

if len(env['CIRC_MAPPING']['SE']) > 0:

    ## collapse paired reads into single file
    ## indeed processing reads as they were single-end
    cat_reads_target = os.path.join(build_dir,  
                                    env['SAMPLE'] + '.unmappedSE.fq.gz')
    
    ## we can concatenate gzipped files, no need to decompress
    cat_cmd = 'cat ${SOURCES} '
    
    if env['PE_AS_SE']:
        ## "@id mate [description]" -> "@id\mate", as for the mates of
        ## paired-end samples below; the description is kept only with
        ## FIX_READ_HEADER=False. The reads are already sense (main.py,
        ## circpipe.py), so no reverse complement here.
        keep_header = '' if env['FIX_READ_HEADER'] else '-k '
        cat_cmd = 'set -o pipefail; trim_read_header.py -m ' + keep_header +\
                  """-s '\\' -f ${SOURCES[0]} | gzip -c """

    elif env['FIX_READ_HEADER'] or len(env['READS_SE']) > 1:
        ## trim FASTQ header to the first white space, so
        ## that only the read ids are kept in FASTQ headers.
        ## This prevents errors in downstream read processing.
        ## Recommended for SRA read datasets, which usually
        ## report read length and other info in FASTQ header.
        ## Plus, append suffix to read ids in order to discriminate
        ## mate reads after concatenation: this is done also with
        ## FIX_READ_HEADER=False (header otherwise kept), because the
        ## two mates of a pair have the same read id (samtools fastq -n)
        ## and duplicated ids in one FASTQ confuse the circRNA methods.
        keep_header = '' if env['FIX_READ_HEADER'] else '-k '
        cat_cmd = '''trim_read_header.py ''' + keep_header +\
                  '''-s '\\' -f ${SOURCES[0]} '''

        if len(env['READS_SE']) > 1:
            cat_cmd = cat_cmd + '''-r ${SOURCES[1]} '''

        cat_cmd = 'set -o pipefail; ' + cat_cmd + '''| gzip -c '''

    ## finally, convert the paired-end reads into single-end alike
    unmapped_reads = env.Command(cat_reads_target,
                               env['READS_SE'],
                               cat_cmd + '> $TARGET')

    ## here we update the READS_SE parameter to point to the single-end converted reads
    env.Replace(READS_SE = unmapped_reads)


if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
   any([f in env['CIRCRNA_METHODS'] for f in ['testrealign', 'circexplorer2_segemehl']]):
    ## SEGEMEHL CIRCRNA
    env_segemehl = env.Clone()

    if 'SEGEMEHL' in env['CIRC_MAPPING']['SE']:
        env_segemehl['READS'] = env['READS_SE']
    else:
        env_segemehl['READS'] = env['READS_PE']

    segemap = env.SConscript(os.path.join(build_dir, segemehl_scons),
                             variant_dir = build_dir, 
                             src_dir = SRC_DIR,
                             duplicate = 0, 
                             exports='env_segemehl')

    Depends(segemap['ALIGNMENTS'], env['READS'])

    ## segemehl Sconscript result keys:
    #'ALIGNMENTS'
    #'UNALIGNED_READS'
    #'SINGLE_SPLITS'
    #'MULTI_SPLITS'
    #'TRANS_SPLIT'
    #'MAPPED_READS' 
    results.append([File(f) for f in segemap.iteritems()])


    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
       'testrealign' in env['CIRCRNA_METHODS']  or \
           'circexplorer2_segemehl' in env['CIRCRNA_METHODS']:

        env_testrealign = env.Clone()
        env_testrealign['BED'] = [segemap['SINGLE_SPLITS'], segemap['TRANS_SPLIT']]
        env_testrealign['ALIGNMENTS'] = segemap['ALIGNMENTS']
        testrealign_dir = 'testrealign'
        testrealign = env.SConscript(os.path.join(build_dir, testrealign_dir, 
                                                  testrealign_scons),
                                     variant_dir = os.path.join(build_dir, 
                                                                testrealign_dir), 
                                     src_dir = SRC_DIR,
                                     duplicate = 0, 
                                     exports = '''env_testrealign''')
        results.append(testrealign.values())
        
    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
           'circexplorer2_segemehl' in env['CIRCRNA_METHODS']:
        circexplorer2_env = env.Clone()
        circexplorer2_env['ALIGNER'] = 'segemehl'
        circexplorer2_env['FUSION_FILE'] = testrealign['OLD_BED'] #segemap['SINGLE_SPLITS']
        circexplorer2_env['ALIGNMENTS'] = testrealign['CIRC_READS'] #segemap['ALIGNMENTS']
        circexplorer2_segemehl = env.SConscript(os.path.join(build_dir,	
                                                             'circexplorer2.py'),
                                                variant_dir = build_dir, src_dir = SRC_DIR,
                                                duplicate = 0,
                                                exports = '''circexplorer2_env''')
        results.append(circexplorer2_segemehl.values())
        Depends(circexplorer2_segemehl['CIRCRNAS'], testrealign['OLD_BED'])


if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
   'findcirc' in env['CIRCRNA_METHODS']:
    ## FIND_CIRC
    findcirc = 'findcirc.py'

    env_findcirc = env.Clone()

    ## Findcirc needs single-end alignment mode
    env_findcirc['READS'] = env['READS_SE']

    find_circ = env.SConscript(os.path.join(build_dir, findcirc),
                               variant_dir = build_dir, src_dir = SRC_DIR, 
                               duplicate = 0, 
                               exports = '''env_findcirc''')

    Depends(find_circ.values(), env['READS'])
    
    results.append(find_circ.values())

if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
   any([f in env['CIRCRNA_METHODS'] for f in ['dcc', 
                                              'circexplorer2_star',
                                              'circrna_finder']]):

    ## alignments with STAR
    ## ALIGN WITH STAR, WITH FUSION SEARCH ENABLED
    star_env = env.Clone()
    ## set Star parameters to enable fusion search
    star_env.AppendUnique(STAR_PARAMS = ['--chimSegmentMin', '10', 
                                         '--chimOutType', 'Junctions'])
    
    ## TODO: snippet code for future development
    ## The additional value 'SeparateSAMold' for --chimOutType is required by STARChip
    ## (perhaps only for fusion detection). Unfortunately, in STAR v2.7.3a,
    ## --chimMultimapNmax > 0 only supports 'Junction' as chimOutType value
    #if 'starchip' in env['CIRCRNA_METHODS']:
    #   star_env['STAR_PARAMS'].append('SeparateSAMold')

    if 'STAR' in env['CIRC_MAPPING']['SE']:
        star_env['READS'] = env['READS_SE']
    else:
        star_env['READS'] = env['READS_PE']
   
    star = env.SConscript(os.path.join(build_dir, 'star.py'),
                          variant_dir = build_dir, src_dir = SRC_DIR,
                          duplicate = 0, 
                      exports = '''star_env''')	

    Depends(star, env['READS'])
    
    results.append(star)
    
    Chimeric_out_junction = star[0][1]
    #Chimeric_out_sam = star[0][6]
    
    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
        'circexplorer2_star' in env['CIRCRNA_METHODS']:

        ## parse STAR alignments with CIRCexplorer2
        circexplorer2_env = env.Clone()
        circexplorer2_env['FUSION_FILE'] = Chimeric_out_junction
        circexplorer2_env['ALIGNER'] = 'star'
        #circexplorer2_env['ALIGNMENTS'] = Chimeric_out_sam #star[0][0]
        circexplorer2_star = env.SConscript(os.path.join(build_dir, 
                                                        'circexplorer2.py'),
                                variant_dir = build_dir, src_dir = SRC_DIR,
                                    duplicate = 0,
                                exports = '''circexplorer2_env''')
        
        results.append(circexplorer2_star.values())	
        Depends(circexplorer2_star.values(), star)

    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
        'dcc' in env['CIRCRNA_METHODS']:

        ## parse STAR alignments with DCC
        dcc_env = env.Clone()
        dcc_env['FUSION_FILE'] = Chimeric_out_junction
        dcc_env['ALIGNMENTS'] = Chimeric_out_junction #Chimeric_out_sam #star[0][0]
        #dcc_env.AppendUnique(EXTRA_PARAMS = env['DCC_EXTRA_PARAMS'])
        ## AppendUnique will fail to correctly add multi-value options
        ## such as -Nr 1 1, since it will not repeat identical values
        dcc_env.Append(EXTRA_PARAMS = env['DCC_EXTRA_PARAMS'])

        dcc = env.SConscript(os.path.join(build_dir, 
                                                        'dcc.py'),
                                variant_dir = build_dir, src_dir = SRC_DIR,
                                  duplicate = 0,
                                exports = '''dcc_env''')
        
        results.append([File(f) for f in dcc.values()])	
        Depends(dcc.values(), star)

    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
        'circrna_finder' in env['CIRCRNA_METHODS']:

        ## parse STAR alignments with circrna-finder
        cfinder_env = env.Clone()
        ## circRNA_finder v1.1 calls samtools (it needed samtools < 1.0)
        ## only to convert STAR's Chimeric.out.sam into an indexed BAM,
        ## which CirComPara2 does not use; STAR is run with
        ## --chimOutType Junctions, so there is no Chimeric.out.sam and the
        ## samtools calls are no-ops. Hence no samtools 0.1.20 on PATH.
        #cfinder_env['FUSION_FILE'] = Chimeric_out_sam
        cfinder_env['FUSION_FILE'] = Chimeric_out_junction
        cfinder_env['ALIGNMENTS'] = Chimeric_out_junction #Chimeric_out_sam
        cfinder_env.Append(EXTRA_PARAMS = env['CFINDER_EXTRA_PARAMS'])

        cfinder = env.SConscript(os.path.join(build_dir, 
                                                        'circrna_finder.py'),
                                variant_dir = build_dir, src_dir = SRC_DIR,
                                  duplicate = 0,
                                exports = '''cfinder_env''')
        
        results.append([File(f) for f in cfinder.values()])	
        Depends(cfinder.values(), star)

if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
        any([f in env['CIRCRNA_METHODS'] for f in ['circexplorer2_bwa', 'ciri']]):

    bwa_env = env.Clone()

    if 'BWA' in env['CIRC_MAPPING']['SE']:
        bwa_env['READS'] = env['READS_SE']
    else:
        bwa_env['READS'] = env['READS_PE']

    bwa = env.SConscript(os.path.join(build_dir, 'bwa.py'), 
                          variant_dir = build_dir, src_dir = SRC_DIR, 
                          duplicate = 0, 
                          exports = 'bwa_env')
    
    Depends(bwa, env['READS'])

    results.append(bwa)

    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
       'circexplorer2_bwa' in env['CIRCRNA_METHODS']:

        RNA_seq_bwa_sam = bwa[0]
        ## parse BWA alignments with CIRCexplorer2
        circexplorer2_env = env.Clone()
        circexplorer2_env['FUSION_FILE'] = RNA_seq_bwa_sam
        circexplorer2_env['ALIGNER'] = 'BWA'
        circexplorer2_env['ALIGNMENTS'] = bwa[0]
        circexplorer2_bwa = env.SConscript(os.path.join(build_dir, 
                                                        'circexplorer2.py'),
                                variant_dir = build_dir, src_dir = SRC_DIR,
                                duplicate = 0,
                                exports = '''circexplorer2_env''')
        
        results.append(circexplorer2_bwa.values())
        Depends(circexplorer2_bwa.values(), bwa)

    if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
       'ciri' in env['CIRCRNA_METHODS']:

        ## parse BWA alignments with CIRI
        env_ciri = env.Clone()
        env_ciri['BWA_ALIGN'] = bwa[0] 
        ciri = env.SConscript(os.path.join(build_dir, 'ciri.py'), 
                              variant_dir = build_dir, src_dir = SRC_DIR, 
                              duplicate = 0, 
                              exports = 'env_ciri')
        
        results.append(ciri.values())
        Depends(ciri.values(), bwa)

if env['CIRCRNA_METHODS'] == [''] or env['CIRCRNA_METHODS'] == '' or \
        'circexplorer2_tophat' in env['CIRCRNA_METHODS'] or \
    'circexplorer2_tophat_pe' in env['CIRCRNA_METHODS']:

    ## align reads usign TopHat-Fusion
    env_tophat = env.Clone()

    if 'TOPHAT' in env['CIRC_MAPPING']['SE']:
        env_tophat['READS'] = env['READS_SE']
    else:
        env_tophat['READS'] = env['READS_PE']

    env_tophat['TOPHAT_INDEX']  = env['BOWTIE_INDEX']
    env_tophat.AppendUnique(TOPHAT_PARAMS = ['--fusion-search', 
                                             '--keep-fasta-order',
                                                     '--no-coverage-search',
                                             '--bowtie1'])
    if not env['ANNOTATION'] == '' and \
            not ('--GTF' in env_tophat['TOPHAT_PARAMS'] or '-G' in env_tophat['TOPHAT_PARAMS']):
                env_tophat.AppendUnique(TOPHAT_PARAMS = ['--GTF', env['ANNOTATION']])

    tophat = env.SConscript(os.path.join(build_dir, 'tophat.py'),
                              variant_dir = build_dir, src_dir = SRC_DIR,
                              duplicate = 0, exports = '''env_tophat''')
    
    Depends(tophat['ALIGNMENTS'], env['READS'])

    results.append(tophat['ALIGNMENTS'])
    results.append(tophat['MAPPED_READS'])

    ## parse TopHat alignments with CIRCexplorer2
    circexplorer2_env = env.Clone()
    circexplorer2_env['FUSION_FILE'] = tophat['ALIGNMENTS']
    circexplorer2_env['ALIGNER'] = 'tophat'
    circexplorer2_env['ALIGNMENTS'] = tophat['ALIGNMENTS']
    if len(env_tophat['READS']) > 1:
        circexplorer2_env.Replace(ALIGNER = 'tophat_pe')
    circexplorer2_tophat = env.SConscript(os.path.join(build_dir, 
                                                'circexplorer2.py'),
                        variant_dir = build_dir, src_dir = SRC_DIR,
                            duplicate = 0,
                        exports = '''circexplorer2_env''')
    
    results.append(circexplorer2_tophat.values())
    Depends(circexplorer2_tophat.values(), tophat['ALIGNMENTS'])

Clean('.', build_dir)

circ_met_dict = {'CE2_BWA': circexplorer2_bwa,
                 'CE2_TH' : circexplorer2_tophat,
                 'CE2_SE' : circexplorer2_segemehl,
                 'CE2_ST' : circexplorer2_star,
                 'CIRI'   : ciri,
                 'FC'     : find_circ,
                 'TR'     : testrealign if 'testrealign' in env['CIRCRNA_METHODS'] else None,
                 'DCC'    : dcc,
                 'CFINDER': cfinder
                }

circ_aln_dict = {'SEGEMEHL_MAP' : segemap,
                 'STAR_MAP'     : star,
                 'BWA_MAP'      : bwa, 
                 'TOPHAT_MAP'   : tophat
                }

results_dict = {'CIRC_METHODS': circ_met_dict,
                'CIRC_ALIGNERS':circ_aln_dict,
                ## as resolved for this sample (recorded in run_info/)
                'CIRC_MAPPING': dict((k, sorted(v)) for k, v in env['CIRC_MAPPING'].items())
               }
Return('results results_dict')
