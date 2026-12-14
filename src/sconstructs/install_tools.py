import os, sys

def SymLink(target, source, env):
    ## replace a link left by a previous (possibly failed) installation run,
    ## as 'ln -sf' does: os.symlink() fails if the link already exists
    link = os.path.abspath(str(target[0]))
    if os.path.islink(link):
        os.remove(link)
    os.symlink(os.path.abspath(str(source[0])), link)

def fetch(url, sha256):
    '''Command that downloads url into the first target and checks its
    SHA-256 checksum. A download that does not match (a changed or
    corrupted archive) is deleted and the step fails. The checksums are
    those of the archives used by the tested installations (2026-12); all
    but find_circ (pinned commit) and gtfToGenePred (v385) were also
    byte-identical to archives downloaded in 2018-2021.'''
    return '( wget -O ${TARGETS[0]} ' + url + ' && ' +\
           'echo "' + sha256 + '  ${TARGETS[0]}" | sha256sum -c - ) || ' +\
           '{ rm -f ${TARGETS[0]}; false; }'

env = Environment(ENV=os.environ, SHELL = '/bin/bash')
tools_dir = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'tools')
bin_dir = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'bin')

#env.PrependENVPath('PATH', os.path.join(tools_dir, 'bin'))

PYTHON_VERSION = str(sys.version_info.major) + '.' + str(sys.version_info.minor)

python_lib_dir = os.path.join(tools_dir, 'lib', 'python'+PYTHON_VERSION,'site-packages')
SET_PIP_USER = '--user'

## initialize VIRTUAL_ENV
if not env['ENV'].has_key('VIRTUAL_ENV'):
    env['ENV']['VIRTUAL_ENV'] = ''

## pip does not work with --user if run inside a virtualenv
if env['ENV']['VIRTUAL_ENV']:
    print 'Running in virtualenv. Python packages will be installed in the virtualenv directories'
    SET_PIP_USER = ''
    python_lib_dir = os.path.join(env['ENV']['VIRTUAL_ENV'], 'lib', 
                                  'python' + PYTHON_VERSION, 'site-packages')
else:
    env.PrependENVPath('PYTHONUSERBASE', tools_dir)

env.PrependENVPath('PYTHONPATH', python_lib_dir)

## Python packages: versions of the requested packages and of their
## dependencies are fixed by a pip constraints file
PIP_CONSTRAINTS = os.path.join(env['ENV']['CIRCOMPARA_HOME'], 'src',
                               'sconstructs', 'python2_constraints.txt')
PIP_INSTALL = 'pip install -c ' + PIP_CONSTRAINTS + ' '

## PIP
## use virtualenv pip if run inside virtualenv
if env['ENV']['VIRTUAL_ENV']:
    pip_targets = os.path.join(env['ENV']['VIRTUAL_ENV'], 'bin', 'pip2')
    pip = env.Command(os.path.join(bin_dir, 'pip'), pip_targets, SymLink)
else:
    pip_file = 'get-pip.py'
    pip_url = 'https://bootstrap.pypa.io/pip/2.7/' + pip_file
    pip_targets = [os.path.join(tools_dir, pip_file),
                   os.path.join(tools_dir, 'bin', 'pip')]
    pip_cmd = ' && '.join(['wget -O ${TARGETS[0]} ' + pip_url, 
                           'python ${TARGETS[0]} ' + SET_PIP_USER + ' pip==20.1.1'])
    pip = env.Command(pip_targets, 
                      [], 
                      pip_cmd)
    pip = env.Command(os.path.join(bin_dir, 'pip'), pip[1], SymLink)

# PYSAM
## freeze pysam to v0.15.4 since
## v0.16 does not read gzip'ed files
PYSAM_dir = os.path.join(python_lib_dir, 'pysam')
PYSAM_target = [os.path.join(PYSAM_dir, 'samtools.py')]
PYSAM = env.Command(PYSAM_target, [pip], 
                        [PIP_INSTALL + '--ignore-installed ' + SET_PIP_USER + ' pysam==0.15.4'])


# BIOPYTHON
## N.B: if the virtualenv is not a subdirectory of circompara (installation),
## i.e. not under the Scons directory scope, then the installation could miss
## the targets in the virtualenv directories
BIOPYTHON_dir = os.path.join(python_lib_dir, 'Bio')
BIOPYTHON_target = [os.path.join(BIOPYTHON_dir, 'SeqIO', 'FastaIO.py')]
BIOPYTHON = env.Command(BIOPYTHON_target, [pip, PYSAM], 
                        [PIP_INSTALL + SET_PIP_USER + ' biopython==1.76']) #--ignore-installed 

## CYTHON
#cython_dir = os.path.join(python_lib_dir, 'cython')
if env['ENV']['VIRTUAL_ENV']:
    cython_target = [os.path.join(env['ENV']['VIRTUAL_ENV'], 'bin', 'cython')]
else:
    cython_target = [os.path.join(tools_dir, 'bin', 'cython')]
cython_cmd = PIP_INSTALL + SET_PIP_USER + ' Cython==0.29.19 --install-option="--no-cython-compile"' #--ignore-installed 
cython = env.Command(cython_target,
                     [pip, PYSAM],
                     cython_cmd)

## HTSeq
HTSeq_dir = os.path.join(python_lib_dir, 'HTSeq')
#HTSeq_target = [os.path.join(HTSeq_dir, 'lib','python2.7','site-packages',
#                'HTSeq', '__init__.py'),
HTSeq_target = [os.path.join(HTSeq_dir, '__init__.py')]
if env['ENV']['VIRTUAL_ENV']:
    HTSeq_target.append(os.path.join(env['ENV']['VIRTUAL_ENV'], 'bin', 'htseq-count'))
else:
    HTSeq_target.append(os.path.join(tools_dir, 'bin', 'htseq-count'))
HTSeq = env.Command(HTSeq_target, [pip, cython, PYSAM], 
                    [PIP_INSTALL + SET_PIP_USER + ' HTSeq==0.12.4']) # --ignore-installed
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), HTSeq[1], SymLink)

# CIRCEXPLORER2
if env['ENV']['VIRTUAL_ENV']:
    CIRCEXPLORER2_target = [os.path.join(env['ENV']['VIRTUAL_ENV'], 'bin', 'CIRCexplorer2')]#, 
else:
    CIRCEXPLORER2_target = [os.path.join(tools_dir, 'bin', 'CIRCexplorer2')]#, 
## pybedtools (a CIRCexplorer2 dependency) must be pinned: pip otherwise
## picks the latest release, which needs setuptools>=61 and Cython>=3 to
## build and these do not exist for Python 2.7. v0.8.2 is the version used
## by working CirComPara2 installations.
CIRCEXPLORER2 = env.Command(CIRCEXPLORER2_target, [pip, HTSeq, PYSAM, cython],
                           [PIP_INSTALL + SET_PIP_USER + ' pybedtools==0.8.2 circexplorer2==2.3.8']) #--ignore-installed not added because it will install pysam > v0.15.4 that does not support reading gzip'd files
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), CIRCEXPLORER2[0], SymLink)

# DCC
## PANDAS (DCC dependency)
pandas_dir = os.path.join(python_lib_dir, 'pandas')
pandas = env.Command([os.path.join(pandas_dir, '__init__.py')], 
                         [pip, HTSeq, PYSAM], 
                         PIP_INSTALL + SET_PIP_USER + ' pandas==0.23') #--ignore-installed 

dcc_dir = os.path.join(tools_dir, 'DCC-0.4.8')
dcc_tar = 'v0.4.8.tar.gz'
dcc_url = 'https://github.com/dieterich-lab/DCC/archive/' + dcc_tar
dcc_target = [os.path.join(tools_dir, dcc_tar)]
if env['ENV']['VIRTUAL_ENV']:
    dcc_target.append(os.path.join(env['ENV']['VIRTUAL_ENV'], 'bin', 'DCC'))
else:
    dcc_target.append(os.path.join(tools_dir, 'bin', 'DCC'))
dcc_target.append(os.path.join(python_lib_dir, 'DCC-0.4.8-py'+ PYTHON_VERSION +'.egg'))
dcc = env.Command(dcc_target, 
                  [pandas, PYSAM], 
                  [fetch(dcc_url, '2e2b01ce82d7e3436f89dbbf2fd2b442fd6cf41bd4aa91637c561ce4ff72443e'),
                   'tar -xzf ${TARGETS[0]} -C ${TARGETS[0].dir}',
                   'cd ' + dcc_dir + ' && '\
                   'cp ' + os.path.join(env['ENV']['CIRCOMPARA_HOME'], 
                                        'src', 'utils', 'python', 
                                        'DCC_patch_CombineCounts.py') +\
                   ' ' + os.path.join('DCC', 'CombineCounts.py') + ' && '\
                   'python setup.py install ' + SET_PIP_USER + '',
                   'cd ' + Dir('#').abspath]
                  )

dcc_link = env.Command(os.path.join(bin_dir, "${SOURCE.file}"), dcc[1], SymLink)

## Python packages: their targets are files written by pip. When a step is
## re-run (e.g. its command changed), SCons would first delete the targets,
## then pip says "Requirement already satisfied" and does not write them
## again, leaving e.g. a package without its entry-point script. Precious
## targets are not deleted before rebuilding.
env.Precious(PYSAM, BIOPYTHON, cython, HTSeq, CIRCEXPLORER2, pandas, dcc)

# HISAT2
## NB: HISAT2 v2.2.0 is not compatible because of issue #255
HISAT2_zip = 'hisat2-2.1.0-Linux_x86_64.zip'
HISAT2_link = 'https://cloud.biohpc.swmed.edu/index.php/s/hisat2-210-Linux_x86_64/download'
HISAT2_target = [os.path.join(tools_dir, HISAT2_zip), 
                 os.path.join(tools_dir, 'hisat2-2.1.0', 'hisat2'),
                 os.path.join(tools_dir, 'hisat2-2.1.0', 'hisat2-build')]
#HISAT2_source = HISAT2_link
HISAT2 = env.Command(HISAT2_target, [], [fetch(HISAT2_link, '7f68df59db7db93b8a4710d934d75577ac9138ecccc2a8b26d700925354c09bc'),
                                         'unzip -o -u -d ${TARGETS[0].dir} ${TARGETS[0]}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), HISAT2[1], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), HISAT2[2], SymLink)

# BOWTIE2
BOWTIE2_zip = 'bowtie2-2.4.1-linux-x86_64.zip'
BOWTIE2_link = 'http://downloads.sourceforge.net/project/bowtie-bio/bowtie2/2.4.1/' + BOWTIE2_zip
BOWTIE2_target = [os.path.join(tools_dir, BOWTIE2_zip), 
                  os.path.join(tools_dir, 'bowtie2-2.4.1-linux-x86_64', 'bowtie2'),
                  os.path.join(tools_dir, 'bowtie2-2.4.1-linux-x86_64', 'bowtie2-inspect'),
                  os.path.join(tools_dir, 'bowtie2-2.4.1-linux-x86_64', 'bowtie2-build')]
#BOWTIE2_source = 
BOWTIE2 = env.Command(BOWTIE2_target, [], [fetch(BOWTIE2_link, 'ebe756f477256e7a3573977ab498cb584be389765990f0461e64cbb665c1c1ab'),
                                           'unzip -o -u -d ${TARGETS[0].dir} ${TARGETS[0]}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE2[1], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE2[2], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE2[3], SymLink)

## BWA-MEM
## no binary package available for BWA > v0.7.15 :(
BWAMEM_tar = 'bwakit-0.7.15_x64-linux.tar.bz2'
BWAMEM_link = 'https://sourceforge.net/projects/bio-bwa/files/bwakit/' + BWAMEM_tar
BWAMEM_target = [os.path.join(tools_dir, BWAMEM_tar),
                 os.path.join(tools_dir, 'bwa.kit', 'bwa')]
#BWAMEM_source = 
BWAMEM = env.Command(BWAMEM_target, [], [fetch(BWAMEM_link, '0a7b11971bc7916b68e9df35a364afe77cb3000df02ffb3a6fbd1aff9be5878c'),
                                         'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BWAMEM[1], SymLink)

# STAR
STAR_tar = '2.6.1e.tar.gz'
STAR_link = 'https://github.com/alexdobin/STAR/archive/' + STAR_tar
STAR_target = [os.path.join(tools_dir, 'STAR_' + STAR_tar), 
               os.path.join(tools_dir, 'STAR-2.6.1e', 'bin', 'Linux_x86_64_static', 'STAR')]
#STAR_source = 
STAR = env.Command(STAR_target, [], [fetch(STAR_link, 'a76501d3184ab9748960be3fbcf3bfefd75be4877f2a97e5ee9d7aa1f1d320ae'),
                                     'tar -xzf ${TARGETS[0]} -C ${TARGETS[0].dir}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), STAR[1], SymLink)

# HTSLIB (required by Segemehl)
HTSLIB_dir = os.path.join(tools_dir, 'htslib-1.10.2')
HTSLIB_tar = 'htslib-1.10.2.tar.bz2'
HTSLIB_target = [os.path.join(tools_dir, HTSLIB_tar),
                 os.path.join(HTSLIB_dir, 'lib', 'pkgconfig', 'htslib.pc')]
HTSLIB_link = 'https://github.com/samtools/htslib/releases/download/1.10.2/' +\
              HTSLIB_tar
HTSLIB = env.Command(HTSLIB_target,
                     [],
                     [fetch(HTSLIB_link, 'e3b543de2f71723830a1e0472cf5489ec27d0fbeb46b1103e14a11b7177d1939'),
                      'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}',
                      ' && '.join(['cd ' + HTSLIB_dir, 
                                   './configure --prefix=`pwd`',
                                   'make', 'make install',
                                   'cd ' + Dir('.').abspath])
                      ])

# SEGEMEHL
SEGEMEHL_tar = 'segemehl-0.3.4.tar.gz'
SEGEMEHL_dir = os.path.join(tools_dir, 'segemehl-0.3.4')
## The original URL (www.bioinf.uni-leipzig.de/Software/segemehl/downloads/)
## now redirects to legacy.bioinf.uni-leipzig.de, whose TLS certificate does
## not match the host name, so wget fails. The Galaxy depot keeps the source
## archives of Bioconda recipes; the archive is byte-identical to the
## original one (same SHA-256).
SEGEMEHL_link = 'https://depot.galaxyproject.org/software/segemehl/segemehl_0.3.4_src_all.tar.gz'
SEGEMEHL_sha256 = 'e4336f03d0d15126dbb1c6368c7e80421b0c7354f4a6b492d54d7d14cf5a7f51'
SEGEMEHL_target = [os.path.join(tools_dir, SEGEMEHL_tar),
                   os.path.join(SEGEMEHL_dir, 'segemehl.x'),
                   os.path.join(SEGEMEHL_dir, 'haarz.x')]

env.PrependENVPath('PKG_CONFIG_PATH',
                   os.path.dirname(HTSLIB[1].abspath))
SEGEMEHL = env.Command(SEGEMEHL_target,
                       HTSLIB,
                       [fetch(SEGEMEHL_link, SEGEMEHL_sha256),
                       'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}',
                       'cd ${TARGETS[1].dir} && make all',
                       'cd ' + Dir('.').abspath])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), SEGEMEHL[1], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), SEGEMEHL[2], SymLink)

# TRIMMOMATIC
TRIMMOMATIC_zip = 'Trimmomatic-0.39.zip'
TRIMMOMATIC_link = 'http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/' + TRIMMOMATIC_zip
TRIMMOMATIC_target = [os.path.join(tools_dir, TRIMMOMATIC_zip), 
                      os.path.join(tools_dir, 'Trimmomatic-0.39', 'trimmomatic-0.39.jar')]
#TRIMMOMATIC_source = 
TRIMMOMATIC = env.Command(TRIMMOMATIC_target, [], [fetch(TRIMMOMATIC_link, '2f97e3a237378d55c221abfc38e4b11ea232c8a41d511b8b4871f00c0476abca'),
                                                   'unzip -o -u -d ${TARGETS[0].dir} ${TARGETS[0]}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), TRIMMOMATIC[1], SymLink)


# FASTQC
## FastQC >= 0.13.0 is released on GitHub (the Babraham site has the zip
## files up to 0.12.1). Its launcher is a Python 3 script (python3 must be on
## PATH) that takes --outdir, not -o.
FASTQC_version = '0.13.0'
FASTQC_zip = 'fastqc_v' + FASTQC_version + '.zip'
FASTQC_link = 'https://github.com/s-andrews/FastQC/releases/download/v' + \
              FASTQC_version + '/' + FASTQC_zip
FASTQC_target = [os.path.join(tools_dir, FASTQC_zip), 
                 os.path.join(tools_dir, 'FastQC', 'fastqc')]
#FASTQC_source = 
## the FastQC directory is emptied first, so that an update does not keep
## the files of an older version (SHA-256 as published by GitHub for the
## release asset)
FASTQC = env.Command(FASTQC_target, [], [fetch(FASTQC_link, 'c9504d47752e79ecfe61691e09bf367fc3f15167ac3fe83d9e33534fffbcc301'),
                                         'rm -rf ${TARGETS[1].dir} '\
                                         '&& unzip -o -q -d ${TARGETS[0].dir} ${TARGETS[0]} '\
                                         '&& chmod +x ${TARGETS[1]}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), FASTQC[1], SymLink)


# BEDTOOLS
BEDTOOLS_tar = 'bedtools-2.29.2.tar.gz'
BEDTOOLS_dir = os.path.join(tools_dir, 'bedtools2')
BEDTOOLS_link = 'https://github.com/arq5x/bedtools2/releases/download/v2.29.2/' + BEDTOOLS_tar
BEDTOOLS_target = [os.path.join(tools_dir, BEDTOOLS_tar), 
                   os.path.join(BEDTOOLS_dir, 'bin', 'bedtools')]
#BEDTOOLS_source = 
BEDTOOLS = env.Command(BEDTOOLS_target, [], 
                       [fetch(BEDTOOLS_link, 'e3f1bf9e58740e60c3913390fe95b0c7f8fd99ceade8a406e28620448a997054'), 
                        'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}', 
                        'cd ' + BEDTOOLS_dir + ' && make', 
                        'cd ' + Dir('.').abspath])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BEDTOOLS[1], SymLink)

# SAMTOOLS
SAMTOOLS_tar = 'samtools-1.10.tar.bz2'
SAMTOOLS_dir = os.path.join(tools_dir, 'samtools-1.10')
SAMTOOLS_link = 'https://github.com/samtools/samtools/releases/download/1.10/' + SAMTOOLS_tar
SAMTOOLS_target = [os.path.join(tools_dir, 'samtools-1.10.tar.bz2'),
                   os.path.join(SAMTOOLS_dir, 'samtools')]
#SAMTOOLS_source = 
SAMTOOLS = env.Command(SAMTOOLS_target, [], [fetch(SAMTOOLS_link, '7b9ec5f05d61ec17bd9a82927e45d8ef37f813f79eb03fe06c88377f1bd03585'),
                                             'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}',
                                             'cd ' + SAMTOOLS_dir + ' && '\
                                             'make prefix=' + SAMTOOLS_dir + ' install',
                                             'cd ' + Dir('.').abspath])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), SAMTOOLS[1], SymLink)

# CUFFLINKS
CUFFLINKS_tar = 'cufflinks-2.2.1.Linux_x86_64.tar.gz'
CUFFLINKS_link = 'http://cole-trapnell-lab.github.io/cufflinks/assets/downloads/' + CUFFLINKS_tar
CUFFLINKS_target = [os.path.join(tools_dir, CUFFLINKS_tar), 
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cufflinks'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cuffcompare'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cuffdiff'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cuffmerge'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cuffnorm'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'cuffquant'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'gffread'),
                    os.path.join(tools_dir, 'cufflinks-2.2.1.Linux_x86_64', 'gtf_to_sam')]
#CUFFLINKS_source = 
CUFFLINKS = env.Command(CUFFLINKS_target, [], [fetch(CUFFLINKS_link, '39f812452cae26462e5d2671d38104d9e8ef30aaf9ab6dea8ca57f50f46448e4'),
                                               'tar -xf ${TARGETS[0]} -C ${TARGETS[0].dir}'])
for t2link in CUFFLINKS[1:]:
    env.Command(os.path.join(bin_dir, "${SOURCE.file}"), t2link, SymLink)


# CIRI
CIRI_zip = 'CIRI_v2.0.6.zip'
CIRI_link = 'http://downloads.sourceforge.net/project/ciri/CIRI2/' + CIRI_zip
CIRI_target = [os.path.join(tools_dir, CIRI_zip), 
               os.path.join(tools_dir, 'CIRI_v2.0.6', 'CIRI2.pl')]
#CIRI_source = 
CIRI = env.Command(CIRI_target, [], [fetch(CIRI_link, 'd0baef7e6b4589110f7cbc39f2ed168a4b86bc54d3b12360587d5336ae65e69b'),
                                     'unzip -o -u -d ${TARGETS[0].dir} ${TARGETS[0]}'])
env.Command(os.path.join(bin_dir, "CIRI.pl"), CIRI[1], SymLink)


# FIND-CIRC
FINDCIRC_tar = 'find_circ.zip'
#FINDCIRC_link = 'http://www.circbase.org/download/' + FINDCIRC_tar
FINDCIRC_link = 'https://github.com/marvin-jens/find_circ/archive/8655dca54970fcf7e92e22fbf57e1188724dda7d.zip' ## master as of 2017-02-28; pinned for reproducibility
FINDCIRC_target = [os.path.join(tools_dir, FINDCIRC_tar),
                   os.path.join(tools_dir, 'find_circ-8655dca54970fcf7e92e22fbf57e1188724dda7d', 'find_circ.py'),
                   os.path.join(tools_dir, 'find_circ-8655dca54970fcf7e92e22fbf57e1188724dda7d', 'unmapped2anchors.py')]
#FINDCIRC_source = 
FINDCIRC = env.Command(FINDCIRC_target, [], [fetch(FINDCIRC_link, '6a2dfb081b42a72513b0c3b230bfd487ee3ccfcd1024c170f8d409ac54fecd33'),
                                             'unzip -o -u -d ' + tools_dir + ' ${TARGETS[0]}'])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), FINDCIRC[1], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), FINDCIRC[2], SymLink)

# gtfToGenePred
gtfToGenePred_link = 'http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64.v385/gtfToGenePred'
gtfToGenePred_target = [os.path.join(tools_dir, 'gtfToGenePred')]
gtfToGenePred = env.Command(gtfToGenePred_target, [], 
                            [fetch(gtfToGenePred_link, 'e53017672e696ee5382a950d41db73f3221f34e6cd152ac67b5d70822c0d708d'), 
                            Chmod('$TARGET', 0775)])
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), gtfToGenePred, SymLink)

# optparse, ggplot2, DATA.TABLE, plyr, scales, reshape2, ggthemes, RSvgDevice
# Bioconductor: ReportingTools, ballgown
env['ENV']['R_LIBS'] = os.path.join(tools_dir, "R_libs")
#R_libs_targets = [os.path.join(tools_dir, 'R_libs', 'DESeq2', 'R', 'DESeq2')]
R_libs_targets = [os.path.join(tools_dir, 'R_libs', 'data.table', 'R', 'data.table')]
R_libs = env.Command(R_libs_targets, [], 'install_R_libs.R')

# ccp2tools R package (linear fragment counts on the backsplice ends), with
# its CRAN/Bioconductor dependencies, from a pinned commit
# (CCP2TOOLS_COMMIT: commit, tag or branch). Source:
# - CCP2TOOLS_GIT (git URL or path of a local clone), if set: only that one;
# - otherwise the first of these that has the commit: GitHub, the local clone
#   in CCP2TOOLS_LOCAL (if set), <CIRCOMPARA_HOME>/../ccp2tools (if present).
#   This lets a commit that is not (yet) on GitHub install from a local clone.
# The source used is recorded in ccp2tools_commit.txt. A new commit, or a
# change of CCP2TOOLS_GIT, re-installs the package.
import pipes
CCP2TOOLS_GITHUB = 'https://github.com/egaffo/ccp2tools.git'
CCP2TOOLS_GIT = os.environ.get('CCP2TOOLS_GIT', '')
CCP2TOOLS_COMMIT = os.environ.get('CCP2TOOLS_COMMIT',
                                  '685b010395bed39d5bd07fa2ba8977cec9d54a8f')  # v0.3.0
if CCP2TOOLS_GIT:
    CCP2TOOLS_sources = [CCP2TOOLS_GIT]
else:
    CCP2TOOLS_sources = [CCP2TOOLS_GITHUB]
    if os.environ.get('CCP2TOOLS_LOCAL', ''):
        CCP2TOOLS_sources.append(os.environ['CCP2TOOLS_LOCAL'])
    CCP2TOOLS_sibling = os.path.normpath(os.path.join(env['ENV']['CIRCOMPARA_HOME'],
                                                      '..', 'ccp2tools'))
    if os.path.isdir(CCP2TOOLS_sibling) and \
       CCP2TOOLS_sibling not in CCP2TOOLS_sources:
        CCP2TOOLS_sources.append(CCP2TOOLS_sibling)
CCP2TOOLS_src = os.path.join(tools_dir, 'ccp2tools_src')
CCP2TOOLS_target = [os.path.join(tools_dir, 'R_libs', 'ccp2tools',
                                 'ccp2tools_commit.txt')]
## try each source until one has the commit; GIT_TERMINAL_PROMPT=0: a
## missing or private repository fails at once instead of asking for a
## password ($$ is a literal $ for SCons; $( $) keep the list of sources out
## of the build signature, so that only the commit decides a re-install)
CCP2TOOLS_q = {'src': pipes.quote(CCP2TOOLS_src),
               'commit': pipes.quote(CCP2TOOLS_COMMIT),
               'sources': '$( ' + ' '.join(pipes.quote(s) for s in CCP2TOOLS_sources)
                          + ' $)'}
CCP2TOOLS_cmd = ('ok=; for s in %(sources)s; do rm -rf %(src)s; '
                 'if GIT_TERMINAL_PROMPT=0 git clone -q "$$s" %(src)s && '
                 'git -C %(src)s checkout -q %(commit)s; then ok=$$s; break; fi; '
                 'echo "ccp2tools: commit "%(commit)s" not available from $$s" >&2; '
                 'done; '
                 'if [ -z "$$ok" ]; then echo "ccp2tools: commit "%(commit)s'
                 '" not found in: "%(sources)s". Set CCP2TOOLS_LOCAL or '
                 'CCP2TOOLS_GIT to a clone that has it." >&2; exit 1; fi; '
                 'install_ccp2tools.R %(src)s && '
                 '( git -C %(src)s rev-parse HEAD; echo "$$ok" ) > $TARGET'
                 ) % CCP2TOOLS_q
CCP2TOOLS = env.Command(CCP2TOOLS_target, [R_libs], CCP2TOOLS_cmd)
## re-install when the commit or an explicit CCP2TOOLS_GIT change (not when
## the fallback list changes: the same commit is the same package)
env.Depends(CCP2TOOLS, env.Value((CCP2TOOLS_GIT or 'auto') + '@' +
                                 CCP2TOOLS_COMMIT))

# BOWTIE v1
# v1.2.1.1, v1.2.1, and v1.2 do not work!
#BOWTIE1_zip = 'bowtie-1.2.1.1-linux-x86_64.zip'
#BOWTIE1_link = 'https://sourceforge.net/projects/bowtie-bio/files/bowtie/'\
#		'1.2.1.1/' + BOWTIE1_zip
#BOWTIE1_dir = 'bowtie-1.2.1.1'
#BOWTIE1_zip = 'bowtie-1.2.1-linux-x86_64.zip'
#BOWTIE1_link = 'https://sourceforge.net/projects/bowtie-bio/files/bowtie/'\
#               '1.2.1/' + BOWTIE1_zip
#BOWTIE1_dir = 'bowtie-1.2.1'
BOWTIE1_zip = 'bowtie-1.1.2-linux-x86_64.zip'
BOWTIE1_link = 'https://sourceforge.net/projects/bowtie-bio/files/bowtie/'\
               '1.1.2/' + BOWTIE1_zip
BOWTIE1_dir = 'bowtie-1.1.2'

BOWTIE1_target = [os.path.join(tools_dir, BOWTIE1_zip), 
                  os.path.join(tools_dir, BOWTIE1_dir, 'bowtie'),
                  os.path.join(tools_dir, BOWTIE1_dir, 'bowtie-inspect'),
                  os.path.join(tools_dir, BOWTIE1_dir, 'bowtie-build')]
BOWTIE1 = env.Command(BOWTIE1_target, 
                      [], 
                      [fetch(BOWTIE1_link, '9c52d0e62ca8926d9eedb5e11b2f415aeb76d41057314637ad967079c332b613'),
                       'unzip -o -u -d ${TARGETS[0].dir} ${TARGETS[0]}']
                     )
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE1[1], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE1[2], SymLink)
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), BOWTIE1[3], SymLink)

# TOPHAT2
tophat2_dir = 'tophat-2.1.0.Linux_x86_64' #'tophat-2.1.1.Linux_x86_64'
tophat2_tar = 'tophat-2.1.0.Linux_x86_64.tar.gz' #'tophat-2.1.1.Linux_x86_64.tar.gz' 
tophat2_url = 'http://ccb.jhu.edu/software/tophat/downloads/' + tophat2_tar

tophat2_target = [os.path.join(tools_dir, tophat2_tar), 
                  os.path.join(tools_dir, tophat2_dir, 'tophat2')]

tophat2 = env.Command(tophat2_target, 
                      [], 
                      [fetch(tophat2_url, '8579764a5d4cf2c6c94f8567cd94218882bf993a9a9eab1f9744e53c801d4a2f'), 
                       'tar -xzf ${TARGETS[0]} -C ${TARGETS[0].dir}']
                     )
env.Command(os.path.join(bin_dir, "${SOURCE.file}"), tophat2[1], SymLink)

# STRINGTIE
stringtie_dir =	'stringtie-2.1.4.Linux_x86_64'
stringtie_tar = 'stringtie-2.1.4.Linux_x86_64.tar.gz'
stringtie_url = 'http://ccb.jhu.edu/software/stringtie/dl/' + stringtie_tar
stringtie_target = [os.path.join(tools_dir, stringtie_tar),
                    os.path.join(tools_dir, stringtie_dir, 'stringtie')]
stringtie = env.Command(stringtie_target, 
                        [], 
                        [fetch(stringtie_url, '3bfa98ea4c60da791ff06db2c70ce045c2b89ae49cebbe7a621a04104adfa2df'),
                         'tar -xzf ${TARGETS[0]} -C ${TARGETS[0].dir}']
                        )

stringtie_link = env.Command(os.path.join(bin_dir, "${SOURCE.file}"), stringtie[1], SymLink)

# CIRCRNA_FINDER
cfinder_dir = os.path.join(tools_dir, 'circRNA_finder-1.1')
cfinder_tar = 'v1.1.tar.gz'
cfinder_url = 'https://github.com/orzechoj/circRNA_finder/archive/' + cfinder_tar
cfinder_target = [os.path.join(tools_dir, cfinder_tar), 
                  [os.path.join(cfinder_dir, f) for f in
                                                ['postProcessStarAlignment.pl',
                                                  'filterCirc.awk', 
                                                  'filterSpliceSiteCircles.pl', 
                                                  'nrForwardSplicedReads.pl', 
                                                  'starCirclesToBed.pl']]
                 ]
cfinder = env.Command(cfinder_target,
                      [],
                      [fetch(cfinder_url, '2d836216b1939967518cfce62f6451ab6404974210c75a2959912ad27607fca4'),
                       'tar -xzf ${TARGETS[0]} -C ${TARGETS[0].dir}'])
for t in cfinder[1:]:
    env.Command(os.path.join(bin_dir, "${SOURCE.file}"), t, SymLink)

## samtools 0.1.20 (for circRNA_finder) is no longer installed: circRNA_finder
## calls samtools only on STAR's Chimeric.out.sam, which CirComPara2 does not
## produce (STAR --chimOutType Junctions), and its BAM output is not used.

# GNU PARALLEL
parallel_dir = os.path.join(tools_dir, 'parallel')
parallel_tar = 'parallel-20200922-0.tar.bz2'
parallel_url = 'https://anaconda.org/conda-forge/parallel/20200922/download/linux-64/' + parallel_tar
parallel_target = [os.path.join(tools_dir, parallel_tar), 
                   os.path.join(parallel_dir, 'bin', 'parallel')]
parallel = env.Command(parallel_target,
                      [],
                      [fetch(parallel_url, 'af91f9ed84df65930a09cfaff68d68556905cbf9d96e695e87af3586ee564ab7'),
                       'tar -xf ${TARGETS[0]} -C ' + parallel_dir])
for t in parallel[1:]:
    env.Command(os.path.join(bin_dir, "${SOURCE.file}"), t, SymLink)


