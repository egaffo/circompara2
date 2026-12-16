---
Title:      CirComPara2  
Subtitle:   CircRNA detection from RNA-seq data using multiple methods  
Project:    CirComPara2  
Author:     Enrico Gaffo  
Affiliation:    Compgen - University of Padova  
Web:        http://compgen.bio.unipd.it  
Date:       January 20, 2021  
output: 
  html_document: 
    toc: yes
    number_sections: no
---

# Circompara2

CirComPara2 is a computational pipeline to detect, quantify, and correlate expression of linear and circular RNAs from RNA-seq data that combines multiple circRNA-detection methods.

<!--TODO: more exhaustive description -->

## Quick install

Execute the following commands to download and install (locally) in your system the scripts and tools required to run circompara2. If something goes wrong with the installation process try to manually install each software listed below.

### Required software before installation

You'll need some libraries and software installed in your system before starting the circompara2 installation. In a fresh Ubuntu 22.04 (Jammy) you need to install the following packages by running:

```{bash}
sudo apt install git python2 python2-dev wget unzip pkg-config build-essential default-jre r-base-core libcurl4-openssl-dev libxml2-dev libssl-dev zlib1g-dev libbz2-dev liblzma-dev curl pigz python3
```

`python3` runs the FastQC launcher (FastQC >= 0.13.0); `git` is needed to install the ccp2tools R package; the `-dev` libraries are
needed to compile its Bioconductor dependencies. The installation was last
verified (2026-12) on Ubuntu 22.04 with R 4.6 and Python 2.7.18. On Ubuntu
20.04 (Focal) use `python2.7 python-is-python2 python-dev-is-python2` instead
of `python2 python2-dev`.

#### Virtual environment

Because not all software integrated in circompara2 runs on Python3, circompara2 still uses python2.7. If you system default is Python3, then you might want to consider **installing** and **running** circompara2 under a virtual environment, such as one generated with `virtualenv`:

```{bash}
virtualenv -p /usr/bin/python2.7 p2.7venv
## activate the virtual environment
source p2.7venv/bin/activate
```

On recent systems the `virtualenv` command may not support Python 2 any
more: `virtualenv` 16.7 (installed with `pip` for Python 3 or Python 2, e.g.
`python3 -m pip install --user 'virtualenv<20'`) still creates Python 2.7
environments.

Now you can proceed with the installation (or lanch circompara2 if you have already installed it).

### Installation commands

Download and extract [the latest release of CirComPara](http://github.com/egaffo/circompara2/releases/latest "circompara package"), or clone the GIT repository, enter circompara2 directory and run the automatic installer script:

``` bash
git clone http://github.com/egaffo/circompara2
cd circompara2
./src/utils/bash/install_circompara
## the installer also installs the ccp2tools R package (and its Bioconductor
## dependencies) at a pinned commit, from the first source that has it:
## https://github.com/egaffo/ccp2tools, then the local clone in
## $CCP2TOOLS_LOCAL (if set), then ../ccp2tools next to circompara2 (if
## present). To use only one source, or another commit, set before running
## the installer:
## export CCP2TOOLS_GIT=/path/or/URL/of/ccp2tools CCP2TOOLS_COMMIT=<commit>
## make a link to the circompara2 main script into the main directory
ln -s src/utils/bash/circompara circompara2
```

The installer stops at the first failing step and returns a non-zero exit
status. When it succeeds it writes the `BUILD_INFO` file (version, git commit,
date), which every run copies into its `run_info` (see
[Reproducibility](#reproducibility)). The release number is in the `VERSION`
file; the changes of each release are listed in `CHANGELOG.md`.

### Test your installation

``` bash
cd test_circompara/analysis
../../circompara2
```

If you plan to use single-end reads, test with:

``` bash
cd test_circompara/analysis_se
../../circompara2
```

#### Add circompara2 to your environment

Once completed the installation, if you do not want to type the whole path to the circompara2 executable each time, you can update your `PATH` environment variable. From the terminal type the following command (replace the `/path/to/circompara2/install/dir` string with circompara2's actual path)

``` bash
export PATH=/path/to/circompara2/install/dir:$PATH
```

Another way is to link circompara2's main script in your local `bin` directory

``` bash
cd /home/user/bin
ln -s /path/to/circompara2/install/dir/circompara2
```

## Alternative installation: the circompara2 Docker image

The Docker image contains CirComPara2 and every tool it uses (aligners,
circRNA methods, Python 2.7 and R packages, ccp2tools), installed by
`install_circompara` on Ubuntu 22.04. Download it from
[Docker Hub](https://hub.docker.com/r/egaffo/circompara2/):

``` bash
docker pull egaffo/circompara2:v0.2.0
```

The registry digest of the 0.2.0 image is
`sha256:9b6757a22948644bffb766e5a264b729946ee5dfb8a1ae5ae1fea956f7cbd1e5`.
A tag can be moved to another image, the digest cannot: to be sure to use
this image, also in later analyses, give the digest instead of the tag:

``` bash
docker pull egaffo/circompara2@sha256:9b6757a22948644bffb766e5a264b729946ee5dfb8a1ae5ae1fea956f7cbd1e5
```

Then run the image as described in
[Run from the Docker image](#run-from-the-docker-image).

### Build the image

To build the image yourself, use the `Dockerfile` of this repository (Docker
23 or newer, or any Docker with BuildKit):

``` bash
git clone https://github.com/egaffo/circompara2.git
cd circompara2
docker build --build-arg INSTALL_THREADS=8 \
    --build-arg VCS_REF=$(git rev-parse --short HEAD) \
    --build-arg BUILD_DATE=$(date -u +%Y-%m-%dT%H:%M:%SZ) \
    --build-arg IMAGE_TAG=circompara2:$(cat VERSION) \
    -t circompara2:$(cat VERSION) .
```

The build takes about 10-15 minutes with 16 threads and the image is about
1.3 GB (2.1 GB for the published 0.2.0 image). Build from a clean checkout: uncommitted changes would be copied into
the image, and `VCS_REF` (recorded in the image and in every run) would not
describe them. To run it, use its name (e.g. `circompara2:0.2.0`) in place of
`egaffo/circompara2:v0.2.0` in the commands of
[Run from the Docker image](#run-from-the-docker-image).

Build arguments (all optional):

| Argument | Default | Meaning |
|---|---|---|
| `INSTALL_THREADS` | 4 | parallel installation steps and R package compilation |
| `VCS_REF`, `BUILD_DATE`, `IMAGE_TAG` | `unknown`, `unknown`, `circompara2` | provenance: git commit, build date and image name, written in the image labels and environment and in the `run_info` of every run |
| `CCP2TOOLS_COMMIT`, `CCP2TOOLS_GIT` | commit pinned in `src/sconstructs/install_tools.py`, GitHub | version and source of the ccp2tools R package |
| `CRAN_SNAPSHOT` | Posit Package Manager snapshot of 2026-12-11 | CRAN repository (dated snapshot) |
| `R_VERSION` | `4.6.2-2.2204.0` | version of the `r-base-core` package from the CRAN Ubuntu repository |
| `BASE_IMAGE` | `ubuntu:22.04@sha256:b000e69a...` | base image, pinned by digest |

To install ccp2tools from a local clone instead of GitHub (e.g. a commit not
yet pushed), give the clone as a BuildKit named context; the Dockerfile is
unchanged and the default source stays the public repository:

``` bash
docker buildx build --load --build-context ccp2tools=/path/to/ccp2tools \
    --build-arg CCP2TOOLS_COMMIT=<commit> ... -t circompara2:dev .
```

What is fixed in the recipe: the base image (digest), R (package version),
the CRAN packages (dated snapshot), the Bioconductor release (3.23, from the R
version), every downloaded tool (version and SHA-256 checksum), the Python
packages (`src/sconstructs/python2_constraints.txt`), virtualenv (checksum),
and ccp2tools (commit). Not fixed: the Ubuntu packages (a build installs the
current security updates of Ubuntu 22.04) and Bioconductor packages within
release 3.23 (bug-fix updates). So a later build can differ slightly; to
repeat an analysis exactly, use the same image (same image ID or registry
digest), not a rebuild.

Older images are also on Docker Hub,
e.g. `docker pull egaffo/circompara2:v0.1.2.1`: they contain CirComPara2
0.1.2.1, without the changes listed in `CHANGELOG.md` for 0.2.0, and they do
not have the entry point described below (the pipeline is started with
`/circompara2/circompara2`).

# How to use

## Set your analysis project

This section shows how to set your project directory and run the analysis. To run an analysis usually you want to specify your data (the sequenced reads in FASTQ format) and a reference genome in FASTA format.

### Compose META file

You have to specify read files and sample names in a metadata table file. The file format is a comma separated text file with the following header line:

    file,sample

Then, each row corresponds to a read file. If you have paired-end sequenced samples write one line per file with the same sample name.

An example of the metadata table:

| file                   | sample |
|------------------------|--------|
| /path/to/reads_S1_1.fq | S1     |
| /path/to/reads_S1_2.fq | S1     |
| /path/to/reads_S2_1.fq | S2     |
| /path/to/reads_S2_1.fq | S2     |

and metadata file content:

    file,sample
    /path/to/reads_S1_1.fq,S1
    /path/to/reads_S1_2.fq,S1
    /path/to/reads_S2_1.fq,S2
    /path/to/reads_S2_1.fq,S2

In the meta file you can also specify the adapter sequences to preprocess the reads, just add an `adapter` column with the adpter file.

| file                   | sample | adapter             |
|------------------------|--------|---------------------|
| /path/to/reads_S1_1.fq | S1     | /path/to/adapter.fa |
| /path/to/reads_S1_2.fq | S1     | /path/to/adapter.fa |

### Specify the reference genome file

A required parameter is the reference genome. You can either pass the reference genome from the command line

``` bash
./circompara2 GENOME_FASTA=/home/user/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa
```

or by setting the `GENOME_FASTA` parameter in the `vars.py` file; e.g.:

``` bash
GENOME_FASTA = '/home/user/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa'
```

### Specify options in vars.py

Although parameters can be set from command line (sorrounded by quotes), you can set them in the `vars.py` file, which must be placed into the directory where circompara2 is called.  
Below there is the full list of the parameters.

### Parameters

    META: The metadata table file where you specify the project samples, etc.
        default: meta.csv

    ANNOTATION: Gene annotation file (like Ensembl GTF/GFF)
        default: 

    GENOME_FASTA: The FASTA file with the reference genome
        default: 

    CIRCRNA_METHODS: Comma separated list of circRNA detection methods to use. Repeated values will be collapsed into unique values. Currently supported: ciri, dcc, circrna_finder, find_circ, circexplorer2_star, circexplorer2_bwa, circexplorer2_tophat, circexplorer2_segemehl, testrealign (a.k.a. Segemehl). Set an empty string to use all methods available (including deprecated methods). 
        default: ciri,find_circ,circexplorer2_star,circexplorer2_bwa,circexplorer2_segemehl,circexplorer2_tophat,dcc

    CPUS: Set number of CPUs
        default: 1

    GENEPRED: The genome annotation in GenePred format
        default: 

    GENOME_INDEX: The index of the reference genome for HISAT2
        default: 

    SEGEMEHL_INDEX: The .idx index for segemehl
        default: 

    BWA_INDEX: The index of the reference genome for BWA
        default: 

    BOWTIE2_INDEX: The index of the reference genome for BOWTIE2
        default: 

    STAR_INDEX: The directory path where to find Star genome index
        default: 

    BOWTIE_INDEX: The index of the reference genome for BOWTIE when using CIRCexplorer2_tophat
        default: 

    HISAT2_EXTRA_PARAMS: Extra parameters to add to the HISAT2 aligner fixed parameters '--dta --dta-cufflinks --rg-id <SAMPLE> --no-discordant --no-mixed --no-overlap'. For instance, '--rna-strandness FR' if stranded reads are used.
        default: --seed 123

    BWA_PARAMS: Extra parameters for BWA
        default: -T 19

    SEGEMEHL_PARAMS: SEGEMEHL extra parameters
        default: -D 0

    TOPHAT_PARAMS: Extra parameters to pass to TopHat
        default: 

    STAR_PARAMS: Extra parameters to pass to STAR
        default: --runRNGseed 123 --outSJfilterOverhangMin 15 15 15 15 --alignSJoverhangMin 15 --alignSJDBoverhangMin 15 --seedSearchStartLmax 30 --outFilterScoreMin 1 --outFilterMatchNmin 1 --outFilterMismatchNmax 2 --chimSegmentMin 15 --chimScoreMin 15 --chimScoreSeparation 10 --chimJunctionOverhangMin 15

    BOWTIE2_PARAMS: Extra parameters to pass to Bowtie2 in addition to -p $CPUS --reorder --score-min=C,-15,0 -q
        default: --seed 123

    STRINGTIE_PARAMS: Stringtie extra parameters. F.i. '--rf' assumes a stranded library fr-firststrand, to be used if dUTPs stranded library were sequenced  
        default:  

    CIRI_EXTRA_PARAMS: CIRI additional parameters
        default: 

    DCC_EXTRA_PARAMS: DCC additional parameters
        default: -fg -M -F -Nr 1 1 -N

    CE2_PARAMS: Parameters to pass to CIRCexplorer2 annotate
        default:

    TESTREALIGN_PARAMS: Segemehl/testrealign filtering parameters-q indicates the minimum median quality of backsplices ends (like the Haarz parameter)
        default: -q median_1

    FINDCIRC_EXTRA_PARAMS: Parameters for find_circ.py. Additional parameters: --best-qual INT is used to filter find_circ results according to best_qual_left and best_qual_right fields >= INT. Default: INT = 40. --filter-tags TAG is used to filter lines of find_circ.py output (sites.bed). Repeat it if multiple consecutive filter tags has to be applied.
        default: --best-qual 40 --filter-tags UNAMBIGUOUS_BP --filter-tags ANCHOR_UNIQUE

    CFINDER_EXTRA_PARAMS: Parameters for CircRNA_finder 
        default:

    PREPROCESSOR: The read preprocessing tool to use. Currently, only "trimmomatic" is supported.Leave empty for no read preprocessing.
        default: 

    PREPROCESSOR_PARAMS: Read preprocessor extra parameters. F.i. if Trimmomatic, an empty string defaults to MAXINFO:40:0.5 LEADING:20 TRAILING:20 SLIDINGWINDOW:4:30 MINLEN:50 AVGQUAL:30 
        default: 

    LINEAR_EXPRESSION_METHODS: The method to be used for the linear expression estimates/transcriptome reconstruction. To run more methods use a comma separated list. However, only the first method in the list will be used in downstream processing. Currently supported methods: stringtie,cufflinks,htseq.  
        default: stringtie  

    TOGGLE_TRANSCRIPTOME_RECONSTRUCTION: Set True to enable transcriptome reconstruction. Default only quantifies genes and transcripts from the given annotation GTF file
        default: False

    READSTAT_METHODS: Comma separated list of methods to use for read statistics. Currently supported: fastqc
        default: fastqc

    MIN_METHODS: Number of methods that commmonly detect a circRNA to define the circRNA as reliable. If this value exceeds the number of methods specified, it will be set to the number of methods.
        default: 2

    MIN_READS: Number of reads to consider a circRNA as expressed
        default: 2

    BYPASS: Skip analysis of linear/circular transcripts. This will also skip the analysis of linear-to-circular expression correlation. The circular analysis includes the pre-filtering of linearly mapping reads. If you want to analyze reads already filtered for linear mappings you should set "linear,linmap". Choose among linear and or linmap, circular. NB: you still have to set the --rna-strandness parameter into the HISAT_EXTRA_PARAMS if you have stranded alignments/reads.
        default:

    LINMAPS: You can specify here the path to pre-computed files of linearly aligned reads. This will skip read pre-processing and linear alignments (use jointly to BYPASS linmap to get also circular-to-linear analysis). Mind that the alignments must be in BAM format and the .bai mapping file index file must be in the same directory. NB: you still have to set the --rna-strandness parameter into the HISAT_EXTRA_PARAMS if you have stranded alignments/reads. You need to set a Python dict-like string parameter with sampleName and the corresponding BAM file. E.g: {"SAMPLE1": "sample1/hisat2.bam", "SAMPLE2": "sample2/hisat2.bam"}. N.B: all samples in the meta.csv must have a BAM file listed in LINMAPS.
        default: None

    CIRC_MAPPING: By default (SE), linearly unmapped reads arealigned as single-end reads to search for circRNA backsplices. Set PE to align as paired-end reads by each circRNA method aligner. You can also specify each aligner's mode, or just which aligner has to use the PE mode,  with the syntax for Python dictionaries {'SE':['ALN1','ALN2'],'PE':['ALN3','ALN4','ALNn']} or simply {'PE':['ALN1','ALN2']} if you want just ALN1 and ALN2 tu align as PE. Supported aligners are BWA,SEGEMEHL,STAR and TOPHAT. BOWTIE2 is also supported but it is run only in single-end mode as it serves only Findcirc.
        default: {'SE':['STAR','TOPHAT','BOWTIE2'],'PE':['BWA','SEGEMEHL']}

    LIN_COUNTER: The method to count the linear fragments on the backsplice ends (for the circular-to-linear ratio). Only [ccp] is available (ccp2tools R package); [dcc] is deprecated and replaced by [ccp].
        default: ccp

    LIN_COUNT_UNSPLICED: Linear fragments on the backsplice ends (for the circular-to-linear ratio, ccp_bks_linexp.csv). True: count both the fragments linearly spliced at a circRNA end and the unspliced fragments that cross it (read-through/intronic reads, e.g. pre-mRNA). False: count only the linearly spliced fragments (circRNAs whose ends are not splice sites then get 0).
        default: True

    FIX_READ_HEADER: Trim FASTQ headers to the read ids. Recommended when processing SRA datasets.
        default: True

    UNSTRANDED_CIRCS: Force unstranded circRNAs even if stranded library was used
        default: False

    PE_AS_SE: Set True to process paired-end samples as single-end reads, e.g. for degraded/fragmented RNA where trimming often discards one mate. Each mate is kept or discarded independently (with PREPROCESSOR=trimmomatic both paired and unpaired survivors are used), the reads of both mates are aligned with HISAT2 as single-end reads and given to every circRNA method as single-end reads. See "Paired-end reads processed as single-end reads" below.
        default: False

    PE_AS_SE_STRIP_MATE_ID: With PE_AS_SE: also remove a trailing .1/_1 (mate 1) or .2/_2 (mate 2) from the read IDs, so that mates named e.g. SRR.1.1 and SRR.1.2 (fastq-dump --readids) count as one fragment. Off by default: the mates of such reads count as two fragments (a warning is printed). The run stops if the first reads of the two mates do not get the same ID, or already have the same ID (e.g. plain SRR.506 IDs, where the number is the spot: the option is not needed there).
        default: False

    SAM_SORT_MM: Value for samtools sort -m option
        default: 768M

    QRE_FIND: (Experimental) Set True to toggle analysis of QKI response elements sequences
        default: False

    CCP_COUNTS: Set the strategy to estimate circRNA expression.
        default: UN

## Run the analysis

To trigger the analyses you simply have to call the `./circompara2` script in the analysis directory. Remember that if you used the `vars.py` option file, this has to be in the analysis directory.

``` bash
cd /path/to/circrna_analysis
/path/to/circompara2/circompara2
```

### Additional options from the Scons engine:

-   *Basic execution*: run the analysis as a linear pipeline, i.e. no parallel task execution, and stop on errors

``` bash
/path/to/circompara2/dir/circompara2
```

-   *Show parameters*: to show the parameters set before actually run the analysis, use `-h`:

``` bash
/path/to/circompara2/dir/circompara2 -h
```

-   *Dryrun*: to see which commands will be executed without actually execute them, use the `-n` option. NB: many commands will be listed, so you should redirect to a file or pipe to a reader like `less`

``` bash
/path/to/circompara2/dir/circompara2 -n | less -SR
```

-   *Multitasks*: the `-j` option specifies how many **tasks** can be run in parallel. N.B: "j x CPUS \<= available cores", i.e: the j option value times the CPUS parameter value should not be greater than the number of CPU cores available, unless you want to overload your machine.

``` bash
/path/to/circompara2/dir/circompara2 -j4
```

-   *Ignore errors*: keep executing the tasks even when some of them fails. Caveat: this can break downstream analyses

``` bash
/path/to/circompara2/dir/circompara2 -i
```

-   *Combine options*: options and parameters are passed to SCons as they are; quote a parameter value only if it contains spaces

``` bash
/path/to/circompara2/dir/circompara2 -j4 -i MIN_READS=3 "HISAT2_EXTRA_PARAMS=--seed 123 --rna-strandness RF"
```

Parameters given on the command line override those in `vars.py`; both are
recorded in `run_info` (see [Reproducibility](#reproducibility)).

## Output files

-   Statistics on the read filtering steps and alignments can be found into `read_statistics` directory. A report is saved in the `processing_and_mapped_read_counts.csv` file.  
-   Results regarding circRNAs (expression matrices, etc.) will be saved into the `circular_expression/circrna_analyze` directory: the reliable circRNA expression matrix is in the `reliable_circexp.csv` file; gene annotation associated to the circRNAs is stored in the files under the `circular_expression/circrna_collection/circrna_gene_annotation` directory.  
-   The linear expression at the circRNA backsplice ends is saved in the `circular_expression/circrna_analyze/ccp_bks_linexp.csv` file, to compute circular-to-linear ratios. For each circRNA (`circ_id`, BED coordinates as in `reliable_circexp.csv`, with the strand for stranded circRNAs) and sample, `lin.reads` is the number of linear *fragments* (read pairs count once) at a backsplice end (`lin_start`: circRNA start, `lin_end`: circRNA end). Two kinds of fragments are counted: (i) fragments *linearly spliced* at the end, i.e. a read has an intron that ends on the base just before the circRNA start or starts on the base just after the circRNA end; (ii) unspliced fragments with an aligned block that crosses the end, i.e. covers both the first (last) circRNA base and the base before (after) it (read-through/intronic reads, e.g. pre-mRNA). Set `LIN_COUNT_UNSPLICED=False` to count only (i): circRNAs whose ends are not splice sites then get `lin.reads = 0`. Backsplice reads (also when soft-clipped at the junction) and reads inside the circRNA are never counted. The setting used is in the `count_unspliced` column of `bks_lin_frag_counts.csv`. With stranded libraries only fragments from the circRNA strand are counted. The same counts, in the format used by the [ccp2tools](https://github.com/egaffo/ccp2tools) R package to combine projects, are in `circular_expression/circrna_linexp/bks_lin_frag_counts.csv`. Versions before 2026-12 counted every read overlapping the base next to either end, spliced or not: those values are not comparable with the current ones.  
-   Gene expression values for each gene and sample will be saved in the `linear_expression/linear_quantexp/geneexp/` directory: `gene_expression_FPKM_table.csv` file reports FPKMs and `gene_expression_analysis.html` file reports summary analysis.  
-   Linear transcript sequences are saved as a multi-FASTA file into the `linear_expression/transcript_sequences` directory.
-   How the results were produced (command line, log, parameters, tool versions, checksums) is recorded in the `run_info` directory: see [Reproducibility](#reproducibility).

### Output file formats

Several tables have a `.csv` extension but are **TAB-separated**. The names
are kept for compatibility (e.g. ccp2tools reads them by name); read them with
a TAB separator, e.g. `data.table::fread(f, sep = "\t")` in R or
`pandas.read_csv(f, sep="\t")` in Python.

| File | Separator | Content |
|---|---|---|
| `circular_expression/circrna_analyze/reliable_circexp.csv` | TAB | read counts of the reliable circRNAs (rows: circRNA IDs `chr:start-end[:strand]`, 0-based start as BED; columns: samples) |
| `circular_expression/circrna_analyze/counts/bks.counts.union.csv` | TAB | backsplice read counts of all the circRNAs detected by any method (union) |
| `circular_expression/circrna_analyze/counts/bks.counts.collected_reads.csv` | comma | per-method read counts |
| `circular_expression/circrna_analyze/ccp_bks_linexp.csv` | comma | linear fragments on the backsplice ends (see above) |
| `circular_expression/circrna_linexp/bks_lin_frag_counts.csv` | comma | the same, in the ccp2tools format |
| `circular_expression/circrna_collection/merged_samples_circrnas/*_compared.csv` | comma | circRNAs of each method in each sample |
| `circular_expression/circrna_collection/circrna_gene_annotation/*.tsv` | TAB | circRNA-to-gene annotation |
| `linear_expression/linear_quantexp_stringtie/geneexp/*_table.csv` | TAB | gene/transcript FPKM, TPM, read and raw counts (rows: genes/transcripts; columns: samples) |
| `read_statistics/read_stats_collect/processing_and_mapped_read_counts.csv` | TAB | reads per sample through preprocessing and alignments |
| `samples/<sample>/processings/stringtie/*_rawcounts.csv` | comma | per-sample StringTie raw counts |
| `*.gtf`, `*.bed`, `*.gz` | TAB | standard GTF/BED (BED coordinates 0-based, half-open) |

# Reproducibility

Every run of `circompara2` (except `-h`) records how its results were
produced in the `run_info` directory of the project (analysis) directory,
one sub-directory per invocation, named by date, time and process ID, e.g.
`run_info/20261212_073042_3830281/` (`run_info/latest` links to the last
one):

| File | Content |
|---|---|
| `invocation.tsv` | command line, working directory, user, host, start and end time, duration, exit status, whether it was interrupted, build mode (`build`, `dry-run`, `clean`), number of files rebuilt, CirComPara2 version: release (`VERSION`), `git describe --dirty` and commit of the installation, `BUILD_INFO` of the installer, Docker image tag and VCS reference when run in the Docker image |
| `circompara.log` | the full output of the run (SCons messages, every command, errors), each line timestamped |
| `vars.py`, `meta.csv` | copies of the parameter and metadata files as given |
| `parameters.json` | `variables`: every parameter as given or by default; `given`: the parameters set in `vars.py` or on the command line; `resolved`: the parameters after defaults and derived values (library strandness, circRNA methods, `CIRC_MAPPING` of each sample, index paths, samples and read files...); `random_seeds` |
| `checksums.tsv` | size, date and md5 checksum of the META file, `vars.py`, genome FASTA, GTF, and of the GenePred and index files given by the user (index files larger than 1 GiB: size and date only); read files: size and date, md5 only with `CHECKSUM_READS = 'True'` |
| `tool_versions.tsv` | version and path of every external tool (`unknown` if a tool does not report it), Python, R, SCons, the ccp2tools commit, operating system |
| `python_packages.txt`, `R_packages.tsv` | Python (`pip freeze`) and R packages with versions |
| `targets.tsv`, `targets_rebuilt.txt` | state of every output file at the end of the run: `executed` (rebuilt in this run; in a dry run: would be rebuilt), `up_to_date`, `failed`, `not_built` |
| `parameters_changed.tsv` | parameters that differ from the last build in this directory (only when some do) |

The `run_info` directory also keeps `targets_provenance.tsv`, the run that
last built each output file. SCons only rebuilds what is out of date, so the
results of a project can come from several runs: when the parameters differ
from the last build, CirComPara2 prints a warning listing them (and, at the
end, when tool versions differ); look up in `targets_provenance.tsv` which run
(and so which `parameters.json`) produced a file.

To repeat a run with the same parameters, regenerate its `vars.py` (all
parameters, defaults included) from `parameters.json`:

``` bash
python2 /path/to/circompara2/src/utils/python/ccp2_run_info.py vars run_info/<run>/parameters.json > vars.py
## compare the resolved parameters of two runs
python2 /path/to/circompara2/src/utils/python/ccp2_run_info.py diff run_info/<run1>/parameters.json run_info/<run2>/parameters.json
```

Use the same CirComPara2 version (`git checkout <commit>` of
`invocation.tsv`, or the same Docker image) and the same reference files
(`checksums.tsv`). Set `CCP2_RUN_INFO=0` in the environment to disable the
recording.

Random seeds: HISAT2 (`--seed 123`), STAR (`--runRNGseed 123`) and Bowtie2
(`--seed 123`) get fixed seeds by default (in `HISAT2_EXTRA_PARAMS`,
`STAR_PARAMS`, `BOWTIE2_PARAMS`: keep them if you change these parameters);
the index builders use seed 1. The other tools have no random component
controlled by CirComPara2. HISAT2 runs with `--reorder` and BWA-MEM with a
fixed batch size (`-K`), so their output does not depend on the thread
order or on `CPUS`. CIRI2 runs with `-T $CPUS`, so its results depend on
`CPUS`: CIRI2 splits its input SAM by size among the threads, and reads at
the borders of the pieces can be counted twice or lost. CirComPara2 counts
the unique backsplice read IDs, so reads listed twice do not change its
counts, but a lost read can: on the test data a circRNA count changed by
one read. Use the same `CPUS` value for runs you want to compare exactly.
Segemehl and CIRI2 write some outputs in a thread-dependent row order.
Repeated runs of the test data, and native vs Docker runs, gave identical
files after sorting, except the order of read IDs within CIRI2 rows.

## Run from the Docker image

Run the image from your project directory (the directory with `vars.py` and
`meta.csv`), mounted on `/data` in the container:

``` bash
cd /path/to/project
docker run --rm -u $(id -u):$(id -g) -v $PWD:/data egaffo/circompara2:v0.2.0 -j4
```

- The arguments after the image name are those of `circompara2`: options
  (`-j4`, `-n`, `-i`, ...) and parameters (`MIN_READS=3`); with no arguments
  the pipeline runs with the parameters of `vars.py`.
  `docker run --rm egaffo/circompara2:v0.2.0 -h` prints the parameters.
- If the first argument is a command of the image, that command is run
  instead, e.g. `bash` (add `-it` for an interactive shell), `make_indexes`,
  `ccp2_versions` (versions of all tools), `Rscript`.
- `-u $(id -u):$(id -g)` makes the results yours. Without `-u` the container
  starts as root, and the entry point switches to the owner of the project
  directory (set `-e CCP2_RUN_AS_ROOT=1` to stay root). A writable home
  directory is created under `/tmp` when the user has none in the image.
- Without a `vars.py` in `/data` (e.g. the directory was not mounted) the
  container stops with a message explaining how to mount it.
- `Ctrl-C` or `docker stop` stop the whole pipeline; the run is recorded as
  interrupted in `run_info` and can be resumed by running the same command
  again.
- Each run records the image tag, git commit (`VCS_REF`) and build date in
  `run_info/<run>/invocation.tsv` (see [Reproducibility](#reproducibility)).
  Note the image ID too (`docker image inspect --format '{{.Id}}' egaffo/circompara2:v0.2.0`),
  or the registry digest of a pulled image (`{{index .RepoDigests 0}}`): a
  tag can be moved to another image.

The paths in `meta.csv` and `vars.py` must be paths *inside the container*.
Relative paths work when all the files are under the mounted directory;
otherwise mount each directory with its own `-v`. For instance, with

``` bash
docker run --rm -u $(id -u):$(id -g) -v $PWD:/data -v /path/to/reads:/reads \
    -v /path/to/annotation:/annotation egaffo/circompara2:v0.2.0 -j4
```

the `meta.csv` and `vars.py` files will be as follows:

meta.csv

    file,sample,adapter  
    /reads/readsA_1.fastq.gz,sample_A,/circompara2/tools/Trimmomatic-0.39/adapters/TruSeq3-PE-2.fa  
    /reads/readsA_2.fastq.gz,sample_A,/circompara2/tools/Trimmomatic-0.39/adapters/TruSeq3-PE-2.fa  
    /reads/readsB_1.fastq.gz,sample_B,/circompara2/tools/Trimmomatic-0.39/adapters/TruSeq3-PE-2.fa  
    /reads/readsB_2.fastq.gz,sample_B,/circompara2/tools/Trimmomatic-0.39/adapters/TruSeq3-PE-2.fa  

CirComPara2 is installed in the `/circompara2` directory of the container:
use that path for the files of the installed tools (e.g. the Trimmomatic
adapter files).

vars.py

``` python
META            = "meta.csv"
GENOME_FASTA    = '/annotation/CFLAR_HIPK3.fa'
ANNOTATION      = '/annotation/CFLAR_HIPK3.gtf' 
```

To try the image on the test data (paired-end samples in `analysis`,
single-end in `analysis_se`):

``` bash
mkdir ccp2_test
docker run --rm -u $(id -u):$(id -g) -v $PWD/ccp2_test:/data egaffo/circompara2:v0.2.0 \
    bash -c 'cp -r /circompara2/test_circompara/. /data/ && cd analysis && circompara2 -j2'
```

### Singularity/Apptainer

On HPC systems without Docker, convert the image and run it with the
project directory as working directory (Singularity/Apptainer runs as your
user and mounts your home directory):

``` bash
singularity build circompara2_0.2.0.sif docker://egaffo/circompara2:v0.2.0
cd /path/to/project
singularity run --bind $PWD:/data --pwd /data circompara2_0.2.0.sif -j4
```

# Advanced features

## Make genome indexes for multiple instances of circompara2: the `make_indexes` utility

Building the genome indexes for each mapper can take lot of computing time. However, the same indexes can be used in different circompara2 runs, saving time and disk space. In circompara2's package the `src/utils/bash/make_indexes` script can be used to automatically build the genome index (and gene annotation formats) for each of the supported read aligner, and save them into a directory. In addition, it gives the parameter values to be set to use the index files to be shared.  
Example commands using the test data follows:

``` bash
cd test_circompara
mkdir genome_indexes
cd genome_indexes
../../src/utils/bash/make_indexes -j2 GENOME=../annotation/CFLAR_HIPK3.fa ANNOTATION=../annotation/CFLAR_HIPK3.gtf
```

The above commands will eventually generate a `annotation_vars.py` file that can be appended to the `vars.py` file of your project so that circompara2 will skip the building of genome indexes. Note that `make_indexes` can use the same options provided by Scons showed above: `-j 2` option will allow the script to build two indexes in parallel.

``` bash
cd test_circompara
## clear circompara2 files in the test directory
cd analysis
../../circompara2 -c
cd ..
## overwrite the vars.py file omitting the genome and annotation parameters
grep -v "GENOME\|ANNOTATION" vars.py > analysis/vars.py
## append the parameters for the genome, the annotation and the genome indexes
## generated by the make_indexes utility
cat genome_indexes/annotation_vars.py >> analysis/vars.py
## run the test analysis
cd analysis
../../circompara2
```

## Stranded libraries

Some tools in circompara2 require special parameters to handle properly stranded reads. circompara2 allows to specify such parameters Example: include the following parameters if you used the Illumina TruSeq Stranded Total RNA Library Prep Kit with Ribo-Zero Human/Mouse/Rat

``` python
HISAT2_EXTRA_PARAMS = "--rna-strandness RF"
```

## Paired-end reads processed as single-end reads (`PE_AS_SE`)

With degraded or fragmented RNA, after quality trimming the second mate of
many pairs is too short or missing. In the default paired-end processing
such a pair is lost as a whole: Trimmomatic's unpaired survivors are not
used, and HISAT2 runs with `--no-mixed --no-discordant`. Set

``` python
PE_AS_SE = 'True'
```

to process the paired-end samples as single-end reads:

1. **Preprocessing.** With `PREPROCESSOR = 'trimmomatic'` Trimmomatic still
   runs in paired-end mode (keeping its palindrome adapter clipping), and
   both the paired (`*.P.qtrim.gz`) and the unpaired (`*.U.qtrim.gz`)
   survivors of each mate are used. Without preprocessing the two read
   files are used as given.
2. **One single-end read file per sample**
   (`samples/<sample>/processings/pe_as_se/<sample>.pe_as_se.fq.gz`): the
   reads of mate 1 and mate 2, with headers `@<read id> <mate> ...`. The
   aligners cut read names at the first space, so the two mates of a
   fragment keep the same name in the linear alignments and the linear
   counts on the backsplice ends still count fragments. In the circRNA
   detection input the mate number becomes a read ID suffix (`<id>\1`,
   `<id>\2`), and the circRNA read counts merge the two mates of a fragment
   when both are found, as for paired-end samples. Only a trailing `/1` or
   `/2` is removed from the read IDs: mates named differently, such as
   `SRR.1.1` and `SRR.1.2` (fastq-dump `--readids`), count as two
   fragments, and a warning is written in the log. Download the reads
   without `--readids`, or set `PE_AS_SE_STRIP_MATE_ID = 'True'` to remove
   a trailing `.1`/`_1` (mate 1) or `.2`/`_2` (mate 2) as well. The first
   read of each mate file is checked, and the run stops if the two IDs
   still differ, or if they were already equal: plain `SRR.<spot>` IDs
   need no stripping, and stripping would merge spot 1 of mate 1 with spot
   2 of mate 2.
3. **Alignment.** HISAT2 aligns this file as single-end reads; its
   unaligned reads go to *every* circRNA method as single-end reads
   (`CIRC_MAPPING` is ignored for these samples). StringTie quantifies the
   single-end alignments. FastQC runs on the merged file, and its average
   read length is used for the StringTie raw counts.
4. **Stranded libraries.** Give the paired-end library type as usual
   (`HISAT2_EXTRA_PARAMS = "--rna-strandness RF"` or `FR`). The antisense
   mate (mate 1 for `RF`, mate 2 for `FR`) is reverse complemented when the
   merged file is made, so all the reads are sense to the transcript, and
   the run continues as a forward-stranded single-end library: HISAT2
   `--rna-strandness F`, TopHat2 `--library-type fr-secondstrand`, DCC `-ss`,
   find_circ `--stranded --strandpref`, linear backsplice counts on the
   forward strand. If `STRINGTIE_PARAMS` contains `--rf` it is replaced by
   `--fr`.
5. **Read statistics** (`processing_and_mapped_read_counts.csv`) count
   reads: raw reads are both mates of every pair, clean reads every
   surviving mate (paired or not).

Single-end samples in the same project are processed as usual. Not
supported (the run stops with an error): stranded libraries given as
`--rna-strandness F` or `R` with paired-end samples, stranded libraries
with a mix of single-end and paired-end samples, and stranded libraries
with pre-computed alignments (`LINMAPS`), whose reads keep the original
paired-end orientation. With `BYPASS = 'linear,linmap'` the circRNA
methods get all the merged (trimmed) reads.

Differences to expect from paired-end mode:

- In paired-end mode a pair whose mates face outwards (a typical
  circular-template pair) is discordant and goes to circRNA detection as a
  whole. Single-end reads lose this signal; to compensate, HISAT2 runs
  with `--no-softclip` for these samples, so a read crossing a backsplice
  by a few bases is not aligned linearly with a soft clip. Set `--sp` (soft
  clipping penalty) in `HISAT2_EXTRA_PARAMS` to keep HISAT2's soft clipping.
- More reads align linearly (a pair with one unalignable mate is no longer
  unaligned as a whole), and the linear backsplice counts can be a bit
  higher.
- StringTie coverage and the gene/transcript raw counts are higher when
  the two mates of a pair overlap (short inserts): StringTie counts the
  overlap once for a pair, twice for two single-end reads. TPM/FPKM-based
  comparisons between samples of the same run are not affected; do not
  compare raw counts between a paired-end and a `PE_AS_SE` run.

On the bundled test data (intact reads) `PE_AS_SE` finds 204 of the 205
circRNAs of paired-end mode, the same reliable circRNAs plus one, and
circRNA read counts correlate with r = 0.999.

# Appendix

## Software dependencies

| Software      | Website                                                     |      Version |
|---------------|-------------------------------------------------------------|-------------:|
| Scons         | <http://www.scons.org>                                      |        3.1.2 |
| Trimmomatic   | <http://www.usadellab.org/cms/?page=trimmomatic>            |         0.39 |
| FASTQC        | <http://www.bioinformatics.babraham.ac.uk/projects/fastqc/> |       0.13.0 |
| HISAT2        | <http://ccb.jhu.edu/software/hisat2/index.shtml>            |        2.1.0 |
| STAR          | <http://github.com/alexdobin/STAR>                          |       2.6.1e |
| BWA           | <http://bio-bwa.sourceforge.net/>                           | 0.7.15-r1140 |
| Bowtie2       | <http://bowtie-bio.sourceforge.net/bowtie2/index.shtml>     |        2.4.1 |
| Bowtie        | <http://bowtie-bio.sourceforge.net/index.shtml>             |        1.1.2 |
| TopHat        | <http://ccb.jhu.edu/software/tophat/index.shtml>            |        2.1.0 |
| Segemehl      | <http://www.bioinf.uni-leipzig.de/Software/segemehl/>       |        0.3.4 |
| CIRI          | <http://ciri.sourceforge.io/>                               |        2.0.6 |
| CIRCexplorer2 | <http://github.com/YangLab/CIRCexplorer>                    |        2.3.8 |
| find_circ     | <http://github.com/marvin-jens/find_circ>                   |          1.2 |
| BEDtools      | <http://bedtools.readthedocs.io>                            |       2.29.2 |
| Samtools      | <http://www.htslib.org/>                                    |         1.10 |
| DCC           | <https://github.com/dieterich-lab/DCC>                      |        0.4.8 |
| circRNA_finder | <https://github.com/orzechoj/circRNA_finder>               |          1.1 |
| StringTie     | <https://ccb.jhu.edu/software/stringtie/>                   |        2.1.4 |
| Cufflinks (gffread) | <http://cole-trapnell-lab.github.io/cufflinks/>       |        2.2.1 |
| gtfToGenePred | <http://hgdownload.cse.ucsc.edu/admin/exe/>                 |   v385 build |
| GNU parallel  | <https://www.gnu.org/software/parallel/>                    |     20200922 |
| HTSeq, pysam, pybedtools (Python) | <https://pypi.org>                      | 0.12.4, 0.15.4, 0.8.2 |
| ccp2tools (R) | <https://github.com/egaffo/ccp2tools>                       | pinned commit |
| Python        | <https://www.python.org>                                    |          2.7 |
| R             | <https://www.r-project.org>                                 |   4.x (4.6.2 tested) |

The versions installed in your system are recorded at each run in
`run_info/<run>/tool_versions.tsv`; `src/utils/bash/ccp2_versions` prints
them (run it in the environment of the `circompara2` wrapper).

## Errors with R packages

If you get error messages from R packages of your already installed circompara2, maybe some update occurred in your R system. Try to re-install all circompara2 R package dependencies by using the `reinstall_R_pkgs` command from the `src/utils/bash` directory.

<!-- ## Details on circompara2 architecture and implementation

circompara2 is part of the [circompara][circompara_link] project, which is a collection of scripts consisting of modules that can be assembled to compose computational pipelines for RNA-seq data analysis.   
Each circompara module consists of a script written within the [Scons][scons_link] building tool (say a 'Sconscript') that can implement its function also by wrapping other software. Each module can be used either standalone or included in a pipeline of commands, as it was done for circompara2.

The core engine is the Scons build tool, which manage the various steps of the analysis.

**TODO**
-->

## Alternative workflow pipelines

With circompara2 you can chose to run either the circRNA, the linear genes (i.e. a traditional gene expression pipeline), or both branches of the pipeline (the default) by specifying with the `BYPASS` parameter which branch has to be skipped. Moreover, the `BYPASS` parameter can be set to `"linear,linmap"` if you already have the alignment files in BAM format and don't want to/can't/don't need to preprocess the raw reads. Then, circompara2 will extract the unaligned reads to search circRNAs from the BAM files listed in the LINMAPS parameter and use the BAM files to compute the CLPs.

# Tests and test data

The `test_circompara` directory contains a small dataset to check an
installation in a few minutes: the genome sequence and Ensembl annotation of
the CFLAR and HIPK3 gene regions (`annotation/`), reads of two paired-end
samples (`reads/`), and two project directories: `analysis` (paired-end
samples) and `analysis_se` (the same reads as single-end samples), each with
its `meta.csv`; `vars.py` sets the genome and annotation. Run `circompara2` in
either project directory (see [Test your installation](#test-your-installation)).
The reads are not strand-specific.

The `tests` directory contains regression tests that do not need the
aligners: `tests/dryrun_configs.sh` lists the commands of about 40
parameter configurations with `scons -n` and checks the strand options and
the PE_AS_SE logic, `tests/test_run_info.sh` checks the `run_info` records,
and `tests/test_*.sh` check single helper scripts. They need Python 2.7 and
SCons 3.1.2 on `PATH` (e.g. the virtual environment and `bin` of an
installation), some also bedtools, R with data.table, or ccp2tools:

``` bash
source /path/to/p2.7venv/bin/activate; export PATH=/path/to/circompara2/bin:$PATH
for t in tests/test_*.sh; do bash $t; done
bash tests/dryrun_configs.sh /tmp/dryrun_out
```

The same tests run on GitHub Actions (`.github/workflows/tests.yml`).

# How to cite

If you used CirComPara2 for your analysis, please add the following citation to your references:

Enrico Gaffo, Alessia Buratin, Anna Dal Molin, Stefania Bortoluzzi, Sensitive, reliable and robust circRNA detection from RNA-seq with CirComPara2, Briefings in Bioinformatics, 2021;, bbab418, https://doi.org/10.1093/bib/bbab418

The software is archived on Zenodo: https://doi.org/10.5281/zenodo.25260243
always leads to the latest version, and each release has its own DOI (0.2.0:
https://doi.org/10.5281/zenodo.25260244).

Please also report the CirComPara2 version you used (`VERSION`, or the
`circompara2_version` and `git_describe` lines of
`run_info/<run>/invocation.tsv`). Citation metadata are in `CITATION.cff`
(GitHub shows a "Cite this repository" button) and `codemeta.json`.

# License

CirComPara2 is free software released under the GNU General Public License,
version 3 or (at your option) any later version (GPL-3.0-or-later): see
`COPYRIGHT` for the copyright notice and `LICENSE` for the full licence
text. The tools that the installer downloads (aligners, circRNA
detection methods, etc.) are distributed under their own licenses.
