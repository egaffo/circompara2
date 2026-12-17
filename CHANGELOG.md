# Changelog

All notable changes to CirComPara2 are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

- Zenodo DOIs in `CITATION.cff`, `codemeta.json` and the README.
- README: the 0.2.0 Docker image is on Docker Hub (name and digest).
- Docker image: 1.25 GB instead of 2.14 GB, with the same tools and package versions. Files not
  needed to run are removed at the end of the build
  (`src/utils/bash/trim_install`): tool sources and static libraries, debug
  binaries, example and test data, C++ headers and help pages of the R
  packages, test suites of the Python packages. Licence files are kept.
- Installer: `cuffnorm`, `cuffquant` and `gtf_to_sam`, which CirComPara2 does
  not use, are no longer linked in `bin/` (and not in the Docker image).
- ccp2tools 0.3.2 (`7d8589d`) instead of 0.3.1: same results; it no longer
  needs the R packages car, boot and aod and their dependencies.

## [0.2.0] - 2026-12-15

Changes since 0.1.2.1.

**Single-end samples: the circRNA read counts of earlier versions (0.1.2.1
included) are too high** when they were run with the default `CIRC_MAPPING`:
a read found by different methods could count twice. Run these samples again;
do not combine their old counts with those of this version. Paired-end
samples, and runs with `CIRC_MAPPING='SE'`, are not affected. See "Fixed",
first entry.

**Other results that change:** intron/host-gene annotation labels,
`reliable_circexp.csv` cells of circRNAs reliable in another sample,
strand-specific libraries (strand options of the circRNA methods and strand
of the backsplice reads), and the linear counts on the backsplice ends (new
definition, see "Changed"). With the default unstranded settings the circRNA
read counts of the paired-end test data are unchanged.

### Added
- **Docker image recipe** (`Dockerfile`, `.dockerignore`): Ubuntu 22.04
  pinned by digest, multi-stage build (compilers and `-dev` packages only in
  the build stage; 2.1 GB instead of 4.4 GB for the 2025-11 image), R 4.6.2
  and CRAN packages from a dated snapshot, all tools installed by
  `install_circompara` with checksums, ccp2tools at the pinned commit (or
  from a local clone with `--build-context ccp2tools=...`). Entry point
  (`src/utils/bash/ccp2_docker_entrypoint`): runs the pipeline in `/data`,
  or another command of the image; works with `-u $(id -u):$(id -g)`
  (writable HOME), runs as the owner of the project directory when started
  as root, clear message without `vars.py`; `docker stop`/Ctrl-C stop the
  whole pipeline (tini). OCI labels and the image tag, git commit and build
  date in every `run_info`. Tested with the test data (paired-end,
  single-end, all 9 methods, `PE_AS_SE`, non-root, Singularity): results
  identical to a native installation of the same commit. See README.
- GitHub Actions workflow `docker.yml`: builds the image and runs the test
  data in it as a non-root user (on version tags and on demand).
- `docs/FAIR_CHECKLIST.md`: release, DOI and image publishing commands for
  the maintainer.
- Installer: SHA-256 check of every downloaded archive; pip constraints file
  (`src/sconstructs/python2_constraints.txt`) with the versions of all Python
  packages; `CCP2_CRAN_REPO` to install R packages from another CRAN
  repository (e.g. a dated snapshot). R packages: hard dependencies only
  (`dependencies = NA`).
- **Run provenance**: every run writes `run_info/<date>_<time>_<pid>/` in the
  project directory with the command line, start/end time, exit status,
  user, host, working directory, CirComPara2 version (`VERSION`,
  `git describe --dirty`, `BUILD_INFO`, Docker image tag/VCS reference),
  the full timestamped log (`circompara.log`), copies of `vars.py` and the
  META file, all parameters as given and as resolved (`parameters.json`),
  random seeds, checksums of reference/annotation/index files
  (`checksums.tsv`), versions of all tools and of the Python and R packages,
  and the state of every output file (rebuilt or up to date).
  `run_info/targets_provenance.tsv` records the run that last built each
  file; a warning lists the parameters (and tool versions) that changed since
  the last build. `src/utils/python/ccp2_run_info.py` regenerates a `vars.py`
  from a `parameters.json` and compares two of them;
  `src/utils/bash/ccp2_versions` prints the tool versions. New option
  `CHECKSUM_READS` (md5 of the read files). See README, "Reproducibility".
- `VERSION` file; the installer writes `BUILD_INFO` (version, git commit,
  install date).
- `CITATION.cff`, `codemeta.json`, `docs/FAIR_CHECKLIST.md`,
  `docs/IMPROVEMENT_PLAN.md`; README sections on output formats,
  reproducibility, tests, citation and license; GitHub Actions workflow
  (`.github/workflows/tests.yml`).
- Tests (`tests/`): SCons dry-run of 38 configurations with assertions on
  strand options, linear counting and PE_AS_SE (`dryrun_configs.sh`),
  intron/gene-span/genePred/read-header/read-statistics/filtering helpers,
  linear backsplice counts on a constructed BAM, run provenance
  (`test_run_info.sh`).
- **`PE_AS_SE` option: process paired-end samples as single-end reads**
  (default `False`), for degraded/fragmented RNA where trimming often
  discards one mate. Each mate is kept or discarded independently (with
  Trimmomatic, paired and unpaired survivors are used), the reads of both
  mates are merged into one single-end FASTQ per sample (new
  `src/utils/python/pe_as_se_reads.py`; mates keep the same read name in the
  alignments, and the mate number is carried into the circRNA input as the
  `\1`/`\2` ID suffix, so fragment-level counts still merge the two mates),
  aligned with HISAT2 as single-end reads (`--no-softclip`, unless `--sp` is
  given, so that reads crossing a backsplice by a few bases still reach the
  circRNA methods, as their discordant pairs do in paired-end mode) and given
  to every circRNA method as single-end reads. Stranded `RF`/`FR` libraries are converted to sense
  reads (`--rna-strandness F` and matching TopHat2, DCC, find_circ,
  StringTie and linear-count strand options). Read statistics count reads
  (`collect_read_stats.R --pe_as_se`). Stranded data with `LINMAPS`, or with
  a mix of single-end and paired-end samples, is rejected. Mates whose IDs
  differ by more than a trailing `/1`/`/2` (e.g. fastq-dump `--readids`:
  `SRR.1.1`/`SRR.1.2`) count as two fragments, and a warning is printed;
  `PE_AS_SE_STRIP_MATE_ID=True` also strips a trailing `.1`/`_1`/`.2`/`_2`
  (the run stops if the first reads of the two mates still differ, or
  already have the same ID, as plain `SRR.<spot>` IDs). See the README.
  Test helpers: `tests/test_pe_as_se_reads.sh`,
  `tests/test_collect_read_stats.sh`, `tests/make_degraded_reads.py` (builds
  a degraded copy of the test reads deterministically), dry-run assertions.
- `trim_read_header.py -m`: take the mate number from the read description.
- Tests: `tests/test_bks_linear_counts.sh` (linear counts on a BAM built
  with known counts), dry-run assertions for the linear counting commands.

### Changed
- **Licence (D4):** `LICENSE` now holds the full GPL-3.0 text; the
  copyright notice moved to `COPYRIGHT`. `src/utils/python/fasta_len.py`
  and `QRE_finder.py` are now GPL-3.0-or-later, like the rest of
  CirComPara2 (their notes said that any use must be approved by the
  author).
- **Linear counts on the backsplice ends (`ccp_bks_linexp.csv`, used for
  the circular-to-linear ratio) have a new definition.** For each circRNA and
  sample, CirComPara2 now counts the *fragments* that are *linearly spliced*
  at a backsplice end: a read has an intron (CIGAR `N`) that ends on the base
  just before the circRNA start, or starts on the base just after the
  circRNA end, plus (by default) the unspliced fragments with an aligned
  block across the end (read-through/intronic reads). The new option
  `LIN_COUNT_UNSPLICED=False` counts only the spliced fragments (circRNAs
  whose ends are not splice sites then get 0). Mates of a pair count once;
  soft-clipped backsplice reads and circRNA-internal reads are never
  counted. With stranded
  libraries only fragments from the circRNA strand are counted (forward for
  `F`/`FR`, reverse for `R`/`RF`). The counting is done by the
  [ccp2tools](https://github.com/egaffo/ccp2tools) R package
  (`write_lin_bks_counts()`), which the installer now installs at a pinned
  commit, release 0.3.1 (`CCP2TOOLS_GIT`, `CCP2TOOLS_COMMIT` to change it).
  ccp2tools also counts unspliced fragments by default (since 0.3.0), so
  `combine_ccp2_runs()` reuses the counts stored by default runs.
  Before, every alignment record overlapping the base flanking either end was
  counted (`bedtools coverage`), spliced or not, so pre-mRNA/intronic reads
  and both mates of a pair were counted, and the two ends were summed.
  Counts are therefore lower: compare ratios only between runs of the same
  version and `LIN_COUNT_UNSPLICED` setting.
- `ccp_bks_linexp.csv`: `circ_id` keeps the strand (`chr:start-end:strand`)
  when circRNAs are stranded, as in `reliable_circexp.csv` (before, the strand
  was dropped and the counts of the two strands were summed); new columns
  `lin_start` and `lin_end` (fragments at each end), `lin.reads` is the
  number of fragments at either end. New file
  `circular_expression/circrna_linexp/bks_lin_frag_counts.csv`, which
  `ccp2tools::combine_ccp2_runs()` reuses when combining projects.
- `LIN_COUNTER=dcc` is deprecated: a warning is printed and the ccp method is
  used. Unknown `LIN_COUNTER` values are rejected.
- The `circompara2`, `make_indexes` and `make_circrna_html` wrappers pass all
  their arguments to SCons (before, only the first one: options had to be
  quoted together as in `circompara2 "-j4 -i"`, which now fails; write
  `circompara2 -j4 -i`). The `circompara2` wrapper also merges SCons' standard
  error into its standard output (and the log).
- HISAT2 runs with `--reorder` and BWA-MEM with `-K 100000000`: their output
  no longer depends on the thread order or on `CPUS` (before, the unaligned
  reads reached the circRNA aligners in a different order in every run and
  BWA could place multi-mapping reads differently). `-K` is part of the BWA
  command, so existing BWA results are rebuilt. No change in the final
  tables of the test data.
- `CIRCRNA_METHODS`: an empty value selects all methods; unknown method names
  stop the run.
- The installer stops at the first failing step (pass `-i` for the old
  behaviour) and installs pinned versions: find_circ commit 8655dca,
  pybedtools 0.8.2, segemehl 0.3.4 from the Galaxy depot (checksum checked),
  FastQC 0.13.0 (was 0.11.9; from GitHub; its launcher needs `python3` and
  takes `--outdir`, now used instead of `-o`; Basic Statistics drop
  "Sequences flagged as poor quality" and add total bases and mean/median
  length, none of which CirComPara2 reads), the ccp2tools R package at a
  pinned commit.
- ccp2tools source: unless `CCP2TOOLS_GIT` is set (then it is the only
  source), the installer takes the pinned commit from the first of GitHub,
  `CCP2TOOLS_LOCAL` and `../ccp2tools` (next to CirComPara2) that has it, and
  records the source used in `tools/R_libs/ccp2tools/ccp2tools_commit.txt`.
  git never asks for a password (`GIT_TERMINAL_PROMPT=0`). Existing installs
  re-install ccp2tools once. Test: `tests/test_ccp2tools_source.sh`.

### Fixed
- **Single-end samples: backsplice reads counted twice.** Some methods get
  the single-end reads with a `\` at the end of the read ID, which was not
  removed when the reads of the methods were merged: a read found by both
  groups of methods (e.g. CIRI2 and DCC) counted as two fragments. With the
  default `MIN_READS=2`, circRNAs with one read passed the filter. On the
  single-end test data: total count 957 -> 473, reliable circRNAs 36 -> 10
  (the 26 removed have one read each). Paired-end samples are not affected,
  nor are single-end samples run with `CIRC_MAPPING='SE'`.
- **Strand of the backsplice reads in stranded libraries**, checked on
  simulated reads of 40 circRNAs of known strand (RF, FR, R and F with the
  default `CIRC_MAPPING`; RF also with SE, PE and `PE_AS_SE`): now all the
  methods give the right strand.
  - circRNA_finder: always the wrong strand when STAR aligns sense reads (the
    default).
  - testrealign: the strand of the alignment was reported as it is, wrong for
    the antisense mate (half of the reads of RF and FR, all of R). With
    circRNA_finder, it made false "reliable" circRNAs on the other strand.
  - CIRCexplorer2 with BWA and segemehl: the reads of the antisense mate were
    dropped (about half of the reads).
  - DCC with STAR in `CIRC_MAPPING` PE: the reads were lost (a single `NA`
    read per circRNA).
- CIRCexplorer2-segemehl (`get_ce2_segemehl_bks_reads.R`): with unstranded
  data, the backsplice reads were matched to the CIRCexplorer2 circRNAs also
  by strand, so the reads aligned on the other strand were dropped (68 of 92
  reads of a test circRNA). Reads are now matched by coordinates only and
  get the circRNA strand; stranded data (`-s`, set from the library type)
  keep the strand matching. **Results change** for the CIRCexplorer2-segemehl
  read files on unstranded data: 44-68% more backsplice reads on the test
  data (PE read assignments 289 -> 415, SE 281 -> 454); the final tables
  (`reliable_circexp.csv`, union counts) are unchanged, as other methods
  already counted these reads. Test: `tests/test_ce2_segemehl_bks_reads.sh`.
- R packages and the user's personal R library: `install_ccp2tools.R`
  failed ("could not install R package(s)") when the ccp2tools dependencies
  were already in the personal library (BiocManager skipped them, and the
  final check, which ignores that library, found them missing), and
  `install_R_libs.R` silently left out of `tools/R_libs` the dependencies
  found there (e.g. Rcpp, VennDiagram), so the installation needed the home
  directory's packages. Both scripts now hide the personal library while
  installing, and `install_R_libs.R` checks that its packages load from
  `tools/R_libs` and the system libraries only.
- testrealign/CIRCexplorer2-segemehl: `filter_segemehl.R` dropped the first
  backsplice record of segemehl's output (a different read in each run, as
  segemehl's output order varies); a sample without segemehl backsplices
  stopped the script. **Results change**: one more 1-read testrealign
  circRNA in each test layout (PE `HIPK3:27967-28014`, SE
  `HIPK3:94949-95024`); `reliable_circexp.csv` unchanged.
- CIRI2 results depended on the path of the project directory: CIRI2 `-T`
  splits its input SAM by size, and BWA's `@PG` header line (with absolute
  paths) moved the chunk borders, where reads can be lost or counted twice.
  The `@PG` line is now removed from CIRI2's input. **Results change**:
  CIRI2 raw outputs and read statistics can change by reads at the chunk
  borders (test data: CIRI read statistics of 3 SE samples changed by 1);
  CirComPara2 circRNA tables of the test data unchanged.
- `circompara2 -h` failed in a directory without `meta.csv`.
- `run_info`: the `user` entry was split over two lines for a user ID
  without a name (e.g. `docker run -u`).
- Read filtering/annotation fixes of the 2026-12 maintenance (see
  `docs/IMPROVEMENT_PLAN.md`): intron annotation (bug #17), strand handling
  of circRNA methods for stranded libraries, `filter_and_cast_circexp.R`
  real counts of reliable circRNAs in all samples, host-gene annotation
  without `gene` records and with GENCODE attributes, genePred gene IDs,
  distinct mate IDs with `FIX_READ_HEADER=False`, `set -o pipefail` in
  command pipes, installer fail-fast and download fixes.
- Strand handling in detail: FR paired-end data got TopHat2
  `fr-firststrand` and unstranded DCC; single-end reverse-stranded reads were
  not reverse complemented before circRNA detection; a user `--library-type`
  in `TOPHAT_PARAMS` was overwritten; `--rna-strandness=RF` (with `=`) was
  not recognized.
- A crashed aligner in a pipe left a truncated file that SCons recorded as
  up to date (`set -o pipefail`).
- `BYPASS=linmap` crashes with single-end samples; `trimmomatic.py`
  KeyError without the `TRIMMOMATIC` variable; `make_circrna_html` wrong
  `PYTHONPATH`; installer re-runs (existing links, pip targets deleted).
- `BYPASS=linear,linmap` without `LINMAPS` crashed while reading the build
  graph (`'collections.defaultdict' object has no attribute 'abspath'`): a
  sample without pre-computed alignments got the LINMAPS dict of all the
  samples.
- `BYPASS=linmap` (with the linear analysis) without `LINMAPS`, or with
  `LINMAPS` missing some samples, stopped with a Python `TypeError`: now a
  clear error lists the samples without alignments.
- Runs stopped when a sample had no circRNA for a method:
  find_circ without filtered candidates or sites, empty circRNA_finder
  result, empty segemehl trans-split file, DCC without STAR chimeric reads.
  Long backsplices of segemehl were ignored in samples without shorter ones.
- A sample without any circRNA had no column in `reliable_circexp.csv`: now
  it has a column of 0. Sample names made of digits are kept as they are
  (`001` became `1`).
- Projects without circRNAs in any sample, such as the runs of one sample at
  a time (Nextflow wrapper), stopped with an R error: now they complete, with
  the usual tables holding the header only. Test: `tests/test_no_circrnas.sh`.
- `gene_annotation.R` stopped when no circRNA, or every circRNA, was
  intergenic; the gene biotypes were all lost when the first circRNA was
  intergenic.
- Fixes on `dev` before the 2026-12 maintenance: segmentation faults of
  data.table on machines with many cores (> 92); tables with few lines read
  with the wrong separator (e.g. the TopHat fusion output); error in the read
  statistics with `BYPASS=circular`.

### Known issues
- CIRI2 results depend on `CPUS` (CIRI2 `-T` splits its input by size; reads
  at the borders can be lost or counted twice). CirComPara2 counts unique
  read IDs, so only lost reads change its counts (by a read or so on the
  test data). Kept as is for speed (maintainer decision): use the same
  `CPUS` for runs to be compared exactly.

### Removed
- The bedtools/GNU parallel linear counting (`sorted_sn_circ.gtf`,
  `chr_len.genome`, `<sample>_bks_linear_counts.tab`, `bks_linear_counts.tab`)
  and the DCC linear counting (`LinearCount`).
- samtools 0.1.20 and the PATH swap for circRNA_finder.

## [0.1.2.1] and earlier

See the git history (tags `v0.1`, `v0.1.1`, `v0.1.2`, `v0.1.2.1`).
