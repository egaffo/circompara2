# CirComPara2: robustness, packaging and FAIR plan

Started 2026-12-10 (Thursday handoff, `fair-robustness`), continued on the
branch `weekend-2026-12` (2026-12-12). Evidence tags: **[Verified]** =
reproduced/tested, **[Likely]** = strong inference from code/docs,
**[Uncertain]** = needs a check. Detailed log with commands and numbers:
`PROGRESS.md` of the weekend run.

## 1. Summary

| Area | Done on `weekend-2026-12` | Still open |
|---|---|---|
| Installer | segemehl/FastQC URLs, pybedtools pin, idempotent re-runs, fail-fast, ccp2tools package, SHA-256 of all downloads, pip constraints file, `CCP2_CRAN_REPO` | `install_R_libs.R` may still use packages of the user's personal library on a native install (the Docker build, with no such library, shows the installer itself is complete) |
| Bugs | Thursday fixes ported (intron annotation #17, strand handling, pipefail, ...); D1, D2, D3, D6, D7 resolved | D4 (licence), CIRCexplorer2+segemehl strand matching (uncommitted, see 3) |
| Linear counts | new definition via ccp2tools (section 4) | push ccp2tools and update the pin |
| Packaging | conda dropped (decision of the maintainer); Docker image from the native installer, tested (section 5) | publish the image (`docs/FAIR_CHECKLIST.md`) |
| FAIR | - | CITATION.cff, codemeta, full GPL text, DOI, release (section 6) |

## 2. Bugs fixed

From the Thursday handoff (ported with `cherry-pick -x`):
1. Introns were whole gene bodies with bedtools >= 2.27 (bug #17 fix
   incomplete). Results-changing (exon/intron labels). **[Verified]**
2. Strand handling of circRNA methods for stranded libraries (TopHat2
   library type for FR, DCC strandedness, SE `R` reads reverse complemented
   for circRNA detection, `--rna-strandness=RF` syntax). **[Verified by
   dry-run]**
3. Empty `CIRCRNA_METHODS`, unknown method names; `BYPASS=linmap` with SE
   samples; `set -o pipefail` in command pipes; streaming
   `fastq_rev_comp.py`; wrappers pass all arguments; installer fail-fast;
   `R.utils` installed; Trimmomatic without the `TRIMMOMATIC` variable;
   python2 shebangs; find_circ pinned. **[Verified]**

Installer (phase 00): segemehl from the Galaxy depot (+ sha256), FastQC over
https, pybedtools 0.8.2 for CIRCexplorer2 on Python 2.7, `SymLink` replaces
existing links, pip targets `Precious`. **[Verified]**

## 3. Decisions

| # | Issue | Outcome |
|---|---|---|
| D1 | `filter_and_cast_circexp.R` put 0 instead of the real count in samples below the threshold | **Fixed** (c979fe8): reliable circRNAs keep their counts in all samples. Results-changing. |
| D2 | Host-gene/intron annotation needed `gene` records and Ensembl attributes | **Fixed** (5192968): gene spans from transcripts/exons, GENCODE `gene_type`. Results-changing (annotation labels). |
| D3 | genePred gene names vs IDs | **Fixed** (ee92151): gene IDs in both, join by transcript ID. |
| D4 | `fasta_len.py`, `QRE_finder.py`: "any use must be approved by Enrico Gaffo" vs GPL-3.0 | **Open**: the maintainer must decide (relicense to GPL-3.0-or-later). |
| D5 | DCC `LIN_COUNTER=dcc` strand flags | **Moot**: `LIN_COUNTER=dcc` deprecated (section 4). |
| D6 | Duplicated mate IDs with `FIX_READ_HEADER=False` | **Fixed** (718aa5c). No effect on the test data. |
| D7 | samtools 0.1.20 PATH swap for circRNA_finder | **Removed** (7cb4a54): identical outputs. |
| - | CIRCexplorer2+segemehl: reads matched to circRNAs also by strand in unstranded data (drops reads) | **Uncommitted** in the working tree (phase 01 interrupted): needs a test and a before/after run. **[Uncertain]** |
| - | `BYPASS=linmap` without `LINMAPS` crashes in `circpipe.py` (`None.abspath`) | **Open**: should stop with a clear message. **[Verified]** |

## 4. Linear counts on the backsplice ends (circular-to-linear ratio)

**Before** (`LIN_COUNTER=ccp`): `bedtools flank -b 1` + `bedtools coverage
-counts -sorted` per BAM through `parallel --pipepart`, both ends summed.
Problems **[Verified]** on the test data: every alignment overlapping the
flanking base was counted, spliced or not (CFLAR:337-451, sample_B: 132
records at the start flank = 78 unspliced + 54 spliced, from 95 fragments,
none spliced at the backsplice); mates counted twice; for stranded circRNAs
the strand was dropped from `circ_id` and both strands summed, so
`ccp_bks_linexp.csv` could not be joined with `reliable_circexp.csv` (0 of 30
/ 0 of 132 reliable cells in the RF / R test runs).

**Now**: `ccp_bks_linear_counts.R` calls `ccp2tools::write_lin_bks_counts()`.
Fragments (read names) with an intron ending on the base before the circRNA
start or starting on the base after its end; strandedness from
`--rna-strandness` (F/FR = 1, R/RF = 2, featureCounts convention); circRNA
IDs with strand only for stranded circRNAs. Output
`circrna_linexp/bks_lin_frag_counts.csv` (recycled by
`ccp2tools::combine_ccp2_runs()`) and `ccp_bks_linexp.csv` (`lin.reads` =
fragments at either end, plus `lin_start`, `lin_end`).
Verified by a BAM with counts known by construction (ccp2tools and
CirComPara2 tests), and on the test runs by an independent re-count with
samtools (0 mismatches in all samples of PE, SE, PE RF and SE R runs).
Effect on the test data: totals drop ~8x; circRNAs with at least one end on
an annotated exon boundary always get linear fragments, circRNAs with both
ends elsewhere almost never (2/342 PE pairs), so their ratio becomes 1.
**[Verified]**

The ccp2tools package is installed by the installer from
`CCP2TOOLS_GIT` @ `CCP2TOOLS_COMMIT` (defaults in `install_tools.py`).
`LIN_COUNTER=dcc` is deprecated (warning, ccp used).

**To do**: push ccp2tools branch `weekend-2026-12` (commit 6b0a3bd) and
update the default `CCP2TOOLS_COMMIT` if its hash changes; consider trimming
ccp2tools' heavy Imports (loading takes ~20 s and prints 16 "replacing
previous import" warnings).

## 4b. Paired-end reads processed as single-end (`PE_AS_SE`, 2026-12)

Implemented (see README section and CHANGELOG). Open items:
- Mate IDs that differ by more than a trailing `/1` `/2` (e.g. fastq-dump
  `--readids`: `SRR.1.1` / `SRR.1.2`) are not recognised as one fragment:
  counted twice in fragment-level counts.
- A `--library-type` set by the user in `TOPHAT_PARAMS` is kept as given;
  with `PE_AS_SE` on stranded data the reads are sense (`fr-secondstrand`),
  so a value describing the original library would be wrong.
- `BYPASS=linmap` without `PE_AS_SE` gives the circRNA methods the raw reads
  even when `PREPROCESSOR` is set (with `PE_AS_SE`: the trimmed reads).
- Stranded data with `LINMAPS`, or mixing single-end and paired-end samples,
  is rejected: supporting them needs a per-sample strandness.

## 5. Packaging

Conda was dropped by the maintainer. The native installer
(`src/utils/bash/install_circompara`) works on Ubuntu 22.04 with Python 2.7
in a virtualenv (`virtualenv` 16.7 needed for Python 2) **[Verified]**; every
download is checked with SHA-256 and pip uses a constraints file.

Docker image (2026-12, `Dockerfile`) **[Verified]**: built from the native
installer on Ubuntu 22.04 (pinned digest; 20.04 is out of standard support
and 22.04 still has `python2`; 24.04 has no Python 2), multi-stage, 2.1 GB
(2025-11 image: 4.4 GB). Results on the test data (PE, SE, 9 methods,
PE_AS_SE) identical to the native installation of the same commit; also runs
as non-root, under Singularity, and stops/resumes cleanly. Review of the
2025-11 recipe (`/sharedfs01/enrico/ccp2_docker/Dockerfile`) and what changed:

| 2025-11 recipe | now |
|---|---|
| `ubuntu:20.04` tag, unpinned | `ubuntu:22.04@sha256:...` |
| `git clone` + `git switch dev` (moving branch), `.git` deleted | build context = the checkout; `VCS_REF` build argument recorded in labels, `BUILD_INFO` and every `run_info` |
| apt-key from keyserver, R from CRAN apt (latest) | key fingerprint checked, `r-base-core` version pinned, CRAN packages from a dated Posit Package Manager snapshot (binaries) |
| FastQC 0.12.1 and GNU parallel added outside the installer, CIRCexplorer2 cloned and installed with unpinned requirements | everything from `install_circompara` (same versions as native, checksums, pip constraints) |
| compilers, `-dev` packages, archives kept (4.4 GB) | multi-stage; archives and object files removed (2.1 GB) |
| no entry point, root-owned outputs unless `-u` | entry point (pipeline or command), works with `-u`, switches to the project directory owner when started as root, writable HOME, tini |
| no labels | OCI labels; image tag/commit/date in `run_info` |

Open: Ubuntu packages are not pinned (a rebuild gets current security
updates); Bioconductor packages float within release 3.23; the image is not
published (see `docs/FAIR_CHECKLIST.md`); the `docker` CI workflow needs the
pinned ccp2tools commit on GitHub.

CIRI2 note **[Verified]**: CIRI2 with `-T > 1` splits the SAM file by size
among threads; reads at the chunk borders can be listed twice or lost. Until
46395fe the SAM kept BWA's `@PG` line (absolute paths), so the chunk borders
and CIRI2's results depended on the project path: native vs Docker runs gave
86 vs 85 junction reads for HIPK3:29741-30839 in SE sample_B (83 unique reads
in both; 83 with `-T 1`), and a read of sample_D was found only in the Docker
run. The `@PG` line is now removed (native and Docker inputs byte-identical,
identical results). Still open: CIRI2 results depend on `CPUS` (`-T`); use
`-T 1` if exact independence from the thread number matters (slower).

## 6. FAIR

Mapped to Sandve et al. 2013 (*Ten simple rules for reproducible
computational research*, PLoS Comput Biol, PMC3812051) and FAIRsoft
indicators (Martín del Pico et al. 2024, Bioinformatics 40(8) btae464).

| Indicator | Status | Action |
|---|---|---|
| F1 identifier, versioned releases | tags exist, no DOI | Connect GitHub to Zenodo; release `v0.2.0` from this branch |
| F2 structured metadata | missing | add CITATION.cff, codemeta.json with ORCIDs (phase 04) |
| F3 registries | **[Uncertain]** bio.tools entry not checked (host blocked) | register/update bio.tools, link OpenEBench |
| A1 downloadable, working | README points to images built from unpublished recipe | publish image (GHCR/Docker Hub) built by CI from `Dockerfile`; consider a bioconda recipe after the Py3 port |
| A2/R4 version control, history | git; CHANGELOG.md started | tag releases |
| A3 no restrictions / R2 licence | LICENSE has only the GPL header; 2 scripts with a restrictive note | add full GPL-3.0 text; D4 |
| I1 standard formats | GTF/BED/CSV; `.csv` files that are tab-separated | document output formats in README/wiki; fix extensions |
| I3 dependencies machine-readable | installer pins (tool versions, ccp2tools commit) | codemeta requirements; keep in sync per release |
| Test data / R | test dataset; `tests/` (dry-run + regression tests) | CI workflow (phase 04) |
| Sandve 1, 3 (provenance, exact versions) | parameters in `vars.py` only | write a run manifest (vars, tool versions `--version`, git commit, image digest) into each output dir |
| Sandve 6 (random seeds) | seeds set for HISAT2/STAR/bowtie2 | document; check StringTie/segemehl |

## 7. Python 3 migration (next phase, not started)

Blocking pieces: SCons 3.1.2 scripts in Python 2 syntax (`print` statements,
`except X, e`, `iteritems`, `basestring`); DCC 0.4.8 + patch (DCC >= 0.5 is
Python 3: port the CombineCounts patch); CIRCexplorer2 2.3.8 (noarch, runs on
Py3); find_circ (Py2 only; find_circ2 or a port); TopHat2 (Py2 only, no
Py3 version: consider dropping `circexplorer2_tophat`). With all on Py3 a
single conda env and a bioconda recipe become possible.

