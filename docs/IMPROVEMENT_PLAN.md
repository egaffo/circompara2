# CirComPara2: robustness, packaging and FAIR plan

Started 2026-12-10 (Thursday handoff, `fair-robustness`), continued on the
branch `weekend-2026-12` (2026-12-12; merged into `dev` and `master` on
2026-12-14). Evidence tags: **[Verified]** =
reproduced/tested, **[Likely]** = strong inference from code/docs,
**[Uncertain]** = needs a check. Outcome, before/after numbers on the test
data and the decisions to review: `docs/WEEKEND_REPORT_2026-12.md`. The
detailed log with commands (`PROGRESS.md` of the weekend run) is
`docs/WEEKEND_PROGRESS_2026-12.md`. Both files are kept on the `dev` branch
only.

## 1. Summary

Status on 2026-12-12 (branch head, phase 06 checks: all tests pass; PE, SE,
stranded RF/R and PE_AS_SE test runs exit 0 natively and in the Docker image
with identical tables).

| Area | Done in the 2026-12 maintenance | Still open |
|---|---|---|
| Installer | segemehl/FastQC URLs, pybedtools pin, idempotent re-runs, fail-fast, ccp2tools package, SHA-256 of all downloads, pip constraints file, `CCP2_CRAN_REPO`, hard R dependencies only, R packages installed without the user's personal R library | none |
| Bugs | Thursday fixes ported (intron annotation #17, strand handling, pipefail, ...); D1, D2, D3, D6, D7 resolved; `BYPASS=linear,linmap` crash; `filter_segemehl.R` first record; CIRI2 `@PG`; `-h` without meta.csv; D4 (licence); CIRCexplorer2+segemehl strand matching | `BYPASS=linmap` without `LINMAPS` (section 3); phase-01 systematic code review (step 2) not done |
| Linear counts | new definition via ccp2tools (section 4) | push ccp2tools and update the pin |
| PE as SE | `PE_AS_SE` option (section 4b) | items in section 4b |
| Reproducibility | `run_info/` per run (parameters, versions, checksums, log, rebuilt targets); HISAT2 `--reorder`, BWA `-K`: identical outputs between runs and natively vs Docker | CIRI2 depends on `CPUS` (`-T`, documented); Ubuntu/Bioconductor packages in the image float within their release |
| Packaging | conda dropped (decision of the maintainer); Docker image from the native installer, tested (section 5) | publish the image (`docs/FAIR_CHECKLIST.md`); CI workflows never run on GitHub |
| FAIR | `VERSION`, `CHANGELOG.md`, `CITATION.cff`, `codemeta.json`, CI workflows, README (outputs, reproducibility, tests, citation) | DOI, bio.tools, ORCIDs, full GPL text, release tag (section 6) |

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
| D1 | `filter_and_cast_circexp.R` put 0 instead of the real count in samples below the threshold | **Fixed** (3548a21): reliable circRNAs keep their counts in all samples. Results-changing. |
| D2 | Host-gene/intron annotation needed `gene` records and Ensembl attributes | **Fixed** (1c85cd3): gene spans from transcripts/exons, GENCODE `gene_type`. Results-changing (annotation labels). |
| D3 | genePred gene names vs IDs | **Fixed** (edb5ec4): gene IDs in both, join by transcript ID. |
| D4 | `fasta_len.py`, `QRE_finder.py`: "any use must be approved by Enrico Gaffo" vs GPL-3.0 | **Open**: the maintainer must decide (relicense to GPL-3.0-or-later). |
| D5 | DCC `LIN_COUNTER=dcc` strand flags | **Moot**: `LIN_COUNTER=dcc` deprecated (section 4). |
| D6 | Duplicated mate IDs with `FIX_READ_HEADER=False` | **Fixed** (fc423b2). No effect on the test data. |
| D7 | samtools 0.1.20 PATH swap for circRNA_finder | **Removed** (0be4f44): identical outputs. |
| - | CIRCexplorer2+segemehl: reads matched to circRNAs also by strand in unstranded data (drops reads) | **Fixed**: unstranded data matched by coordinates only, `-s` for stranded data (`tests/test_ce2_segemehl_bks_reads.sh`). Evaluated 2026-12-12 [Verified]: on unstranded test data CIRCexplorer2-segemehl keeps 44-68% more backsplice reads (PE read assignments 289 -> 415, SE 281 -> 454); final tables unchanged (the reads are also found by other methods); stranded runs unchanged. |
| - | `BYPASS=linear,linmap` without `LINMAPS` crashed (`defaultdict` has no `abspath`) | **Fixed** (b5b639a). |
| - | `BYPASS=linmap` (linear part not bypassed) without `LINMAPS` | **Open** [Verified 2026-12-12, dry run]: `TypeError: list indices must be integers, not str` in `linear_quantexp.py:114` (StringTie raw counts of a sample without alignments). Should stop with a clear message. |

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

The ccp2tools package is installed by the installer at `CCP2TOOLS_COMMIT`
(default in `install_tools.py`) from `CCP2TOOLS_GIT` if set, otherwise from
the first of GitHub, `CCP2TOOLS_LOCAL` and `../ccp2tools` that has the commit
(`tests/test_ccp2tools_source.sh`), so a commit not yet on GitHub installs
from a local clone.
`LIN_COUNTER=dcc` is deprecated (warning, ccp used).

The default `CCP2TOOLS_COMMIT` is ccp2tools release 0.3.0 (`685b010`, tag
`v0.3.0`; it also removes 15 of the 16 "replacing previous import" warnings;
loading still takes ~20 s, Bioconductor). **To do**: push ccp2tools `master`
and tag `v0.3.0` to GitHub (on tigro since 2026-12-15).

## 4b. Paired-end reads processed as single-end (`PE_AS_SE`, 2026-12)

Implemented (see README section and CHANGELOG). Open items:
- Mate IDs that differ by more than a trailing `/1` `/2` (e.g. fastq-dump
  `--readids`: `SRR.1.1` / `SRR.1.2`): decided 2026-12-14, counted as two
  fragments by default (warning in the log); `PE_AS_SE_STRIP_MATE_ID=True`
  merges them. The same IDs are not merged in plain paired-end mode either
  (`trim_read_header.py` appends the mate suffix to the whole ID).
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
e572a10 the SAM kept BWA's `@PG` line (absolute paths), so the chunk borders
and CIRI2's results depended on the project path: native vs Docker runs gave
86 vs 85 junction reads for HIPK3:29741-30839 in SE sample_B (83 unique reads
in both; 83 with `-T 1`), and a read of sample_D was found only in the Docker
run. The `@PG` line is now removed (native and Docker inputs byte-identical,
identical results). CIRI2 results still depend on `CPUS` (`-T`): kept on
purpose (maintainer decision 2026-12-14, for speed) and documented in the
README; `-T 1` would remove the dependence (slower).

## 6. FAIR

Mapped to Sandve et al. 2013 (*Ten simple rules for reproducible
computational research*, PLoS Comput Biol, PMC3812051) and FAIRsoft
indicators (Martín del Pico et al. 2024, Bioinformatics 40(8) btae464).

| Indicator | Status (2026-12-12) | Action left |
|---|---|---|
| F1 identifier, versioned releases | tags up to `v0.1.2.1`; `VERSION` = 0.2.0; no DOI | tag `v0.2.0`, connect GitHub to Zenodo (`docs/FAIR_CHECKLIST.md`) |
| F2 structured metadata | `CITATION.cff`, `codemeta.json` (485f0b1), authors' ORCIDs | release date, DOI |
| F3 registries | bio.tools entry not checked **[Uncertain]** | register/update bio.tools |
| A1 downloadable, working | `Dockerfile` in the repo, image tested (section 5); native installer with checksums | push the image (Docker Hub/GHCR), record the digest |
| A2/R4 version control, history | git; `CHANGELOG.md` with 0.2.0 | date the release |
| A3/R2 licence | full GPL-3.0 text in `LICENSE`, notice in `COPYRIGHT`; `fasta_len.py` and `QRE_finder.py` GPL-3.0-or-later (D4) | none |
| I1 standard formats | GTF/BED/TSV; README documents that the `.csv` tables are tab-separated | optional: rename extensions in a major release |
| I3 dependencies machine-readable | installer pins (tool versions, checksums, pip constraints, ccp2tools commit), `codemeta.json` requirements, `run_info/<run>/tool_versions.tsv` | keep in sync per release |
| Test data / R3 | `tests/` (dry-run of ~40 configurations, helper tests), test dataset, `tests.yml` and `docker.yml` workflows | run the workflows on GitHub once pushed |
| Sandve 1, 2, 3 (provenance, manual steps, exact versions) | `run_info/<run>/` (5a64078): command, parameters given/resolved, tool/package versions, checksums, log, rebuilt targets | - |
| Sandve 6 (random seeds) | seeds of HISAT2/STAR/bowtie2 recorded in `parameters.json`; HISAT2 `--reorder` and BWA `-K` remove the thread-order effects | CIRI2 `-T` (section 5, documented) |

## 7. Python 3 migration (next phase, not started)

Blocking pieces: SCons 3.1.2 scripts in Python 2 syntax (`print` statements,
`except X, e`, `iteritems`, `basestring`); DCC 0.4.8 + patch (DCC >= 0.5 is
Python 3: port the CombineCounts patch); CIRCexplorer2 2.3.8 (noarch, runs on
Py3); find_circ (Py2 only; find_circ2 or a port); TopHat2 (Py2 only, no
Py3 version: consider dropping `circexplorer2_tophat`). With all on Py3 a
single conda env and a bioconda recipe become possible.

## 8. What is left (suggested order)

1. Push `dev` and `master` (`weekend-2026-12` was merged into both on
   2026-12-14, see `docs/WEEKEND_REPORT_2026-12.md` on `dev`) and ccp2tools
   `master` with tag `v0.3.0` (`685b010`, the pinned commit) to GitHub.
2. Run the `tests` and `docker` GitHub workflows once pushed (never run).
3. Release: release date, tag `v0.2.0`, Zenodo DOI, bio.tools, push the
   image (`docs/FAIR_CHECKLIST.md`). Done: D4, the full GPL-3.0 text, ORCIDs.
4. Done: CIRCexplorer2-segemehl strand matching (test and commit).
5. `BYPASS=linmap` without `LINMAPS`: clear error message.
6. Phase-01 step 2 (systematic review for silent failures, missing SCons
   dependencies, crashes in option combinations) was not done.
7. CIRI2 `-T` dependence on `CPUS`: decided 2026-12-14, keep `-T $CPUS` and
   document it (README, Reproducibility; CHANGELOG known issues).
8. PE_AS_SE open items (section 4b). ccp2tools: the 15 import-conflict
   warnings are fixed (decided 2026-12-14: conflicts only); the ~20 s load
   time is Bioconductor's and stays.
9. Python 3 migration (section 7).
