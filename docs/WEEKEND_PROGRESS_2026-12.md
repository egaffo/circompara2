# CirComPara2 weekend run: progress log

Copied on 2026-12-14 from `PROGRESS.md` in the weekend control directory
(since deleted): the detailed log of the 2026-12-12 run, with commands,
evidence and before/after numbers. Commit messages that say "see
PROGRESS.md" refer to this file. Commit hashes are those after the author
rewrite of 2026-12-14 (see `docs/WEEKEND_REPORT_2026-12.md`). The paths
under `$SCRATCH` (test runs, helper scripts, installs) were deleted with the
scratch directory.

## Phase 00_setup (started 2026-12-12 02:00)

### 1. Environment [Verified]

| Item | Value |
|---|---|
| CPUs (`nproc`) | 56 (run limited to MAX_CPUS=16) |
| Memory | 502 GiB total, ~496 GiB available |
| `$SCRATCH` free | 3.0 TB on /sharedfs03 (91% used) |
| `$CCP2_REPO` (= /home/enrico/tools/circompara2) | /home 642 GB free (98% used): keep big files out of it |
| Docker | 29.9.3, user in `docker` group, `docker run --rm hello-world` works without sudo |
| python2 | 2.7.18 (`/usr/bin/python` is python2); system pip2 20.3.4, **no setuptools, no virtualenv module** |
| python3 | 3.10.12, no pip |
| R | 4.6.2 (2026-10-29) system; user library ~/R/x86_64-pc-linux-gnu-library/4.6 has ccp2tools etc. |
| scons (system) | 4.0.1 (python3): NOT the 3.1.2 the pipeline needs; use the bundled `bin/scons` |
| bedtools (system) | 2.30.0 |
| Network | github.com, bioconductor.org, cloud.r-project.org, pypi.org, sourceforge.net all HTTP 200 |

Existing native installation in `$CCP2_REPO` (`bin/`, `tools/`, `py2.7venv/`,
incl. CIRI_v2.0.6): left untouched, usable as fallback.

### 2. Branches

#### CirComPara2 (`$CCP2_REPO`)

- Checked out at start: `dev` @ `7d4c131` (2025-11-07, "fix gtfToGenePred version"), clean (only untracked test outputs + `claude_handoff/`).
- **Start commit of `weekend-2026-12`: `7d4c1313f0afe75254be43910ec0cf536b60b157`** (created from HEAD and checked out in `$CCP2_REPO`).
- `git log --oneline -15` at start:
  ```
  7d4c131 fix gtfToGenePred version
  21509f3 declare TAB separator for the fread function ... (TopHat fusion output)
  e6924c8 fixed error in making the read stats file when BYPASS = 'circular'
  56e353a better handling of parallel execution by data.table functions in R scripts ...
  8f20373 fixed bug #17: the exon merging command did not consider strandedness ...
  bf0f560 fixed docker version in Readme
  dd35d5f updated docker command; added citation of published article
  3dd2303 removed prototype of wiki page ...
  7201120 fixed CirComPara2 version in Docker command
  39ecf03 init MarkDown document for the Wiki
  303c362 removed the --ignore-installed option from pip install commands ...
  edad065 updated reported version of the docker
  418df13 amended wrong parameter suggestion
  c3b8074 fix fail of CircClust annotation
  f5bac38 fixed installation target for R packages after removing ballgown ...
  ```
- Other branches (`git branch -a -v`), relative to the start commit:
  - `master` bf0f560, `bugfix` 21509f3, `origin/bugfix` 56e353a, `github/bugfix` 8f20373: all ancestors of `dev` (nothing missing).
  - `times` / `origin/times` c41ab22: **2 commits not in dev** (2021): `edcd23c added time (and peak memory) logging to the main tasks`, `c41ab22 fixed time command postfix`. Not merged; relevant to phase 04 (provenance/run logging) as a source of ideas.
- So `dev` == start commit: the baseline "dev" run is the same as the "start" run (done once, see section 6).

#### ccp2tools (`$CCP2TOOLS_REPO`)

- Checked out at start: `bkslincount` @ `ba2305e` ("Run backsplice linear counting on SLURM; add a command-line collector"). Untracked `patches/` dir (user's, left alone).
- `git log --oneline -15`:
  ```
  ba2305e Run backsplice linear counting on SLURM; add a command-line collector
  0701f90 Deduplicate reads and allow cartesian joins in backsplice linear counting
  137aad1 Store per-project linear backsplice counts and recycle them when combining
  6da726c Report progress of linear backsplice counting; split work by chromosome
  9200b9f Count linear fragments on backsplice ends by junction coordinates
  d456c99 Increment version number to 0.2.1.9000
  39d0931 NEWS for 0.2.1
  ed5c103 Increment version number to 0.2.1
  71f549d Keep original sample names when merging sample chunks
  d9e0513 Bump to development version
  ca5be6a Release 0.2.0
  2f457d9 added circRNA host gene annotation to voom object; fixed circRNA lin counts in se object
  90cb1c7 bump to R v4.6.1 and Bioconductor 3.23
  c11fb68 improved and fixed conversion to SummarizedExperiment and DESeq2, edgeR and voom objects
  187ee6b fix error when uneven number of circRNA methods was used among different runs
  ```
- Other branches: `develop` 187ee6b, `master` d456c99, `origin/master` 39d0931, `origin/develop` ca5be6a, `origin/collapse_split_sample` 637077b: all ancestors of `bkslincount` (nothing missing).
- `weekend-2026-12` created at `ba2305e` (NOT checked out; `bkslincount` stays checked out. Phases that change ccp2tools must `git checkout weekend-2026-12` first).

#### Handoff

- No `fair-robustness` branch existed; bundle fetched into `refs/handoff/fair-robustness` (f25d5d3, 14 commits on 7d4c131).
- `claude_handoff/` added to `.git/info/exclude`.

#### Install worktree

- `$SCRATCH/ccp2_install` is a **detached** worktree at `weekend-2026-12` (git refuses to check out the same branch in two worktrees and the branch is checked out in `$CCP2_REPO`). Update it with
  `git -C $SCRATCH/ccp2_install checkout --detach weekend-2026-12`.
- Python 2 virtualenv: `$SCRATCH/ccp2_install/py2.7venv`, created with virtualenv 16.7.12 installed in `$SCRATCH/pytools/venvtool` (system `virtualenv` is broken and python2 has no setuptools; virtualenv >= 20 needs `scandir` built from source, which failed). Command:
  `PYTHONPATH=$SCRATCH/pytools/venvtool python2 -m virtualenv -p /usr/bin/python2.7 py2.7venv`

### 2b. Thursday handoff triage (`refs/handoff/fair-robustness`, 14 commits on 7d4c131)

Key fact: the handoff was built on `7d4c131`, which is still the HEAD of
`dev` and the start commit of `weekend-2026-12`. The user's later work was
in **ccp2tools** only (bkslincount, 5 commits), not in CirComPara2. So **no
handoff change is already present** on the work branch and none conflicts with
later CirComPara2 commits. The bugs were re-checked on the start commit with
the handoff's own tests (copied to `$SCRATCH/handoff_tests/`, not committed):

- `test_introns.sh` on start commit (system bedtools 2.30.0): `FAIL: merged exons have no strand in column 6` -> bug #17 still open. [Verified]
- `dryrun_configs.sh` on start commit (scons-local 3.1.2, python 2.7.18 venv): all 14 configs parse except `empty_methods` (KeyError 'SEGEMEHL', main.py:536), `trimmomatic` (KeyError 'TRIMMOMATIC', trimmomatic.py:69), `typo_method` (exit 0, typo silently accepted). Strand assertions: 7 of 10 FAIL (pe_FR TopHat2/DCC, pe_RF_allPE TopHat2/DCC, se_R rev-comp and `coverage -S`, pe_RF_eq not recognized). Outputs: `$SCRATCH/handoff_tests/dry_start/`. [Verified]

| Commit | Subject | Verdict for phase 01 |
|---|---|---|
| 1070e39 | Expand leading tabs in SConscripts | Still needed (cosmetic, but later patches are on top of it: port first) |
| 254023c | main.py: CIRCRNA_METHODS defaults, validate names | Still needed (empty_methods / typo_method fail on start) |
| c7d3ca5 | collect_circrnas: strand column of merged exons (bug #17) | Still needed, **results-changing** (intron labels) |
| e448103 | Strand handling of circRNA methods; BYPASS=linmap crash | Still needed, **results-changing for stranded data** (7 strand asserts fail on start) |
| fd332aa | `set -o pipefail` in alignment/detection commands | Still needed (no `pipefail` anywhere in src/sconstructs) |
| 2216d29 | fastq_rev_comp.py streaming | Still needed |
| 008f729 | Wrappers pass all args; installer fail-fast; R.utils; .gitignore | Still needed (`circompara` passes only `$1`; `make_circrna_html` `python --version` without `2>&1`; installer uses `scons -i`; .gitignore lists itself and is untracked) |
| d29dbf8 | dry-run + intron tests; Trimmomatic without TRIMMOMATIC var | Still needed (tests not on branch; trimmomatic KeyError reproduced) |
| 640598b | test scripts executable | Still needed (fold into d29dbf8 port) |
| ba48ae8 | python2 shebangs; wrapper without bundled tools dir; pin find_circ | Partly: python2 shebangs and find_circ pin still needed. Wrapper changes were motivated by conda (TRIMMOMATIC/R_LIBS optional, src/utils on PATH): harmless and useful for Docker, port with care, drop the conda rationale. |
| fa198a5 | conda envs, lock files, new Dockerfile | **Superseded** (user dropped conda). Do not port `envs/`. The Dockerfile (micromamba-based) is not usable as is; phase 05 may reuse ideas only (OCI labels, non-root, smoke test). |
| fda666c | CITATION.cff, codemeta.json, CHANGELOG, CI workflow | Needed for phase 04 but **must be rewritten**: CI uses micromamba/conda and a `lockfiles` job; CHANGELOG/codemeta mention conda envs. Port CITATION.cff; adapt the rest. |
| ba91904, f25d5d3 | docs/IMPROVEMENT_PLAN.md | Port as docs, with section 4 (conda) replaced; update after phase 01. |

Related but not in the handoff: branch `times` (time/peak-memory logging per task, 2021) for phase 04.

### 3. IMPROVEMENT_PLAN items vs current code

Because CirComPara2 is unchanged since the handoff base, every item still
applies. Spot checks on the start commit:

- Bugs 1-15 (section 2 of the plan): 1, 2, 3, 12 reproduced by the tests above [Verified]; 5 (no `pipefail` in any SConscript), 7 (`circompara` passes `$1` only), 8 (`python --version |` without `2>&1` in make_circrna_html), 9 (`scons -i` in install_circompara), 15 (.gitignore lists itself) confirmed by reading the code [Verified]. 4, 6, 10, 11, 13, 14 not re-checked [Likely still present: same code].
- D1 (filter per sample then `dcast(fill=0)` in filter_and_cast_circexp.R:36-47): still present [Verified by reading].
- D2 (gene features / gene_name required): not re-checked [Likely].
- D3 (make_indexes.py:81 `cut -f9` = gene names; check_indexes.py:175 `cut -f2` = gene IDs): still present [Verified].
- D4 (restrictive "@license: any use ... approved by Enrico Gaffo" in fasta_len.py:7, QRE_finder.py:13): still present [Verified]. LICENSE has 22 lines (header only) [Verified].
- D5, D6: not re-checked [Likely].
- D7 (samtools 0.1.20 PATH swap for circRNA_finder, circrna_methods.py:415): still present [Verified].
- Section 4 (Docker/conda): conda part obsolete (user dropped conda). Native installer URLs re-tested in step 5 below. The existing image `egaffo/circompara2:dev` (3.87 GB) and `:v0.1.2.1` are present locally; Dockerfile source: check `/sharedfs01/enrico/ccp2_docker` in phase 05.
- Section 5 (FAIR): all gaps still open (no CITATION.cff, codemeta, CHANGELOG, full GPL text, DOI).
- Section 6 (Py3): out of scope this weekend.

### 4. Existing tests

`tests/` is not on the work branch (it comes with the handoff, phase 01). The
handoff copies were run against the start commit (section 2b): test_introns
FAIL, dryrun_configs 3 config failures + 7 strand-assertion failures, as
expected before the fixes. [Verified]
Tools for the tests: `source $SCRATCH/ccp2_install/py2.7venv/bin/activate; export PATH=$SCRATCH/ccp2_install/bin:$PATH`
(bundled scons 3.1.2 + bedtools 2.29.2). To run the handoff copy of
dryrun_configs.sh against another checkout: `REPO=<checkout> bash $SCRATCH/handoff_tests/dryrun_configs.sh <outdir>`.

### 5. Native installation in `$SCRATCH/ccp2_install` [Verified]

`src/utils/bash/install_circompara -j16` inside the py2.7 virtualenv (script:
`$SCRATCH/logs/run_install.sh`, logs `$SCRATCH/logs/install{1..5}.log`).
First run: installer printed exit 0 although 3 steps failed (`scons -i`,
handoff bug 9). Fixes, one commit each on `weekend-2026-12`:

| Commit | Problem (evidence) | Fix |
|---|---|---|
| e55a79b | segemehl: www.bioinf.uni-leipzig.de redirects to legacy.bioinf.uni-leipzig.de, TLS cert does not match host -> wget exit 5 | Galaxy depot copy of the Bioconda source archive + `sha256sum -c`; byte-identical to the user's 2018 archive (sha256 e4336f03...5a7f51) |
| 18d8f12 | FastQC: http URL answers 302 with malformed Location `...babraham.ac.ukprojects/...` -> wget exit 4, empty zip | https URL (HTTP 200) |
| 6060fa7 | CIRCexplorer2: pip pulls latest pybedtools, needs setuptools>=61/Cython>=3 (not on py2.7) -> pip error | pin `pybedtools==0.8.2` (version in the user's working venv), depend on cython |
| 9136b40 | re-run: `scons: *** [bin/CIRCexplorer2] File exists` (with -i, links to failed targets are created dangling) | `SymLink` removes an existing link first (`ln -sf` semantics) |
| a6aafda | re-run after a command change: SCons deletes pip targets, pip says "already satisfied" -> `py2.7venv/bin/CIRCexplorer2` gone, exit 0 (reproduced, then fixed and re-tested) | `env.Precious()` on pip targets |

After the fixes: installer re-runs cleanly (exit 0, no `scons: ***`), and every
tool answers: hisat2 2.1.0, bowtie2 2.4.1, bowtie 1.1.2, bwa 0.7.15, STAR
2.6.1e, segemehl 0.3.4, samtools 1.10 + 0.1.20, bedtools 2.29.2, stringtie
2.1.4, cufflinks 2.2.1, TopHat 2.1.0, FastQC 0.11.9, CIRCexplorer2 2.3.8, DCC
0.4.8, find_circ 1.2 (master.zip, unpinned), CIRI2 2.0.6 (SourceForge works),
gtfToGenePred, GNU parallel 20200922, Trimmomatic 0.39, htseq-count.
R packages in tools/R_libs: optparse 1.9.1, data.table 1.18.6.1, plyr 1.8.9, bedr 1.1.5.

Open installer issues (for phase 01 / 05):
- `R.utils` is NOT installed in tools/R_libs; it is found only because the user's personal library (~/R/x86_64-pc-linux-gnu-library/4.6) is on `.libPaths()`. Same for compiled deps already there (Rcpp, zoo...): the install is not self-contained on this machine (handoff bug 10; matters for Docker). [Verified]
- `install_circompara` still uses `scons -i` (handoff bug 9: errors exit 0). Port in phase 01.
- Python deps drift: pip now installs python-dateutil 3.0.0, pytz 2026.6, requests 2.27.1, urllib3 1.26.20, certifi 2021.10.8, six 1.17.0, tzdata (user's 2021 venv: 2.8.1, 2021.1, 2.25.1, 1.26.4, 2020.12.5, 1.15.0, no tzdata). Imports work; consider a constraints file. [Verified versions; effect Uncertain]
- System prereqs not in README: virtualenv for py2 (here installed in $SCRATCH/pytools/venvtool).

### 6. Baseline runs [Verified]

Pipeline code: `$SCRATCH/ccp2_install` at a6aafda. Its diff from the start commit
7d4c131 is only `src/sconstructs/install_tools.py`, so these runs are the start-commit
pipeline. **`dev` == start commit, so `$SCRATCH/baseline/dev` is a symlink to `start`**
(no separate dev run needed).

How (reusable in later phases):
- `$SCRATCH/bin/run_testdata.sh <CIRCOMPARA_HOME> <outroot> ["VAR = value" ...]`: copies the
  test data to `<outroot>/{annotation,reads,vars.py,pe,se}` (pe = test_circompara/analysis,
  se = analysis_se), adds all 9 methods + CPUS=4 to vars.py, runs the real `circompara`
  wrapper with `-j2` for pe and se in parallel, `/usr/bin/time -v`, log in `<outroot>/<pe|se>/run.log`.
  Env `ONLY=pe|se`, `METHODS=default` (7-method default) or `METHODS=a,b,...`.
- `$SCRATCH/bin/compare_runs.sh <dirA> <dirB>`: file lists, unique circRNAs per method,
  `reliable_circexp.csv` diff, md5 of key tables (strand-aware).
- To compare a later commit: `git -C $SCRATCH/ccp2_install checkout --detach weekend-2026-12`,
  `run_testdata.sh $SCRATCH/ccp2_install $SCRATCH/runs/<name>`, then
  `compare_runs.sh $SCRATCH/baseline/start/pe $SCRATCH/runs/<name>/pe`.

All runs: exit 0, no `scons: ***`, ~1-2 min wall each, peak RSS ~2 GB. CIRI2 downloaded fine (included).

| Run (`$SCRATCH/baseline/...`) | files | unique circRNAs (all methods) | reliable_circexp rows | unique circRNAs per method |
|---|---|---|---|---|
| start/pe (9 methods) | 415 | 205 | 11 | ce2_bwa 18, ce2_segemehl 21, ce2_star 18, ce2_tophat 8, circrna_finder 39, ciri 7, dcc 30, find_circ 19, testrealign 188 |
| start/se (9 methods) | 659 | 199 | 36 | 18, 21, 18, 8, circrna_finder 40, 7, 30, 19, testrealign 181 |
| start_7methods/pe (default methods) | 399 | 36 | 7 | 18, 21, 18, 8, -, 7, 30, 19, - |
| start_7methods/se | 629 | 36 | 19 | 18, 21, 18, 8, -, 7, 30, 19, - |
| start_stranded_RF/pe (`HISAT2_EXTRA_PARAMS = '--rna-strandness RF'`) | 417 | 245 stranded ids (209 ignoring strand) | 15 | 18, 21, 17, 10, 46, 7, 35, 19, 203 |
| start_stranded_R/se (`'--rna-strandness R'`) | 659 | 235 stranded ids (199) | 34 | 18, 21, 18, 8, 44, 7, 35, 19, 187 |

Comparisons:
- **New install vs the user's own 2021 outputs** (`test_circompara/analysis`, untracked, default 7 methods)
  vs `start_7methods/pe`: `reliable_circexp.csv`, `bks.counts.union.csv`, `ccp_bks_linexp.csv`,
  `introns.gtf` byte-identical. Only `circ_to_genes.tsv` differs: 5 intergenic circRNAs now get a
  `CircClust_*` gene name and the trailing chr/start/end columns are gone, both explained by
  later commits (c3b8074 "fix fail of CircClust annotation"; gene_annotation.R:234 commented out).
  => the fresh installation reproduces the user's results. [Verified]
- start/pe (9 methods) vs 7 methods: the 7 shared methods give identical per-method counts;
  reliable_circexp gains 4 rows (more methods -> more circRNAs reach n_methods >= 2) and
  `CFLAR:44327-47980` changes from sample_A=0 to sample_A=2: a live example of **D1** (a count is
  reported only if the circRNA passes the filter *in that sample*).
- Stranded variants vs unstranded: circ ids get a `:+`/`:-` suffix; several junctions are
  reported on **both strands with large counts** (RF pe: CFLAR:29273-33731 `+` 102/62 and `-` 84/62;
  HIPK3:29740-30839 `+` 151/135 and `-` 41/129). Either the test reads are not stranded (likely: the
  dataset is used for both stranded and unstranded examples) or this is the strand-handling bug
  (handoff item 2). Phase 01: re-run these two variants after porting e448103 and compare. [Uncertain]

Reference outputs for later phases: `$SCRATCH/baseline/start/{pe,se}` (9 methods, unstranded),
`$SCRATCH/baseline/start_stranded_RF/pe`, `$SCRATCH/baseline/start_stranded_R/se`.

### 7. Phase 00 summary

- Commits on `weekend-2026-12` (all installer-only, no numeric effect): e55a79b, 18d8f12, 6060fa7, 9136b40, a6aafda (see section 5).
  Dry-run commands of the 14 handoff configurations are identical on start and on a6aafda (diffed). [Verified]
- Commit trailer used: `Co-Authored-By: Claude <noreply@anthropic.com>` (per rules.md).
- Installation: `$SCRATCH/ccp2_install` (detached worktree + `py2.7venv`), works, all tools answer. [Verified]
- Baselines: `$SCRATCH/baseline/{start,dev->start,start_7methods,start_stranded_RF,start_stranded_R}`, all exit 0. [Verified]
- Helpers: `$SCRATCH/bin/run_testdata.sh`, `$SCRATCH/bin/compare_runs.sh`, handoff tests in `$SCRATCH/handoff_tests/` (dryrun_configs.sh there accepts `REPO=`).
- Note: `$CCP2_REPO` (/sharedfs00/enrico/tools/circompara2) is the same directory as /home/enrico/tools/circompara2 (symlink).
  The user's untracked outputs in `test_circompara/analysis/` (2021) are left untouched; do not commit them.

Open problems / hand-over to phase 01:
1. Port the handoff commits as triaged in section 2b (skip fa198a5 conda; adapt fda666c in phase 04).
2. R.utils (and compiled deps) come from the user's personal R library, not tools/R_libs (handoff 008f729 adds R.utils; also consider `.libPaths()` isolation for Docker).
3. Stranded test variants report many junctions on both strands: re-check after porting e448103 (section 6).
4. find_circ still downloaded from unpinned `master.zip` (pin in ba48ae8).
5. Python dependency drift (section 5): consider a pip constraints file with the user's 2021 versions.

## Phase 01_bugs (started 2026-12-12 ~02:15)

### 0. Port of the Thursday handoff [Verified]

All commits triaged "still needed" in phase 00 cherry-picked cleanly (`git cherry-pick -x`, authorship kept) on top of a6aafda:
1070e39, 254023c, c7d3ca5, e448103, fd332aa, 2216d29, 008f729, d29dbf8, 640598b, ba48ae8
(new hashes: `git log --grep 'cherry picked from'`). Skipped: fa198a5 (conda envs/Dockerfile, superseded: user dropped conda),
fda666c (CITATION/codemeta/CHANGELOG/CI: conda-based CI, left to phase 04 which must rewrite it), ba91904/f25d5d3
(IMPROVEMENT_PLAN.md: ported at the end of this phase as an updated doc, not cherry-picked, because section 4 is about conda).
ba48ae8's find_circ pin (8655dca) checked: the pinned zip is byte-identical (`diff -r`) to the `find_circ-master` installed in phase 00.

Tests after the port: `tests/test_introns.sh` OK; `tests/dryrun_configs.sh` 14/14 configs + 10/10 strand assertions OK.
Test runs (`$SCRATCH/runs/p01_port{,_RF,_R}`, all EXIT=0) vs baseline:
- PE and SE unstranded: counts, `reliable_circexp.csv`, `ccp_bks_linexp.csv` identical; only `introns.gtf` and
  `circ_to_genes.tsv` differ: 6 circRNAs lose a spurious `intron` label (e.g. CFLAR:13624-24335 `exon|intron` -> `exon`), bug #17 fix.
- PE RF (default CIRC_MAPPING): identical counts (expected: same commands), only intron labels.
- SE R: reads now reverse complemented: union 235 -> 236 stranded circRNAs, reliable 34 -> 33 rows, several circRNAs change strand.
- **Test reads are not stranded** [Verified]: HISAT2 alignments on HIPK3 (a + strand gene) are 50/50 forward/reverse
  (sample_A 13328/13286, C 13149/13307, D 6213/6114). This explains the junctions reported on both strands in the
  stranded variants (phase 00 open problem 3): not a pipeline bug. The stranded variants only show that commands run.

### 1. Decisions D1-D7

Helpers: `$SCRATCH/bin/run_tests.sh <label>` runs all `tests/test_*.sh` + `dryrun_configs.sh` with the scratch install.
`$SCRATCH/bin/testenv.sh` sets PATH/venv for tests.

**D1 (3548a21, results-changing)** `filter_and_cast_circexp.R`: circRNA selected if it passes MIN_READS/MIN_METHODS in >= 1
sample; then all its union counts are reported (0 only if undetected); every sample of the input keeps a column
(before, a sample without passing circRNAs vanished). Test `tests/test_filter_and_cast.sh` (fails on old code). [Verified]
Before/after on the test data (full runs `runs/p01_port` vs `runs/p01_d2`, and the script re-run on all phase-00 baseline
union tables; same row set, only these cells change):
- PE: `CFLAR:16924-33731` sample_B 0 -> 1; `CFLAR:29273-38303` sample_A 0 -> 1.
- SE: `HIPK3:5638-5722` sample_B(col 2) 0 -> 1; `HIPK3:92482-92542` col 2 0 -> 1.
- 7-method PE: + `CFLAR:44327-47980` sample_A 0 -> 1; 7-method SE: 4 cells; RF PE: 5 cells; R SE: 4 cells.

**D2 (1c85cd3, results-changing: annotation labels only)** new `src/utils/python/gtf_gene_spans.py`: gene spans from `gene`
records, else from transcript/exon records per (gene_id, chr, strand); uniform attributes gene_id/gene_name
(fallback `gene`, gene_id)/gene_biotype (fallback `gene_type`, '.'). Used for `genes.gtf` (new) -> `introns.gtf` and for
`exon_intron_sorted.gtf.gz`; pipefail on those commands. Tests: `tests/test_gene_spans.sh` (Ensembl test GTF, GENCODE-like
and gene-record-free GTFs derived from it give identical genes/exons/introns), `tests/test_introns.sh` updated, dry-run asserts. [Verified]
The test GTF has **no `gene` record for CFLAR and HIPK3** (only 5 small genes have one), so before D2 their introns did not exist.
`circ_to_genes.tsv` simple_gene_region counts (full runs):

| run | exon | intron | intergenic |
|---|---|---|---|
| PE before (p01_port) | 99 | 10 | 96 |
| PE after (p01_d2) | 99 | 65 | 41 |
| SE before | 94 | 10 | 95 |
| SE after | 94 | 64 | 41 |

e.g. `CFLAR:10683-10879` intergenic (CircClust) -> CFLAR intron. Full PE runs with the GENCODE-like GTF and the gene-record-free
GTF (`$SCRATCH/gtf_variants/`, runs `p01_d2_gencode`, `p01_d2_nogene`): `circ_to_genes.tsv` and `gene_to_circ.tsv`
byte-identical to the Ensembl-GTF run. Counts (`bks.counts.union.csv`, `ccp_bks_linexp.csv`) unchanged. [Verified]

**D3 (edb5ec4, no result change on test data)** `make_indexes.py` used gene names, `check_indexes.py` gene IDs for
`.genePred.wgn`; both paired info and genePred rows by position. Both now use the same awk join by transcript ID with gene IDs
(transcript ID if gene ID empty). Test `tests/test_genepred.sh` (runs make_indexes INDEXES=GENEPRED for real; compares the
command with the pipeline dry-run). On the test data the row order matched, so pipeline output is unchanged [Verified for order; full-run check pending].

**D5 (deferred to phase 02)** DCC `LIN_COUNTER=dcc` strand logic lives in `circrna_linear_expression.py`, which this phase
must not touch and phase 02 replaces/decides about. Phase 02: if `LIN_COUNTER=dcc` is kept, mirror the circRNA DCC strand
logic of `circrna_methods.py` (`-ss` for sense SE stream / FR, `-N` unstranded); otherwise nothing to do.

**D6 (fc423b2, no result change for default settings)** With `FIX_READ_HEADER=False` PE mates were `cat`-ed into the SE
stream with identical IDs (samtools fastq -n): reproduced, all 1911 IDs of sample_A duplicated [Verified].
Now `trim_read_header.py -k` appends `\1`/`\2` and keeps the rest of the header; SE samples still plain `cat`.
Runs (PE, FIX_READ_HEADER=False): before the fix, per-method `circular.reads.bed.gz` equal to the default run after removing
the suffix and final tables identical, i.e. the duplicates had no effect on the test data; after the fix, final tables identical
to the default run [Verified]. Tests: `tests/test_trim_read_header.sh`, dry-run configs `pe_nofixheader`, `se_nofixheader`.
Side observation [Verified]: the order of reads in `unmapped_1.fastq.gz` differs between two runs of the same commit
(HISAT2 multithreaded output order), so per-method intermediate files can differ in row order between identical runs:
compare sorted. Relevant for phase 04 (reproducibility).

**D7 (0be4f44, no result change)** circRNA_finder 1.1 calls samtools
only on `Chimeric.out.sam`, which is never produced (`--chimOutType Junctions`); the calls fail harmlessly with both versions.
Full PE+SE runs without the swap (`runs/p01_d7`) vs `runs/p01_d2`: all circRNA_finder files (14 PE, 28 SE) identical after
sorting, all final tables identical [Verified]. Swap and samtools 0.1.20 build removed from the installer; installer dry-run
(with the wrapper's CIRCOMPARA_HOME string) only re-runs the pinned find_circ step [Verified]. Existing installs keep a harmless
`bin/samtools_v0/`.
Note: `scons -n` of the installer must use the same `CIRCOMPARA_HOME` string as `install_circompara`
(`.../src/utils/bash/../../..`), otherwise every step that embeds the path looks out of date.

## Phase 01_bugs: interrupted (note written by phase 02)

Phase 01 stopped at 02:44 on the 5-hour usage limit (runner: 6 attempts, status BLOCKED). Its last
commit is 0be4f44 (D7). It left an **uncommitted** change in `$CCP2_REPO` (CIRCexplorer2+segemehl:
`get_ce2_segemehl_bks_reads.R -s`, match reads by coordinates only for unstranded data). Phase 02 did
not touch it (left in the working tree, never staged); a copy is in
`$WEEKEND_DIR/phase01_uncommitted_ce2_segemehl_strand.patch`. Not tested by phase 02. Also never done by
phase 01: CHANGELOG, docs/IMPROVEMENT_PLAN.md port, final PE/SE re-runs, step 2 review beyond the CE2 fix.

## Phase 02_linbks (started 2026-12-12 05:44)

### 0. State found
- ccp2tools: the user rewrote the counting on Nov 25 - Dec 11 (bkslincount, 9200b9f..ba2305e): no
  more featureCounts. Current `R/bks_linear_counts.R`: `count_bks_linear_one_bam()` reads only the
  1-nt boundary regions with GenomicAlignments, counts per circRNA the **fragments** (distinct read
  names) with an intron (CIGAR N) ending at BED start (base before the circRNA) or starting at end+1;
  optional unspliced blocks crossing a boundary; strand via `strand_specific` 0/1/2 (mate 2 flipped);
  `write_lin_bks_counts()` stored format `bks_lin_frag_counts.csv` that `combine_ccp2_runs()` recycles.
  I used this current implementation (not the featureCounts one the phase prompt describes).
- ccp2tools worktree for this phase: `$SCRATCH/ccp2tools_wt` on branch `weekend-2026-12` (the user's
  checkout `$CCP2TOOLS_REPO` stays on `bkslincount`, untouched).

### 1. Old procedure problems confirmed [Verified]
On `baseline/start/pe`, sample_B, circRNA CFLAR:337-451 (GTF), old count 234 = 132 (start flank, pos 336) + 102 (end flank, 452):
- start flank: 132 alignment records = **78 unspliced + 54 spliced**, only **95 distinct fragments**
  (mates counted twice), and **0** reads with an intron ending at 336: none of the 132 is linear
  splicing into the backsplice acceptor. End flank: 102 records, 77 fragments.
- the two ends are summed, so a fragment covering both flanks counts twice.
- stranded runs: `ccp_bks_linexp.csv` drops the strand from circ_id and sums the two strands
  (`by = .(sample_id, circ_id)`), while `reliable_circexp.csv` has `chr:s-e:+`/`:-` IDs: the two
  tables cannot be joined for stranded data (baseline start_stranded_RF/pe).
- `parallel --pipepart --block -10` runs `bedtools coverage -sorted` on chunks of the flank file: every
  chunk re-reads the whole BAM; `-sorted -g chr_len.genome` relies on the FASTA order matching the BAM
  header (true for the HISAT2 BAMs built by the pipeline, not guaranteed for LINMAPS). [Likely, not reproduced]
- LIN_COUNTER=dcc: strand flags only `-N`/none (D5), and DCC -G also counts flanking coverage.

### 2. Thursday issues in ccp2tools (develop 2a970b5) re-checked on ba2305e [Verified by test]
All four were already fixed by the user's rewrite: strand_specific 0/1/2 (reverse = 2); circ_id regex
anchored at the end (HLA-A*01:01:01:01 works); `count_bks_linear_reads()`/`write_lin_bks_counts()`
take named BAM files; `bks_linear_read_count.R` has no isPE, writes a header, pattern `([._]hisat2)?\.bam$`.
Remaining gaps, fixed in ccp2tools commit **6b0a3bd** (branch weekend-2026-12, not pushed):
- no test: new `tests/test_bks_linear_counts.R` (BAM built by construction: spliced reads at each end,
  unspliced, soft-clipped backsplice read, off-by-one intron, antisense SE read, pair with mates on both
  ends, pair with both mates on one end, secondary alignment, HLA contig; strand_specific 0/1/2,
  count_unspliced, strand-less IDs, stored format, compute_lin_bks_counts on explicit BAMs). Passes; a
  wrong expectation makes it fail (mutation checked).
- CLI: sample names can follow a TAB in the BAM list; `--scheduler` (default "auto" submits SLURM jobs
  whenever `sbatch` is on PATH, as on this machine: wrong inside a pipeline).
Open [Verified]: loading ccp2tools prints 16 "replacing previous import" warnings (car/boot logit,
data.table/GenomicRanges shift, aod/stats generics) and takes ~20 s (heavy Imports). Not changed.

### 3. Decision: install the ccp2tools package [Verified feasible]
Fresh install of all ccp2tools dependencies into an empty library (no user library): 6.5 min, 16 CPUs,
R 4.6.2 / Bioconductor 3.23; package test passes there. So CirComPara2 installs the package (single
source of truth; the stored counts are directly recyclable by combine_ccp2_runs) instead of a port.
- Commit **e4cf43f** (CirComPara2): installer step: `git clone $CCP2TOOLS_GIT`, `checkout $CCP2TOOLS_COMMIT`,
  `install_ccp2tools.R` (BiocManager deps looked up only in tools/R_libs + system libs, fails if the
  package does not load). Defaults: `https://github.com/egaffo/ccp2tools.git` @ `6b0a3bd`.
  **TODO for the user: 6b0a3bd is not on GitHub. Push ccp2tools `weekend-2026-12` (or merge it), then
  update the default `CCP2TOOLS_COMMIT` in `src/sconstructs/install_tools.py` if the hash changes.**
  This weekend: `CCP2TOOLS_GIT=$CCP2TOOLS_REPO` (local clone; contains the commit via the worktree).
- `git` becomes an installer prerequisite (phase 05: Docker image needs git, or pass a tarball).

### 4. Integration in CirComPara2 (commits a906b44, 7d635c0, 29e194e) [Verified]
- a906b44: first real install failed (`there is no package called 'VennDiagram'`: bedr was in tools/R_libs
  but its dependency had come from ~/R in phase 00). `install_ccp2tools.R` now checks recursive deps.
  Re-run: installs ccp2tools + 16 missing deps, exit 0; re-running the installer is a no-op
  (`scons -n`: up to date); changing `CCP2TOOLS_COMMIT` re-runs the ccp2tools step. Installed in
  `$SCRATCH/ccp2_install` with `CCP2TOOLS_GIT=$CCP2TOOLS_REPO`, stamp
  `tools/R_libs/ccp2tools/ccp2tools_commit.txt` = 6b0a3bd + source path.
- 7d635c0 (results-changing, own commit): `circrna_linear_expression.py` writes `bam_files.tsv`
  (BAM<TAB>sample) and runs `ccp_bks_linear_counts.R -c unique_circ_ids.gtf.gz -b bam_files.tsv -s {0,1,2} [-n] -t $CPUS
  -o bks_lin_frag_counts.csv` (thin wrapper of `ccp2tools::write_lin_bks_counts`, scheduler "multicore",
  handles 0 circRNAs). Strand: '' -> 0, F/FR -> 1, R/RF -> 2 (HISAT2 BAMs keep the original read
  orientation; only the circRNA SE stream is reverse complemented, checked in circrna_methods.py).
  `-n` (strand-less IDs, both strands counted) when unstranded or UNSTRANDED_CIRCS=True.
  **PE vs SE per sample: decided not to pass it**: fragments are read names, so a pair counts once and
  SE needs nothing (verified by the constructed BAM: pair with mates on both ends = 1 fragment).
  `ccp_circrna_expression.R` reads the new format and writes `ccp_bks_linexp.csv` =
  sample_id, circ_id, lin.reads (=lin_any), lin_start, lin_end (ccp2tools' legacy reader uses only the
  first three by name). circ_id = BED coords as before, now **with strand for stranded circRNAs**.
  **LIN_COUNTER=dcc: removed with a deprecation warning** (falls back to ccp); unknown values exit 1.
  Reasons: D5 strand flags wrong, DCC -G counts flanking coverage (same flaw), one definition only.
  So D5 needs nothing more.
- Tests: `tests/test_bks_linear_counts.sh` (constructed BAM, 4 library modes, stored format,
  ccp_bks_linexp.csv, empty input; ~2 min because loading ccp2tools takes ~20 s per Rscript);
  dry-run: 3 new configs (pe_RF_unstrcircs, lin_dcc, lin_typo) + 22 assertions. `run_tests.sh p02b`:
  ALL_TESTS_RC=0, dry-run 55 ok.
- Not added: `BYPASS=linmap` without LINMAPS crashes (`circpipe.py:180 None.abspath`), pre-existing,
  out of scope; recorded in IMPROVEMENT_PLAN.

### 5. Full test runs, before vs after [Verified]
Runs (`$SCRATCH/runs/`): unstranded before = `p01_d7` (pipeline identical to a906b44 for these steps),
after = `p02_after/{pe,se}` (7d635c0); stranded before = `p02_before_RF/pe`, `p02_before_R/se` (a906b44),
after = `p02_after_RF/pe`, `p02_after_R/se`. All EXIT=0. Helpers: `$SCRATCH/bin/compare_linexp.py`,
`$SCRATCH/bin/check_linbks.py` (independent re-count with samtools + Python).
- Only `ccp_bks_linexp.csv` changes: `reliable_circexp.csv`, `bks.counts.union.csv`, `circ_to_genes.tsv`,
  `introns.gtf` identical (compare_runs.sh, PE and SE).
- Independent re-count of `bks_lin_frag_counts.csv` from the HISAT2 BAMs: **0 mismatches** for all
  circRNA x sample pairs of PE (2x205), SE (4x199), PE RF (2x245, strand 2), SE R (4x236, strand 2).
  (A first checker version had the strand flip inverted: 51-57 mismatches/sample; with the wrong library
  type the corrected checker still reports 51 mismatches, so the check is strand-sensitive.)

| run | rows | sum lin.reads before -> after | median | nonzero pairs | reliable cells joined to a lin count |
|---|---|---|---|---|---|
| PE | 410 | 159567 -> 19214 | 371.5 -> 0 | 410 -> 70 | 22/22 -> 22/22 |
| SE | 796 | 160545 -> 20724 | 191 -> 0 | 796 -> 124 | 144/144 -> 144/144 |
| PE RF | 418 -> 490 | 98674 -> 15953 | 211.5 -> 0 | 418 -> 111 | **0/30 -> 30/30** |
| SE R | 812 -> 944 | 95943 -> 18060 | 101.5 -> 0 | 812 -> 205 | **0/132 -> 132/132** |

Explanation of the changes:
- every unstranded pair has after <= before; none equal (old counted reads, both mates, unspliced).
- nonzero iff an end is a linear splice site: PE pairs with start and end on annotated exon boundaries
  40/40 nonzero (sum 13908), one end annotated 28/28 nonzero, both ends not annotated 2/342 nonzero
  (sum 2); SE same pattern (4/676). So circRNAs whose ends are not linear splice sites get lin = 0 and
  CLR = circ/(circ+lin) = 1 (e.g. CFLAR:33656-33700 sample_A 613 -> 0; HIPK3:92482-92542 sample_B 508 -> 0).
  Users must treat lin = 0 as "no linear splicing at these sites", not as "no host-gene expression".
- circRNAs on annotated sites: 10-60% lower (CFLAR:29273-33731 A 391 -> 336, CLR 0.21 -> 0.23;
  HIPK3:29740-30839 B 405 -> 259, CLR 0.25 -> 0.34).
- stranded: more rows (one per strand, before both strands were merged into one ID); before, no
  reliable stranded circRNA could be matched to its linear count (ID format mismatch); now all.

### 6. Docs (29e194e)
README (meaning of ccp_bks_linexp.csv, LIN_COUNTER, installer env vars, software table), new
CHANGELOG.md (Unreleased), new docs/IMPROVEMENT_PLAN.md (ported from the handoff, conda section
replaced, D1-D7 outcomes, linear count section, open items). README.html not regenerated.

### 7. Phase 02 summary
- CirComPara2 commits: e4cf43f, a906b44 (installer), 7d635c0 (pipeline, results-changing), 29e194e (docs).
- ccp2tools commit: 6b0a3bd on `weekend-2026-12` (tests + CLI), worktree `$SCRATCH/ccp2tools_wt`
  (holds the branch: `git -C $CCP2TOOLS_REPO worktree remove $SCRATCH/ccp2tools_wt` before checking the
  branch out in the main clone).
- `$SCRATCH/ccp2_install` is at 29e194e with ccp2tools installed; `$SCRATCH/p02/rlib_test` /
  `rlib_dev` are throw-away R libraries.
Open problems / hand-over:
1. **Push ccp2tools weekend-2026-12 and update `CCP2TOOLS_COMMIT` in install_tools.py** (default URL is
   GitHub; 6b0a3bd is not there). Until then installs need `CCP2TOOLS_GIT=<local clone>`.
2. Docker (phase 05): image needs git + Bioconductor build deps; install time ~7 min for ccp2tools deps.
   Pass `CCP2TOOLS_GIT` (or copy a clone into the build context) since the commit is not public.
3. Phase 01 leftovers: uncommitted CE2-segemehl strand change (patch saved), BYPASS=linmap without LINMAPS
   crash, D4 licence.
4. ccp2tools: 16 import-masking warnings and ~20 s load time (heavy Imports) [Verified]; not changed.

## Phase 03_pe_as_se (started 2026-12-12)

### 0. State found
- Branch `weekend-2026-12` at 29e194e (phase 02 last commit). Phase 01's uncommitted CE2-segemehl change is
  still in the working tree (`src/sconstructs/circexplorer2.py`, `src/utils/R/get_ce2_segemehl_bks_reads.R`):
  left alone, never staged by this phase (commits stage explicit paths only).

### 1. Current PE behaviour [Verified by reading the code + one HISAT2 test]
- `trimmomatic.py` PE mode writes `<r1>.fq.P.qtrim.gz`, `<r1>.fq.U.qtrim.gz`, `<r2>.fq.P.qtrim.gz`,
  `<r2>.fq.U.qtrim.gz`, `trimmomatic.log`. `circpipe.py` keeps only the two `P` files (`READS[0][0]`, `[0][2]`):
  a mate whose partner is dropped by trimming (`U` files, "Forward/Reverse Only Surviving" in the log) is
  lost. Without preprocessing both raw files are used.
- HISAT2 (`hisat2.py`) aligns `-1/-2` with fixed `--dta --dta-cufflinks --rg-id S --no-discordant --no-mixed`:
  a pair where only one mate aligns is unaligned as a whole. `circpipe.py` extracts unaligned pairs with
  `samtools fastq -f 12 -F 3328 -n` (both mates unmapped) into `unmapped_{1,2}.fastq.gz`.
- `circrna_methods.py`: single-end stream = (revcomp of mate 1 for RF / mate 2 for FR, names prefixed
  `revcomp_of_`) + `trim_read_header.py -s '\' -f m1 -r m2` (IDs `id\1`, `id\2`). Aligners in
  `CIRC_MAPPING['PE']` (default BWA, segemehl) get the two original files instead.
- `get_circompara_counts.R:83-84` strips `\[12]$` and `^revcomp_of_` from read IDs, so the two mates of a
  fragment count once.
- `collect_read_stats.R` doubles Raw/Clean/Dropped/Linearly unmapped for samples whose HISAT2 log says
  "were paired" (Trimmomatic and HISAT2 report pairs).
- HISAT2 2.1.0 `--un-gz` writes unaligned reads with the full original header (`@r1 1 length=50`), while the
  BAM QNAME is cut at the first white space (`r1`) [Verified: `$SCRATCH/p03/hs`].

### 2. Design decisions (PE_AS_SE = 'True', default False)
- **Preprocessing: one Trimmomatic PE run, then use P + U survivors of each mate** (not Trimmomatic SE per
  mate). Reason: Trimmomatic trims each read of a pair independently anyway (pairing only decides P vs U
  output), so P+U == per-mate survivors, but PE mode keeps the palindrome adapter clipping of ILLUMINACLIP
  (only possible with both mates), costs one run, and keeps the same log format for the read statistics.
- **One single-end FASTQ per sample** (`processings/pe_as_se/<S>.pe_as_se.fq.gz`) built by new
  `pe_as_se_reads.py` from mate 1 (P1, U1) and mate 2 (P2, U2) (or the two raw files without preprocessing).
  Header `@<id> <mate> [original description]`, `<id>` = original ID with a trailing `/1` or `/2` removed.
  Reason: HISAT2 cuts the BAM QNAME at the first space, so in the linear BAM both mates of a fragment have
  the same name and the fragment-level linear counting of ccp2tools (distinct read names, phase 02) merges
  them, with no change to ccp2tools; `--un-gz` keeps the full header, so the mate number survives to the
  circRNA step, where `trim_read_header.py -m` turns `@<id> <mate>` into `@<id>\<mate>` (the existing
  single-end stream format, stripped by `get_circompara_counts.R`).
- **Stranded data: the antisense mate (mate 1 for RF, mate 2 for FR) is reverse complemented while building
  the stream (no `revcomp_of_` prefix, so the IDs of the mates still match)**. All reads are then sense,
  i.e. a forward-stranded single-end library: LIB_STRANDNESS becomes `F` for the whole run, HISAT2 gets
  `--rna-strandness F`, TopHat2 `fr-secondstrand`, DCC `-ss`, find_circ `--stranded --strandpref` (via the
  existing LIB_STRANDNESS logic), linear backsplice counting `-s 1`, StringTie `--rf` -> `--fr` if given.
- HISAT2 runs on the stream as single-end (`-U ... --un-gz`), its unaligned reads go to every circRNA
  method as single-end reads (`CIRC_MAPPING` forced to all-SE for these samples, because the PE aligners
  would otherwise get the file with duplicated IDs).
- FastQC runs on the stream, and its `fastqc_data.txt` feeds the StringTie raw counts (average read length of
  the reads actually aligned, including short unpaired survivors).
- Rejected combinations (clear error): stranded `--rna-strandness F|R` given with PE samples (PE_AS_SE needs
  the paired-end library type FR/RF); stranded library with a mix of single-end and paired-end samples;
  LINMAPS with a stranded library (pre-computed alignments keep the original paired-end orientation, which
  the converted strandness F would misread). Allowed: BYPASS linear, circular, linear+linmap (circRNA methods
  get the stream), LINMAPS with unstranded data.

### 3. Implementation and tests [Verified]
- **b5b639a** (pre-existing bug, own commit): `BYPASS=linear,linmap` without LINMAPS crashed while reading
  the build graph (`'collections.defaultdict' object has no attribute 'abspath'`, reproduced on 29e194e);
  per-sample LINMAPS is now None. Dry-run config `bypass_lin_linmap`. `dryrun_configs.sh` now deletes
  `.sconsign.dblite` from the copied test dirs (the user's untracked 2021 outputs in
  `test_circompara/analysis` made SCons hide ~17 commands, so results depended on the checkout) and writes
  the temp path as `WORK` (outputs of two checkouts can be diffed). Verified on b5b639a alone: 57/57 ok.
- **6dc67e2** PE_AS_SE (see section 2 for the design): `pe_as_se_reads.py`, `trim_read_header.py -m`,
  main.py (option, checks, strandness conversion), circpipe.py, circrna_methods.py (also fixes the
  `all_aligners` set being mutated by `-=`: harmless before, found because PE_AS_SE reuses it),
  collect_read_stats.{py,R}. Tests: `test_pe_as_se_reads.sh` (13 checks), `test_collect_read_stats.sh`
  (4 checks; fails on the old script), 16 dry-run configs + 56 assertions; all tests pass
  (`run_tests.sh`-equivalent: 8 test scripts RC=0, dry-run 129 ok).
- **PE_AS_SE off changes nothing**: sorted dry-run commands of all 22 pre-existing configurations are
  identical between 29e194e-with-new-test-script and 6dc67e2 [Verified, `$SCRATCH/dry/p03_old` vs
  `p03c`, paths normalised]; the only differences come from phase 01's *uncommitted*
  `get_ce2_segemehl_bks_reads.R -s` change in the working tree (not in any commit).
- `tests/make_degraded_reads.py`: deterministic (md5 of read ID): mate 2 truncated to 25 nt (30%), mate 2
  all-N quality 2 (10%), mate 1 truncated to 25 nt (5%). Byte-identical output on re-run [Verified].
  Test set: `$SCRATCH/p03/deg` (A: 42595 pairs, 12851 mate-2 truncated, 4258 lost, 2123 mate-1 truncated).
- Full runs (`$SCRATCH/p03/run_p03.sh`, pipeline 6dc67e2 in `$SCRATCH/ccp2_install`, all 9 methods,
  CPUS=4), all EXIT=0, no `scons: ***`: `runs/p03_intact_{pe,pas,pas_RF}`, `runs/p03_degr_{pe,pas,pas_RF}`
  (degraded: Trimmomatic with the TruSeq3-PE-2 adapters, MINLEN:35). Comparison script
  `$SCRATCH/p03/compare_pas.py`; outputs `$SCRATCH/p03/cmp_{intact,degr}.txt`.

### 4. Results on the test data [Verified]
Final pipeline f53a251/994ca10 (`runs/p03_intact_pas2`, `runs/p03_degr_pas2`, EXIT=0); PE runs
`runs/p03_intact_pe`, `runs/p03_degr_pe` (PE_AS_SE off = same commands as before this phase).
Full tables: `$SCRATCH/p03/cmp_{intact,degr}_final.txt` (and `*_nosc.txt`, `cmp_intact.txt`/`cmp_degr.txt`
for the first version with soft clipping).

**Degraded reads (Trimmomatic MINLEN:35): PE_AS_SE recovers reads and circRNAs**

| | PE | PE_AS_SE |
|---|---|---|
| clean reads A / B (raw 85190 / 37432) | 48444 / 21430 (2 x 24222 pairs) | 65958 / 29062 (= 2x24222 + 16250 fwd-only + 1264 rev-only) |
| linearly mapped A / B | 46196 / 20574 | 64278 / 28103 |
| circRNAs (union of methods) | 117 | 170 (all 117 PE ones included) |
| sum of circRNA fragment counts A / B | 211 / 175 | 306 / 293 |
| reliable circRNAs | 7 | 10 (the 7 + CFLAR:13624-33731, CFLAR:29273-38303, CFLAR:44327-47980) |
| HIPK3:29740-30839 A/B; CFLAR:29273-33731 A/B | 86/75; 55/36 | 131/126; 75/65 |
| linear backsplice fragments A / B | 4122 / 2632 | 8409 / 5617 |
| vs intact-data PE (205 circRNAs, 11 reliable, sums 382/322) | 108 shared, 7 reliable shared | 153 shared, 9 reliable shared |

**Intact reads: PE_AS_SE close to PE**
- circRNAs: PE 205, PE_AS_SE 216, shared 204 (only PE: sample_B HIPK3:9362-31757 with 1 read; 12 extra,
  1 read each). Shared sample x circRNA counts: 207/214 equal, Pearson r 0.9986, sums 703 vs 766.
- reliable: all 11 PE circRNAs + CFLAR:13624-33731 (sample_B 1 -> 4 reads, reaches MIN_READS); count changes:
  HIPK3:29740-30839 151/135 -> 169/157, CFLAR:29273-33731 102/62 -> 105/77, CFLAR:44327-47980 2/3 -> 2/4.
- Why counts are a bit higher: more fragments reach circRNA detection with one mate when the other mate is
  linear and HISAT2 no longer soft clips (reads to circRNA detection A 3822 -> 2285 but they are
  backsplice-enriched), and fewer reads are lost in pairs (linearly mapped A 81368 -> 82905).
- First version (6dc67e2, HISAT2 soft clipping on): 194/205 shared, HIPK3:29740-30839 A 151 -> 110: all 47
  lost fragments had one mate soft clipped 2-5 nt across the backsplice (e.g. 4S46M at 29738) and the other
  mate linear; in PE the outward-facing pair is discordant -> unaligned -> found by CIRI/CE2-TopHat. Fixed by
  `--no-softclip` (f53a251, own commit with the before/after numbers). [Verified by BAM inspection]
- StringTie raw counts higher in PE_AS_SE (sample_B +30%, A +3%), TPM unchanged: sample_B reads are 116+100
  nt (A 50+50), 88.5% of B pairs overlap by 51.7 nt on average -> expected coverage ratio 1.31; StringTie
  counts the mate overlap once for pairs. Documented in README.
- Read statistics checked: merged file = FastQC Total Sequences = HISAT2 input = 2B+F+R from the Trimmomatic
  log (65958 for degraded A; 40472 mate-1 + 25486 mate-2 reads).

**Stranded (RF) runs** (`p03_intact_pas_RF`, `p03_degr_pas_RF`, EXIT=0): commands as designed (mate 1
reverse complemented, HISAT2 `--rna-strandness F`, TopHat2 fr-secondstrand, DCC `-ss`, linear counts `-s 1`,
stranded IDs). Conversion verified in the linear BAM: both mates of a fragment on the same strand in 99.9%
of 41165 fragments (unstranded PE_AS_SE: 0.1%). The test reads are not stranded (phase 01), so stranded
circRNA content cannot be judged on them [Uncertain for real stranded data, Likely correct by construction].

**Run-to-run noise** [Verified]: two runs of the same configuration differ by 1 read in one cell of
`processing_and_mapped_read_counts.csv` (sample_B CIRI mapped reads 328 vs 329); circRNA/linear tables
identical. Cause: multithreaded HISAT2 output order (phase 01 note) -> BWA batches. Phase 04 topic.

### 5. Phase 03 summary
Commits (branch weekend-2026-12): **b5b639a** (BYPASS=linear,linmap crash, pre-existing), **6dc67e2**
(PE_AS_SE), **f53a251** (PE_AS_SE: --no-softclip; changes PE_AS_SE results only), **994ca10** (docs), **dce2e35** (IMPROVEMENT_PLAN open items).
Tests: all 8 test scripts pass, dry-run 135/135 ok (`run_tests.sh p03e`, ALL_TESTS_RC=0).
`$SCRATCH/ccp2_install` is at f53a251 (code identical to 994ca10 except help text/docs).
Scratch helpers: `$SCRATCH/bin/run_testdata.sh` now accepts `READS_DIR`, `META_PE`, `META_SE`;
`$SCRATCH/p03/compare_pas.py`, `$SCRATCH/p03/run_p03*.sh`, degraded reads `$SCRATCH/p03/deg`.
Decisions taken without the user (review on Monday):
1. Trimmomatic PE + P/U survivors rather than per-mate SE trimming (palindrome clipping kept).
2. Mate number in the FASTQ description, same QNAME for both mates in the linear BAM (fragment counting in
   ccp2tools unchanged).
3. Stranded PE_AS_SE = forward-stranded SE library for the whole run; StringTie `--rf` rewritten to `--fr`;
   TopHat2 `--library-type` given explicitly by the user is still respected (as before) - a user value for
   the original RF library would be wrong with PE_AS_SE [open, documented only implicitly].
4. HISAT2 `--no-softclip` by default for PE_AS_SE samples (opt-out with `--sp`).
5. Rejected: stranded + LINMAPS, stranded + mixed SE/PE samples, F/R strandness with PE samples, >2 files.
Open problems:
- Read IDs whose mates differ by something other than a trailing /1 /2 (e.g. fastq-dump `--readids`
  `SRR.1.1`/`SRR.1.2`) are not merged as one fragment in PE_AS_SE (counted twice). Not handled. [Verified by reading]
- With BYPASS=linmap (no PE_AS_SE) the circRNA methods get the *raw* reads even when PREPROCESSOR is set
  (pre-existing, `circpipe.py`), while PE_AS_SE uses the trimmed reads. Not changed.

## Phase 04_fair_provenance (started 2026-12-12 ~07:00)

### 0. State found
- Branch at dce2e35 (phase 03). Phase 01's uncommitted CE2-segemehl change still in the working tree: left alone,
  never staged (commits stage explicit paths).
- No Dockerfile in the repo (phase 05 writes it from /sharedfs01/enrico/ccp2_docker/Dockerfile, which `git clone`s and
  deletes `.git`): so the version must also come from a file/ENV, not only `git describe`.

### 1. Run provenance: commit 5a64078 [Verified]
Design (decided without the user):
- The `circompara` wrapper makes `run_info/<YYYYmmdd_HHMMSS>_<pid>/` (+ `run_info/latest` link) in the project dir and
  passes it to SCons as `CCP2_RUN_INFO_DIR`; main.py writes the parameter/checksum/target files (also when SCons is
  called directly, e.g. by tests: then main.py makes the directory). `CCP2_RUN_INFO=0` or `-h` disables.
- `invocation.tsv` (key<TAB>value, simple to parse from shell) rather than JSON; `parameters.json` is JSON with
  `variables` (every SCons variable as SCons got it: user value or default, *before* main.py's derivations, so it can
  be fed back), `given`, `command_line_variables`, `resolved` (after derivations + LIB_STRANDNESS,
  INPUT_LIB_STRANDNESS, CIRC_MAPPING_PER_SAMPLE, SAMPLES, indexes, ORIGINAL_ANNOTATION), `random_seeds`.
  Reason for two sections: PE_AS_SE rewrites HISAT2_EXTRA_PARAMS (RF -> F); feeding resolved values back would be rejected.
- Log: SCons stdout+stderr merged, terminal unchanged, each log line prefixed by `%(%F %T)T` (bash builtin, no fork);
  SCons runs as `python -u scons` (only SCons unbuffered: PYTHONUNBUFFERED would slow down the Python tools that
  stream FASTQ). Exit status = `PIPESTATUS[0]`. INT/TERM: logger ignores them so the log is complete, the wrapper
  records `interrupted yes` and the end time.
- Tool versions (`src/utils/bash/ccp2_versions`, ~2.5 s, run in background while SCons reads the graph): 31 tools
  (version option; install-dir name for segemehl/haarz/gffread/circRNA_finder; md5 for gtfToGenePred), pip freeze,
  `installed.packages()`, ccp2tools commit stamp, OS.
- Checksums: md5 always for META, vars.py, FASTA, GTF; user-given GenePred/index files md5 if <= 1 GiB, else
  size+mtime; reads size+mtime, md5 with new option `CHECKSUM_READS=True`. md5 cache keyed by path+size+mtime.
- Rebuilt targets: at exit (atexit), walk every SCons File node with a builder under the top dir and record its
  state (executed/up_to_date/failed/not_built) -> `targets.tsv`, `targets_rebuilt.txt`; real builds update
  `run_info/targets_provenance.tsv` (file -> run that last built it) and `run_info/last_build_parameters.json`.
  Resolved parameters differing from the last build -> WARNING + `parameters_changed.tsv`; tool versions differing
  -> WARNING + `tool_versions_changed.diff` (wrapper, end of run).
Tests: `tests/test_run_info.sh` (70 checks, dry runs, ~35 s) passes; mutation (no unicode->str in regenerated
vars.py) makes it fail. All other tests pass; `dryrun_configs.sh` 135 ok and the sorted commands of all 38 configs
identical to phase 03 (`dry/p03e` vs `dry/p04a`).
Real runs (scratch install at 5a64078, PE test data, 9 methods, `runs/p04_run1`, `runs/p04_int`):
- full build: EXIT 0, 1:13 wall (as before), 283 files executed, run_info complete, `git_describe v0.1.2.1-40-g5a64078`;
  key tables identical to phase 03 `runs/p03_intact_pe` (compare_runs.sh: reliable_circexp, counts, linexp,
  circ_to_genes, introns all same) -> no result change.
- re-run unchanged: `0 files rebuilt`. Re-run with `MIN_READS = '3'`: `WARNING: parameters changed ... MIN_READS`,
  `parameters_changed.tsv` = `MIN_READS 2 "3"`, 2 files rebuilt (reliable_circexp.csv, ccp_bks_linexp.csv),
  targets_provenance: 281 files from run 1, 2 from run 3.
- TERM to the process group after 22 s: wrapper exit 2, `interrupted yes`, end time recorded, targets 68 executed /
  25 failed / 190 not_built, log ends with SCons' last lines. Resume: 215 rebuilt, final tables identical to phase 03.

## Phase 04: note written by phase 05

Phase 04 stopped (usage limit; runner gave up after 6 attempts, status BLOCKED) after committing
5a64078, d04d7e3, 485f0b1, c1b6d33, 13754f8. It left README.md and CHANGELOG.md edits **uncommitted**
(reproducibility section, output formats, tests, license, 0.2.0 changelog); phase 05 committed them
unchanged as **fb436b9** (docs only). `docs/FAIR_CHECKLIST.md`, referenced by that CHANGELOG, did not
exist: written by phase 05. Not checked by phase 05: whatever else phase 04's prompt asked and its
determinism runs `runs/p04_det_{a,b,c,d}` (no notes were written for them).

## Phase 05_docker (started 2026-12-12 11:09)

### 0. State found
- No Dockerfile in the repo (the phase prompt said "the new Dockerfile": it did not exist; written from
  scratch using `/sharedfs01/enrico/ccp2_docker/Dockerfile` as reference).
- Phase 01's uncommitted CE2-segemehl change still in the working tree: left alone, never staged
  (all commits stage explicit paths; image build contexts are `git archive HEAD`, so it is not in any image).

### 1. Commits (branch weekend-2026-12)
| Commit | What | Results change? |
|---|---|---|
| fb436b9 | phase 04's uncommitted README/CHANGELOG (see above) | no (docs) |
| 22d1ea5 | installer: `fetch()` = wget + `sha256sum -c` for all 20 downloads (mismatch -> file deleted, step fails); scons-local checked in install_circompara; `python2_constraints.txt` (all pip deps pinned to the tested versions); `CCP2_CRAN_REPO` | no (same versions); existing installs re-download on the next installer run (command signatures changed) |
| ae98d28 | wrapper: `user` in invocation.tsv was split over 2 lines for an unnamed UID (`docker run -u`; coreutils `id -un` prints the number AND fails) | no |
| 650511b | `filter_segemehl.R` dropped the first backsplice record of segemehl's sngl.bed (`grep` + `fread(skip=1)`: grep already removed the track line); empty input crashed | **yes** (see 4) |
| 39bf97b | `circompara2 -h` failed without meta.csv (main.py read META before stopping for help) -> `Return()` after `Help()` | no |
| e3946b8 | `install_R_libs.R` `dependencies = NA` (Suggests like testthat/fs needed libuv and broke the clean Docker build) | no |
| 684087e | Dockerfile, .dockerignore, entry point, `tests/test_docker_entrypoint.sh`, `.github/workflows/docker.yml` | no |
| b4d1d28 | docs: README Docker build/run, FAIR_CHECKLIST, IMPROVEMENT_PLAN s.5, CHANGELOG | no |
| e572a10 | CIRI2 input SAM without `@PG` (path-dependent byte size moved CIRI2's -T chunk borders) | **yes, CIRI2 raw output only** (see 4) |

Tests: all `tests/test_*.sh` + `dryrun_configs.sh` pass (`run_tests.sh p05e`: ALL_TESTS_RC=0, dry-run 140 ok).
New tests: `test_installer_downloads.sh` (fails 5x on the old installer), `test_filter_segemehl.sh` (4 fails on
old code), `test_docker_entrypoint.sh` (Dockerfile invariants + entry point with stubs), `test_run_info.sh`
sections 5b (help) and 6 (unnamed user; fails before ae98d28), dry-run assertion for the CIRI2 `@PG` strip. [Verified]

### 2. Image: design and build [Verified]
- Multi-stage: `runtime-base` (ubuntu:22.04@sha256:b000e69a..., CRAN apt repo with fingerprint check,
  `r-base-core=4.6.2-2.2204.0` held, python2, python3, JRE 11 headless, perl, gawk, pigz, unzip, procps,
  tini, runtime libs incl. libuv1), `ccp2tools-public` (git clone + checkout of the commit pinned in
  install_tools.py), `ccp2tools` (scratch stage; replaced by `--build-context ccp2tools=$CCP2TOOLS_REPO`),
  `build` (r-base-dev, compilers, -dev libs; virtualenv 16.7.12 wheel sha256-checked; install_circompara
  run twice: first with only the installer files copied, so the ~8 min tool layer is cached across code
  changes; then after `COPY .` to link bin/ and write BUILD_INFO with VCS_REF; archives/.o/sources removed),
  final (`COPY --from=build /circompara2`, OCI labels, ENV CCP2_IMAGE_TAG/CCP2_VCS_REF/CCP2_BUILD_DATE/TRIMMOMATIC,
  build-time `ldd` check that fails on missing libraries, ENTRYPOINT `tini -s -g -- ccp2_docker_entrypoint`).
- CRAN packages from the Posit PPM snapshot `__linux__/jammy/2026-12-11` (binaries: needs PPM's documented
  User-Agent, set in Rprofile.site of the build stage only; without it PPM served sources). Bioconductor 3.23
  packages compiled from source (24 packages).
- Build context: `git archive HEAD` into `$SCRATCH/p05/ctx` (`$SCRATCH/p05/make_ctx.sh`), build script
  `$SCRATCH/p05/build.sh` (passes INSTALL_THREADS=16, VCS_REF, BUILD_DATE, IMAGE_TAG, the ccp2tools named context).
- Build failures fixed on the way (logs `$SCRATCH/logs/p05_build{1..7,_final,_final2,_nocache}.log`):
  1. `pkgconf : Breaks: pkg-config` (r-base-dev pulls pkgconf) -> pkgconf; 2. `virtualenv -p` re-exec of a
  zipped wheel ("can't find __main__") -> unzip, no -p; 3. R packages compiled from source and `fs` failed (no
  libuv; Suggests) -> PPM User-Agent + e3946b8; 4. runtime: `fs.so: libuv.so.1 not found` (found by an ldd scan)
  -> libuv1 + build-time ldd check; 5. first test run: `bowtie2-build: /usr/bin/env: 'python3': No such file`
  -> python3 in runtime; 6. Singularity: tini warning "not PID 1" -> `tini -s`.
- Final image `circompara2:weekend-test` = bcbd5f006106, revision e572a10, **2.13 GB** (old 2025-11 image
  4.38 GB; egaffo/circompara2:dev 3.87 GB, :v0.1.2.1 2.85 GB). Layers: /circompara2 1.61 GB (tools 1.4 GB of
  which R_libs 450 MB; py2.7venv 271 MB), apt runtime 449 MB, base 78 MB. Full build from zero: 712 s with
  16 threads; code-only rebuild ~150 s.
- **No-cache rebuild** (`circompara2:weekend-nocache`, 2 h after the first full build): pip freeze, 139 R
  packages, all dpkg versions, ccp2_versions and BUILD_INFO identical to the cached image (412-line manifest
  diff empty); PE test run tables identical. Then removed. [Verified]
- Ubuntu 22.04 vs 20.04: switched to 22.04 (20.04 out of standard support since 2025-04; python2 2.7.18 still
  packaged; R 4.6.2 from CRAN apt; build and all tests pass). 24.04 has no python2. [Verified for 22.04]
- Possible further size savings not done (would mean deleting files of bundled tools): bowtie2 *-debug binaries,
  unused bwa.kit/cufflinks binaries, bedtools/htslib/samtools build trees (~300 MB). [Likely]

### 3. Tests in the container [Verified]
All with `-u $(id -u):$(id -g)` (uid 1000, no passwd entry in the image), `$SCRATCH/p05/run_docker_testdata.sh`
(same layout/vars as `run_testdata.sh`: 9 methods, CPUS=4, -j2). Native = `$SCRATCH/ccp2_install` at the same commit.

| Runs (`$SCRATCH/runs/`) | Result |
|---|---|
| `p05_final2_native` vs `p05_final2_docker` (e572a10), PE and SE | EXIT 0; reliable_circexp, union counts, ccp_bks_linexp, circ_to_genes, introns, read statistics, StringTie tables **identical**; CIRI2 outputs identical except the order of read IDs inside a row (Perl hash order). PE: 206 circRNAs / 11 reliable; SE: 200 / 36 |
| `p05_final2_native_pas` vs `p05_final2_docker_pas` (PE_AS_SE=True) | EXIT 0; all key tables + read stats identical; 217 circRNAs / 12 reliable |
| ownership | no file in the outputs owned by another user; `invocation.tsv` has `user 1000`, `docker_image`, `docker_vcs_ref e572a10`, `build_git_describe e572a10`; every line key<TAB>value |
| tool versions native vs image | identical except java (host 21.0.13 vs image 11.0.33; used by FastQC/Trimmomatic; tables identical) |
| entry point | no vars.py -> exit 2 + message (also without mount); `-h` lists parameters; unknown command -> exit 2; `-u 4321:4321` -> HOME=/tmp/ccp2_home.*; started as root on a user-owned dir -> runs as uid/gid 1000; `CCP2_RUN_AS_ROOT=1` keeps root |
| `docker stop` after 20 s | container stopped in 3 s, `interrupted yes`, exit 2; re-run resumes (exit 0, 203 files rebuilt) |
| Singularity 3.10 (`docker save` + `singularity build ... docker-archive://`; `singularity run --bind $PWD:/data --pwd /data/analysis`) | EXIT 0, runs as the user; tables identical to the Docker run of the same config (`$SCRATCH/p05/siftest`) |

### 4. Two pipeline bugs found by the native-vs-Docker comparison (results-changing, own commits)
**650511b filter_segemehl.R.** First comparison (image at 22d1ea5): PE identical, SE differed by one 1-read testrealign
circRNA in sample_A (native HIPK3:27967-28014, Docker HIPK3:94949-95024). Phase 04's two native runs of the same
commit (`p04_det_c` vs `p04_det_d`) differ in the same way, so it was run-to-run noise: the missing record is always the
first `;B`/`C;` line of the run's sngl.bed (segemehl thread order varies) because `fread(cmd="grep ...", skip=1)` skipped
a real record. Before/after (native, `p05_native` vs `p05_native_fix`): PE union 215 -> 216 rows (+ `sample_A HIPK3
27967 28014 1 testrealign`), 205 -> 206 circRNAs; SE 229 -> 230 rows (+ `sample_A HIPK3 94949 95024`), 199 -> 200;
`reliable_circexp.csv` unchanged; ccp_bks_linexp/circ_to_genes gain the new circRNA's row. After the fix native == Docker.

**e572a10 CIRI2 @PG.** Remaining SE difference: CIRI2 `#junction_reads` 86 (native) vs 85 (Docker) for HIPK3:29741-30839
in sample_B, 65 vs 67 in sample_D, ciri read statistic sample_D 106 vs 107. All native runs (start baseline, p04, p05)
give 86/65, all Docker runs (old and new image) 85/67. Same BWA SAM (except @PG), same perl 5.34, not the locale
(tested C, C.UTF-8, en_US.UTF-8). CIRI2 on the native SAM inside Docker = 86; native CIRI2 on the Docker SAM = 85;
`-T 1` = 83. Cause: CIRI2 -T splits the SAM by bytes; @PG (BWA command line with absolute paths) changes the size and
so the chunk borders, where reads are duplicated (sample_B: 86 listed / 83 unique) or lost (sample_D: read
SRR2923170.8022566 only in the Docker run). Fix: `grep -v '^@PG'`; the stripped SAMs of native and Docker runs are
byte-identical. Before/after (native `p05_final_native` vs `p05_final2_native`): all key tables identical; SE read
statistics ciri column: sample_B 136 -> 135, C 107 -> 106, D 106 -> 107 (now equal to Docker). [Verified]
Open: CIRI2 results still depend on CPUS (`-T`), unlike HISAT2/BWA after phase 04. Options for the maintainer:
`-T 1` (deterministic, slower) or accept. Recorded in IMPROVEMENT_PLAN s.5.

### 5. Old image (2025-11) [Verified]
`docker load` of `circompara2v20251110.tar` (4.38 GB, Ubuntu 20.04, built from GitHub `dev`, no entry point, wrapper
`circompara`), retagged `circompara2:weekend-old20251110` (kept for phase 06; remove with `docker rmi`).
Run with the same data/vars (`$SCRATCH/p05/run_old_image.sh`, `runs/p05_oldimg`): EXIT 0. Versus the native
start-commit baseline (`baseline/start`): reliable_circexp, union counts, ccp_bks_linexp, introns identical;
circ_to_genes differs only in the order of multi-gene strand labels (`-|+` vs `+|-`, 22 PE rows).
Old image vs new image: all differences are documented changes: reliable cells PE `CFLAR:16924-33731` B 0->1,
`CFLAR:29273-38303` A 0->1, SE `HIPK3:5638-5722`/`HIPK3:92482-92542` col 2 0->1 (D1, phase 01); union + HIPK3:27967-28014
(650511b); ccp_bks_linexp (new definition, phase 02); circ_to_genes/introns (D2 + bug #17, phase 01).

### 6. CI and docs
- `.github/workflows/docker.yml`: on `v*` tags and workflow_dispatch; builds with buildx, smoke tests (ccp2_versions,
  no-vars.py error), test data PE+SE with 9 methods as non-root, checks exit status in run_info and no root-owned
  file. YAML parsed OK; **not run on GitHub** (no push). It needs the pinned ccp2tools commit to be public. [Uncertain until run]
- README: build instructions/arguments/pinning, run instructions, test data, Singularity; `docs/FAIR_CHECKLIST.md`
  with the publishing commands (docker push Docker Hub/GHCR, digest, tag, Zenodo, bio.tools) left to the user.

### 7. Notes / open problems
- CPU limit: the final PE_AS_SE runs (8 threads) overlapped with the no-cache build (16 threads) for ~3 min.
- To build with the unpushed ccp2tools commit: `--build-context ccp2tools=$CCP2TOOLS_REPO` (README). The default
  (GitHub) build fails until 6b0a3bd is pushed (FAIR_CHECKLIST step 1).
- Images left: `circompara2:weekend-test` (final, bcbd5f006106), `circompara2:weekend-old20251110`. BuildKit cache kept.
  Scratch: `$SCRATCH/p05/` (scripts, contexts, ccp2_test.sif 1 GB, test dirs), runs in `$SCRATCH/runs/p05_*`.
- Not done: publishing (by design); Ubuntu package pinning (snapshot.ubuntu.com) - documented as not pinned.
- Later docs-only commits: 5342a73 (IMPROVEMENT_PLAN CIRI2 note), 6e2bae3 (CHANGELOG CIRI2 entry). The image
  `circompara2:weekend-test` was built from e572a10; HEAD differs only in docs.
- Phase 05 summary: image builds from the repo (full 12 min / code-only 2.5 min), 2.13 GB vs 4.38 GB, reproducible
  rebuild verified, PE/SE/9 methods/PE_AS_SE as non-root identical to native, Singularity OK, stop/resume OK;
  4 bugs fixed on the way (2 results-changing: 650511b, e572a10); CI job written but not run on GitHub;
  publishing left to the user (docs/FAIR_CHECKLIST.md).

## Phase 06_report (started 2026-12-12 13:32)

### 0. State found
- Branch at 6e2bae3 (phase 05 last commit; 45 commits since 7d4c131). ccp2tools `weekend-2026-12` = 6b0a3bd (1 commit on ba2305e).
- Phase 01's uncommitted CE2-segemehl change still in `$CCP2_REPO` working tree (identical to the saved patch).
- Image `circompara2:weekend-test` (bcbd5f006106) built from e572a10; e572a10..6e2bae3 = docs only (`git diff --stat`), so the image has the final code.

### 1. Final checks [Verified]
- Tests on a clean worktree of 6e2bae3 (`$SCRATCH/p06/testrepo`, `$SCRATCH/p06/run_tests_head.sh`, log `$SCRATCH/logs/p06_tests.log`):
  13/13 `tests/test_*.sh` rc=0; `dryrun_configs.sh` 140 ok, 0 fail. ALL_TESTS_RC=0.
- CI-like environment (system python2 2.7.18, system bedtools 2.30.0, scons-local 3.1.2, R library with only optparse+data.table,
  no venv, no user R library; `$SCRATCH/p06/ci/run_ci_like.sh`): 12/12 tests (ccp2tools test excluded as in tests.yml) rc=0,
  dry-run 140 ok, command lists identical to the venv run.
- Full runs from 6e2bae3 (`$SCRATCH/p06/run_all.sh`, 9 methods, CPUS=4), all EXIT=0, ~75-110 s each, peak RSS ~2 GB:

| run | native (`runs/p06_native*`) | Docker `circompara2:weekend-test`, `-u 1000:1000` (`runs/p06_docker*`) |
|---|---|---|
| PE | 206 circRNAs, 11 reliable | identical key tables + read statistics |
| SE | 200 / 36 | identical |
| PE RF | 246 stranded / 15 | identical |
| SE R | 237 stranded / 33 | identical (union table: one row in a different order, same content) |
| PE_AS_SE | 217 / 12 | identical |
| PE_AS_SE RF | 256 stranded / 16 | identical |

- Determinism: `p05_final2_native` vs `p06_native` (same code, two runs): all 330 PE / 508 SE files identical after sorting rows and
  normalising run paths, except `*_ciri.out` (read-ID order within a row). Key tables byte-identical.
- vs earlier phases: PE_AS_SE identical to phase 05; stranded runs vs phase 02: + HIPK3:27967-28014 (650511b), and in SE R
  HIPK3:29740-30839 sample_B :+ 168 -> 167 (read SRR2923170.8511637 found only by CIRI2 at phase 02: CIRI2 chunk border, e572a10 /
  thread order) and sample_D :- 78 -> 79 (testrealign, 650511b). PE_AS_SE RF 242 -> 256 vs `p03_intact_pas_RF` (run before f53a251 --no-softclip).
- Effect of HISAT2 --reorder + BWA -K on the final tables (`p04_det_a` d04d7e3 vs `p04_det_c` 13754f8): PE identical; SE differs only
  by the segemehl first-record noise later fixed by 650511b. So no result change on the test data [Verified].
- Start (7d4c131) vs final, unstranded: PE reliable cells CFLAR:16924-33731 B 0->1, CFLAR:29273-38303 A 0->1; SE HIPK3:5638-5722 and
  HIPK3:92482-92542 col 2 0->1 (D1); union + `sample_A HIPK3 27967 28014 testrealign` in PE and SE (650511b); ccp_bks_linexp new
  definition; circ_to_genes/introns labels (bug #17, D2).
- `BYPASS=linmap` without LINMAPS (linear not bypassed): still crashes in dry run, `TypeError: list indices must be integers, not str`
  at linear_quantexp.py:114 (b5b639a fixed only `BYPASS=linear,linmap`). Recorded as open, not fixed in this phase.

### 2. Uncommitted CE2-segemehl change (phase 01), evaluated, NOT committed [Verified]
Applied the saved patch to the scratch install only, full runs `runs/p06_ce2seg{,_RF,_R}` (EXIT=0), then reverted the scratch install.
- Unstranded: CIRCexplorer2_segemehl backsplice reads per sample PE 130 -> 206, 159 -> 267; SE 67->107, 82->136, 68->104, 64->107;
  `bks.counts.collected_reads.csv` CE2-segemehl rows PE 289 -> 415, SE 281 -> 454.
- Final tables (reliable_circexp, union counts, linexp, circ_to_genes) identical: the reads were already counted through other methods.
- Stranded RF/R: identical (patch only changes unstranded matching).
- Not committed: no unit test exists for get_ce2_segemehl_bks_reads.R (rule: every behaviour change needs a test). Left in the working tree for the user.

### 3. Review of the branch [Verified]
- 45 CirComPara2 commits 7d4c131..6e2bae3 read: messages match the diffs. Notes for the user: 10 cherry-picked handoff commits have
  author `Enrico Gaffo <noreply@anthropic.com>` (as in the handoff) and `Claude-Session:` trailers; some handoff messages mention conda
  (cd4d84d, a289bd9) - historically accurate. Several messages point to "PROGRESS.md" (not in the repo): the numbers are now in
  docs/WEEKEND_REPORT_2026-12.md.
- No file > 400 kB added (largest: README.md, ccp2_run_info.py); no secrets (only a `$GHCR_TOKEN` placeholder in FAIR_CHECKLIST);
  no debugging leftovers; `claude_handoff/` not tracked (in .git/info/exclude); one internal path in IMPROVEMENT_PLAN
  (`/sharedfs01/enrico/ccp2_docker/Dockerfile`, old recipe reference).
- ccp2tools 6b0a3bd: message accurate, 3 files, test + CLI + NEWS.
- Stale text found and fixed: README "Reproducibility" and the `random_seeds.notes` in parameters.json still said HISAT2 output order
  varies (written before c1b6d33/13754f8).

### 4. Phase 06 commits and outputs
- **8852c60** README Reproducibility + parameters.json random_seeds notes (HISAT2 --reorder / BWA -K; text only;
  test_run_info.sh 70 ok after the change).
- **266ccff** docs/WEEKEND_REPORT_2026-12.md (= $WEEKEND_DIR/REPORT.md), IMPROVEMENT_PLAN (status table, FAIR table,
  BYPASS=linmap row, CE2-segemehl numbers, section 8 "What is left"), CHANGELOG (--reorder/-K entry, Known issues).
- Branch: 47 commits 7d4c131..weekend-2026-12; dev is an ancestor (fast-forward possible). Nothing pushed.
- Worktree $SCRATCH/p06/testrepo removed; $SCRATCH/ccp2_install (detached, 6e2bae3, patch reverted) and $SCRATCH/ccp2tools_wt kept.
- Images kept: circompara2:weekend-test, circompara2:weekend-old20251110 (cleanup listed in the report).
- Open (in report): CE2-segemehl change uncommitted in $CCP2_REPO working tree; BYPASS=linmap without LINMAPS; phase-01 step 2
  review not done; ccp2tools push + pin; CI never run on GitHub; publishing steps.
