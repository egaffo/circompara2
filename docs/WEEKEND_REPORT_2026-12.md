# CirComPara2 weekend run 2026-12: report

Branch `weekend-2026-12` in both repositories; nothing was pushed or merged.

**Status on 2026-12-14** (after this report; nothing pushed yet). Both
`weekend-2026-12` branches were merged by fast-forward and deleted; read the
branch name below as `dev`. The commit hashes in this report are those after
the author of the 10 handoff commits was set to Enrico Gaffo (b0e3328).
Section 5:
- 1: the branch as reported is `7d4c131..266ccff` (47 commits).
- 2: the CIRCexplorer2-segemehl change was committed with a test (4af7a37).
- 3: the scratch worktree was removed; ccp2tools `weekend-2026-12` was
  fast-forwarded into `bkslincount` (6b0a3bd, hash unchanged), not pushed.
  Until it is on GitHub, the installer takes the commit from a local clone
  (`CCP2TOOLS_LOCAL` or `../ccp2tools`, 59bbd5f).
- 4: `dev` and `master` were fast-forwarded to 4af7a37 (the 47 commits plus
  a3c6af3, b0e3328, 59bbd5f, 4e05741, 08af84d, 4af7a37).
- 5: D4 and the full GPL-3.0 text are done (a3c6af3), and the authors'
  ORCIDs; release date, tag, Zenodo DOI and bio.tools are still open.
- 6: `circompara2:dev` was built from 4af7a37 and runs the PE test data;
  the old images were removed; nothing was pushed to a registry.
- 7: the scratch directory was deleted.
- Installer: R packages are installed without the user's personal R library
  (4e05741, 08af84d).

- CirComPara2: 47 commits on top of `7d4c131` (= `dev`; the branch can be
  fast-forwarded onto `dev`).
- ccp2tools: 1 commit (`6b0a3bd`) on top of `ba2305e` (`bkslincount`).

Tags: **[Verified]** = run/tested, **[Likely]**, **[Uncertain]**. The
detailed log with commands and paths is `PROGRESS.md` of the weekend run, now
`docs/WEEKEND_PROGRESS_2026-12.md`. The test runs were in `$SCRATCH/runs/`
(deleted).

## 1. Final state (phase 06, branch head) [Verified]

- **Tests:** all 13 `tests/test_*.sh` pass, and `tests/dryrun_configs.sh`
  gives 140/140 assertions ok, on a clean checkout of the branch.
- **CI-like environment:** the same tests also pass with system python2,
  bedtools 2.30, scons-local and a minimal R library (no virtualenv), and the
  dry-run commands are identical.
- **Full test-data runs:** 9 methods, CPUS=4, exit 0 natively and in the
  Docker image (`circompara2:weekend-test`, run as a non-root user):

  | run | circRNAs (union) | reliable | native vs Docker |
  |---|---|---|---|
  | PE | 206 | 11 | identical tables and read statistics |
  | SE | 200 | 36 | identical |
  | PE stranded RF | 246 (stranded IDs) | 15 | identical |
  | SE stranded R | 237 (stranded IDs) | 33 | identical (1 row in another order) |
  | PE_AS_SE | 217 | 12 | identical |
  | PE_AS_SE RF | 256 (stranded IDs) | 16 | identical |

- **Repeatability:** two native runs of the same code give identical files
  (330 PE / 508 SE) after sorting rows and normalising paths. The only
  exception is the order of read IDs inside CIRI2 rows.
- **Test reads are not stranded:** HISAT2 places them 50/50 on the two
  strands of HIPK3. So the stranded runs show only that the commands work,
  not that the stranded results are biologically right.

## 2. Outcome per task

| Task | Outcome | Evidence |
|---|---|---|
| 1 Bugs | **Partial.** Thursday handoff fixes ported; D1, D2, D3, D6 and D7 resolved (D5 moot); other bugs fixed along the way (5 installer bugs, `BYPASS=linear,linmap` crash, `filter_segemehl.R` first record, CIRI2 `@PG`, `-h` without meta.csv, run_info user line, R Suggests in clean installs). The systematic code review (phase 01 step 2) was **not done**: phase 01 hit the usage limit. | Tests listed in section 1; before/after numbers in section 3 |
| 2 Docker | **Done** (not published). `Dockerfile` in the repo; multi-stage image of 2.13 GB (old image: 4.38 GB). A rebuild without cache gave an identical package manifest. Works as non-root and under Singularity; stop and resume work. CI workflow `docker.yml` written but **never run on GitHub**. | Phase 05 + phase 06 runs |
| 3 FAIR/provenance | **Done, except the manual publishing steps.** Every run writes `run_info/<run>/`: command, log, parameters as given and as resolved, tool versions, checksums, rebuilt targets, warnings when parameters change. Also added: `VERSION`, `CHANGELOG.md`, `CITATION.cff`, `codemeta.json`, `tests.yml`, README sections, `docs/FAIR_CHECKLIST.md`. Still open: DOI, ORCIDs, full GPL text, D4. | `tests/test_run_info.sh` (70 checks); real runs, including an interrupted one and one with a changed parameter |
| 4 linbks | **Done.** Linear counts on the backsplice ends now come from ccp2tools, installed by the installer at the pinned commit `6b0a3bd`. **The push of that commit is still needed.** | Counts on a constructed BAM; independent samtools recount: 0 mismatches in PE, SE, RF and R runs |
| 5 PE-as-SE | **Done.** New option `PE_AS_SE` (default off). With it off, the dry-run commands are identical to before. | Degraded reads: 117 -> 170 circRNAs (all 117 PE ones kept). Intact reads: 204 of the 205 PE circRNAs found, r = 0.9986 |

## 3. Changes that alter numeric results (before -> after on the test data)

Default unstranded settings, all 9 methods. Overall, from the start commit
to the branch head: the union of circRNAs gains one circRNA in PE
(205 -> 206) and one in SE (199 -> 200), and `reliable_circexp.csv` keeps
the same rows (11 PE, 36 SE). The individual commits:

| Commit | Change | Effect on the test data |
|---|---|---|
| 04cafd4 | Introns: strand column of merged exons. `introns.gtf` used to contain whole genes (bug #17, incomplete fix). | `introns.gtf`: intron bp = gene bp (20900) before, 14319 after. 6 circRNAs lose a wrong `intron` label (e.g. CFLAR:13624-24335 `exon\|intron` -> `exon`). Counts unchanged. |
| 405b759 | Strand options of the circRNA methods (FR TopHat2/DCC; SE `R` reads reverse complemented) | Unstranded and PE RF: no change. SE R: 235 -> 236 stranded circRNAs, reliable rows 34 -> 33, several circRNAs change strand. |
| 3548a21 (D1) | `reliable_circexp.csv`: a reliable circRNA keeps its real count in every sample (before: 0 in samples below the threshold) | PE: CFLAR:16924-33731 sample_B 0 -> 1, CFLAR:29273-38303 sample_A 0 -> 1. SE: HIPK3:5638-5722 and HIPK3:92482-92542 sample_B 0 -> 1. Same rows; only these cells change. |
| 1c85cd3 (D2) | Gene spans from transcript/exon records when there is no `gene` record; GENCODE attributes accepted | `circ_to_genes.tsv` labels, PE exon/intron/intergenic 99/10/96 -> 99/65/41, SE 94/10/95 -> 94/64/41 (the test GTF has no `gene` record for CFLAR and HIPK3). Counts unchanged. |
| 7d635c0 | **New definition of `ccp_bks_linexp.csv`:** fragments linearly spliced at a backsplice end (ccp2tools); before, every alignment covering the flanking base, with both ends summed | Sum of lin.reads: PE 159567 -> 19214, SE 160545 -> 20724. Non-zero circRNA x sample pairs: PE 410 -> 70. Stranded runs: linear counts that can be joined to reliable circRNAs went from 0/30 -> 30/30 (RF) and 0/132 -> 132/132 (R). circRNAs whose ends are not splice sites now get lin = 0 (CLR = 1). |
| 650511b | `filter_segemehl.R` dropped the first segemehl backsplice record, a different one in each run | Union: + `sample_A HIPK3:27967-28014` (1 read, testrealign) in PE and SE. Also removes the run-to-run noise. Reliable table unchanged. |
| e572a10 | CIRI2 input without BWA's `@PG` line. CIRI2 `-T` splits its input by size, so the length of the project path moved the chunk borders. | CirComPara2 tables unchanged. SE CIRI2 read statistics: sample_B 136 -> 135, C 107 -> 106, D 106 -> 107. Native and Docker now agree. |
| c1b6d33, 13754f8 | HISAT2 `--reorder`, BWA-MEM `-K` (output independent of thread order and CPUS) | Final tables unchanged (PE identical; SE differed only by the segemehl noise above). BWA results are rebuilt once because `-K` changes the command. |
| 6dc67e2, f53a251 | `PE_AS_SE` (only when enabled) | See task 5; `--no-softclip` raised the intact-data overlap from 194/205 to 204/205 circRNAs |

No result change, checked with full runs: D3 (edb5ec4), D6 (fc423b2),
D7 (0be4f44), run provenance (5a64078), and the installer checksums and
constraints (22d1ea5: same versions).

## 4. Decisions taken without you (how to revert)

1. **Handoff port:** cherry-picked 10 handoff commits and skipped the conda
   ones (fa198a5; fda666c was rewritten as 485f0b1).
2. **D1:** a circRNA is reliable if it passes MIN_READS/MIN_METHODS in at
   least one sample (as the option help says); revert 3548a21.
3. **D2:** gene spans fall back to transcript/exon records; `gene_name`
   falls back to `gene`, then to `gene_id`. **D3:** gene IDs, not names, in
   both `.genePred.wgn` builders.
4. **D7:** samtools 0.1.20 removed from the installer (circRNA_finder
   output identical).
5. **Linear counts:**
   - Used your current ccp2tools implementation (bkslincount), installed as
     a package (single source of truth) rather than ported. This makes `git`
     an installer prerequisite.
   - `LIN_COUNTER=dcc` is deprecated (warning, then ccp is used).
   - `lin.reads` = fragments at either end; new `lin_start` and `lin_end`
     columns; the strand is kept in `circ_id` for stranded data.
   - Revert: 7d635c0 (+ e4cf43f and a906b44 for the installer).
6. **PE_AS_SE:**
   - One Trimmomatic PE run, then the paired and unpaired survivors of each
     mate (palindrome clipping is kept).
   - Both mates have the same QNAME in the BAM, and the mate number is in
     the FASTQ description, so ccp2tools still counts fragments.
   - Stranded RF/FR data are converted to a forward-stranded SE library for
     the whole run.
   - HISAT2 runs with `--no-softclip` unless `--sp` is given.
   - These combinations are rejected: stranded data with LINMAPS, stranded
     data mixing SE and PE samples, F/R strandness with PE samples.
   - A user `--library-type` in `TOPHAT_PARAMS` is kept as given (wrong for
     converted reads).
7. **run_info:**
   - `invocation.tsv` uses key<TAB>value; `parameters.json` has both the
     given and the resolved parameters.
   - Read files are checksummed only with `CHECKSUM_READS=True`; index files
     over 1 GiB get size and mtime only.
   - `CCP2_RUN_INFO=0` disables it.
   - The release number is set to **0.2.0** (`VERSION`, CHANGELOG,
     CITATION, codemeta).
8. **Reproducibility:**
   - HISAT2 `--reorder` is outside the SCons command signature, so it
     causes no rebuild.
   - BWA `-K 100000000` is inside it, so existing BWA results are rebuilt
     once.
   - CIRI2 `-T` is left as is: results depend on CPUS (alternative: `-T 1`).
9. **Docker:**
   - Base is Ubuntu 22.04 (20.04 is out of support; 24.04 has no python2),
     pinned by digest.
   - CRAN packages come from the Posit PPM snapshot of 2026-12-11.
   - R packages are installed with `dependencies = NA` (hard dependencies
     only).
   - python3 is in the runtime (bowtie2-build needs it); tini is used.
   - Started as root, the entry point switches to the owner of the project
     directory (`CCP2_RUN_AS_ROOT=1` keeps root).
   - Ubuntu and Bioconductor packages are not pinned.
10. **Installer:**
    - SHA-256 of every download; pip constraints with the tested versions.
    - The installer stops at the first failing step (`-i` restores the old
      behaviour).
    - Existing installs re-download once on the next installer run.
11. **Phase 06:**
    - The CIRCexplorer2-segemehl change is **not committed** (no test). See
      section 6.
    - `BYPASS=linmap` without `LINMAPS` is left as an open item.

## 5. What you need to do

1. **Review in this order.** Start with the results-changing commits in
   section 3 (7d635c0 first), then the decisions in section 4, then the rest
   (`git log --stat 7d4c131..266ccff`). The before/after numbers for
   the commit messages that mention "PROGRESS.md" are in section 3 of this
   report.
2. **Working tree.** `$CCP2_REPO` still has phase 01's **uncommitted**
   change: `src/sconstructs/circexplorer2.py` and
   `src/utils/R/get_ce2_segemehl_bks_reads.R`. A copy is
   `phase01_uncommitted_ce2_segemehl_strand.patch` in the weekend control
   directory. Commit it (after adding a test) or discard it with
   `git checkout -- <the two files>`. The 2021 outputs under
   `test_circompara/analysis/` are yours and were left untracked.
3. **ccp2tools.**
   - Remove the scratch worktree that holds the branch:
     `git -C /sharedfs01/enrico/ccp2tools worktree remove $SCRATCH/ccp2tools_wt`.
   - Review `weekend-2026-12` (6b0a3bd, a child of `bkslincount`), merge it
     (a fast-forward keeps the hash) and push.
   - If the hash changes, update `CCP2TOOLS_COMMIT` in
     `src/sconstructs/install_tools.py` (line 372-373). Until the push, the
     default installer, the Docker build and the CI ccp2tools/docker jobs
     fail. Workarounds: `CCP2TOOLS_GIT=<local clone>`, or
     `--build-context ccp2tools=<clone>` for Docker.
4. **Merge.** `dev` is an ancestor of the branch:
   `git checkout dev && git merge --ff-only weekend-2026-12`, then merge to
   `master` as usual. Push, and check that the `tests` workflow passes on
   GitHub (it has never run). The 10 cherry-picked handoff commits have
   author e-mail `noreply@anthropic.com`; amend them before pushing if you
   mind.
5. **Release** (`docs/FAIR_CHECKLIST.md`):
   - Decide D4 (restrictive notes in `fasta_len.py` and `QRE_finder.py`)
     and add the full GPL-3.0 text.
   - Add ORCIDs and the release date to `CITATION.cff` and `codemeta.json`.
   - Tag `v0.2.0` and connect Zenodo for the DOI. Update bio.tools.
6. **Docker.**
   - Build from the tag (or retag the tested `circompara2:weekend-test`,
     built from e572a10 = same code as the branch head).
   - Run the test data, then `docker push` to Docker Hub/GHCR and record
     the digest (commands in the checklist).
   - Run the `docker` workflow once.
   - Clean up: `docker rmi circompara2:weekend-old20251110` (the old image,
     loaded for comparison) and `circompara2:weekend-test` when no longer
     needed.
7. **Scratch.** `$SCRATCH` holds 136 GB, 117 GB of which are test runs.
   The scratch install `$SCRATCH/ccp2_install` is a detached worktree of
   CirComPara2. Remove it with
   `git -C $CCP2_REPO worktree remove --force $SCRATCH/ccp2_install`
   before deleting `$SCRATCH`.
8. **README.html** was not regenerated from README.md.

### Open questions

- Is the new meaning of `ccp_bks_linexp.csv` what you want for the CLR?
  circRNAs whose ends are not splice sites get lin = 0.
- Should CIRI2 run with `-T 1` so its results do not depend on CPUS?
- PE_AS_SE: mate IDs such as `SRR.1.1`/`SRR.1.2` (fastq-dump `--readids`)
  are not merged into one fragment. Should they be?
- ccp2tools takes ~20 s to load and prints 16 "replacing previous import"
  warnings. Should its Imports be trimmed?

## 6. Phase 06 checks

- **CIRCexplorer2-segemehl change (uncommitted, phase 01)** [Verified].
  The patch was applied to the scratch install only.
  - On unstranded data, CIRCexplorer2-segemehl keeps 44-68% more
    backsplice reads: per-sample read files PE 130 -> 206 and 159 -> 267;
    collected read assignments PE 289 -> 415, SE 281 -> 454.
  - Final tables are unchanged (other methods already count these reads).
  - Stranded RF/R runs are unchanged.
  - Recommendation: add a small test for `get_ce2_segemehl_bks_reads.R`,
    then commit it on its own.
- **`BYPASS=linmap` without `LINMAPS`** (linear part not bypassed) still
  crashes the dry run: `TypeError` at `linear_quantexp.py:114`. b5b639a
  fixed only `BYPASS=linear,linmap`.
- **Docs fixed in this phase:**
  - 8852c60: README and `parameters.json` notes still said that the HISAT2
    output order varies.
  - IMPROVEMENT_PLAN: status table, FAIR table and what is left (section 8).
  - CHANGELOG: `--reorder`/`-K` and known issues.
- **Commit review:** messages match the diffs. No large files (the biggest
  addition is README.md), no secrets, no debugging leftovers, and
  `claude_handoff/` is not tracked. IMPROVEMENT_PLAN contains one internal
  path (`/sharedfs01/enrico/ccp2_docker/Dockerfile`, reference to the old
  recipe).

## 7. Phases that ended PARTIAL/BLOCKED

- **01_bugs: BLOCKED.** The usage limit hit at 02:44 after D7, and the
  runner gave up after 6 attempts.
  - Done later by other phases: CHANGELOG and IMPROVEMENT_PLAN (phase 02),
    final PE/SE re-runs (phase 06).
  - Never done: step 2, the systematic review for further bugs. Some bugs
    were found by later phases anyway (`BYPASS=linear,linmap`,
    `filter_segemehl.R`, CIRI2 `@PG`, `-h`).
  - Left uncommitted: the CE2-segemehl change (section 6).
- **04_fair_provenance: BLOCKED.** The usage limit hit after 5 commits
  (5a64078, d04d7e3, 485f0b1, c1b6d33, 13754f8).
  - Phase 05 committed its uncommitted README/CHANGELOG edits unchanged
    (fb436b9) and wrote `docs/FAIR_CHECKLIST.md` as a release checklist.
  - The indicator-by-indicator table is IMPROVEMENT_PLAN section 6 (updated
    in phase 06).
  - Phase 04 left no notes on its determinism runs (`p04_det_*`); phase 06
    analysed them (section 3).
- All other phases: DONE.
