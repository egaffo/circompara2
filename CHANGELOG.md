# Changelog

All notable changes to CirComPara2 are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Changed
- **Linear counts on the backsplice ends (`ccp_bks_linexp.csv`, used for
  the circular-to-linear ratio) have a new definition.** For each circRNA and
  sample, CirComPara2 now counts the *fragments* that are *linearly spliced*
  at a backsplice end: a read has an intron (CIGAR `N`) that ends on the base
  just before the circRNA start, or starts on the base just after the
  circRNA end. Mates of a pair count once; unspliced reads, soft-clipped
  backsplice reads and circRNA-internal reads are not counted. With stranded
  libraries only fragments from the circRNA strand are counted (forward for
  `F`/`FR`, reverse for `R`/`RF`). The counting is done by the
  [ccp2tools](https://github.com/egaffo/ccp2tools) R package
  (`write_lin_bks_counts()`), which the installer now installs at a pinned
  commit (`CCP2TOOLS_GIT`, `CCP2TOOLS_COMMIT` to change it).
  Before, every alignment record overlapping the base flanking either end was
  counted (`bedtools coverage`), spliced or not, so pre-mRNA/intronic reads
  and both mates of a pair were counted, and the two ends were summed.
  Counts are therefore lower and mean a different thing: compare ratios only
  between runs of the same version.
- `ccp_bks_linexp.csv`: `circ_id` keeps the strand (`chr:start-end:strand`)
  when circRNAs are stranded, as in `reliable_circexp.csv` (before, the strand
  was dropped and the counts of the two strands were summed); new columns
  `lin_start` and `lin_end` (fragments at each end), `lin.reads` is the
  number of fragments at either end. New file
  `circular_expression/circrna_linexp/bks_lin_frag_counts.csv`, which
  `ccp2tools::combine_ccp2_runs()` reuses when combining projects.
- `LIN_COUNTER=dcc` is deprecated: a warning is printed and the ccp method is
  used. Unknown `LIN_COUNTER` values are rejected.

### Fixed
- Read filtering/annotation fixes of the 2026-12 maintenance (see
  `docs/IMPROVEMENT_PLAN.md`): intron annotation (bug #17), strand handling
  of circRNA methods for stranded libraries, `filter_and_cast_circexp.R`
  real counts of reliable circRNAs in all samples, host-gene annotation
  without `gene` records and with GENCODE attributes, genePred gene IDs,
  distinct mate IDs with `FIX_READ_HEADER=False`, `set -o pipefail` in
  command pipes, installer fail-fast and download fixes.

- `BYPASS=linear,linmap` without `LINMAPS` crashed while reading the build
  graph (`'collections.defaultdict' object has no attribute 'abspath'`): a
  sample without pre-computed alignments got the LINMAPS dict of all the
  samples.

### Removed
- The bedtools/GNU parallel linear counting (`sorted_sn_circ.gtf`,
  `chr_len.genome`, `<sample>_bks_linear_counts.tab`, `bks_linear_counts.tab`)
  and the DCC linear counting (`LinearCount`).
- samtools 0.1.20 and the PATH swap for circRNA_finder.

### Added
- Tests: `tests/test_bks_linear_counts.sh` (linear counts on a BAM built
  with known counts), dry-run assertions for the linear counting commands.
