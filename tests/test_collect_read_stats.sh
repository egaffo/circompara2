#!/usr/bin/env bash
## collect_read_stats.R: read counts for paired-end samples processed as
## paired-end (pairs doubled, only paired survivors) and as single-end reads
## (--pe_as_se: every surviving mate counted once; HISAT2 single-end log).
## Requires Rscript with optparse and data.table (R_LIBS of the installation).
## Run from the repo root: bash tests/test_collect_read_stats.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
crs="Rscript $repo/src/utils/R/collect_read_stats.R"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
check () { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2' expected '$3'"; fail=1; fi; }
## columns Sample, Raw reads, Clean reads, Dropped, Linearly unmapped, Linearly mapped
table () { tail -n +2 "$1/processing_and_mapped_read_counts.csv" | cut -f1-6 | tr '\t' ',' | tr '\n' ' '; }

S=samples/sample_A
trim="$S/processings/preprocess/trimmomatic/trimmomatic.log:Input Read Pairs: 1000 Both Surviving: 700 (70.00%) Forward Only Surviving: 200 (20.00%) Reverse Only Surviving: 50 (5.00%) Dropped: 50 (5.00%)"
H=$S/processings/hisat2_out/sample_A_hisat2.log

## 1. paired-end mode (unchanged behaviour): 700 pairs aligned, 30 unaligned
mkdir "$tmp/pe"
cat > "$tmp/pe/rs.txt" <<EOF
$trim
$H:700 reads; of these:
$H:  700 (100.00%) were paired; of these:
$H:    30 (4.29%) aligned concordantly 0 times
$H:    670 (95.71%) aligned concordantly exactly 1 time
$H:    0 (0.00%) aligned concordantly >1 times
$H:95.71% overall alignment rate
EOF
$crs -o "$tmp/pe" -r "$tmp/pe/rs.txt" -l hisat2 > /dev/null 2>&1
check "PE: pairs doubled, only paired survivors" "$(table "$tmp/pe")" 'sample_A,2000,1400,600,60,1340 '

## 2. PE_AS_SE: 2*700 + 200 + 50 = 1650 reads aligned as single-end, 80 unaligned
mkdir "$tmp/pas"
cat > "$tmp/pas/rs.txt" <<EOF
$trim
$H:1650 reads; of these:
$H:  1650 (100.00%) were unpaired; of these:
$H:    80 (4.85%) aligned 0 times
$H:    1560 (94.55%) aligned exactly 1 time
$H:    10 (0.61%) aligned >1 times
$H:95.15% overall alignment rate
EOF
$crs -o "$tmp/pas" -r "$tmp/pas/rs.txt" -l hisat2 --pe_as_se > /dev/null 2>&1
check "PE_AS_SE: all surviving mates" "$(table "$tmp/pas")" 'sample_A,2000,1650,350,80,1570 '

## 3. PE_AS_SE without preprocessing: two FastQC files per paired-end sample,
## plus a single-end sample (one file)
mkdir "$tmp/pas_noprep"
F=read_statistics/fastqc_stats
cat > "$tmp/pas_noprep/rs.txt" <<EOF
$S/$F/r_1_fastqc/fastqc_data.txt:Total Sequences	1000
$S/$F/r_2_fastqc/fastqc_data.txt:Total Sequences	1000
samples/sample_S/$F/s_fastqc/fastqc_data.txt:Total Sequences	500
$H:2000 reads; of these:
$H:  2000 (100.00%) were unpaired; of these:
$H:    90 (4.50%) aligned 0 times
$H:    1910 (95.50%) aligned exactly 1 time
$H:    0 (0.00%) aligned >1 times
$H:95.50% overall alignment rate
samples/sample_S/processings/hisat2_out/sample_S_hisat2.log:500 reads; of these:
samples/sample_S/processings/hisat2_out/sample_S_hisat2.log:  500 (100.00%) were unpaired; of these:
samples/sample_S/processings/hisat2_out/sample_S_hisat2.log:    5 (1.00%) aligned 0 times
EOF
$crs -o "$tmp/pas_noprep" -r "$tmp/pas_noprep/rs.txt" -l hisat2 --pe_as_se > /dev/null 2>&1
check "PE_AS_SE, no preprocessing: both files summed" "$(table "$tmp/pas_noprep")" \
      'sample_A,2000,2000,0,90,1910 sample_S,500,500,0,5,495 '

## 4. same input without --pe_as_se: the old behaviour (files not summed)
$crs -o "$tmp/pas_noprep" -r "$tmp/pas_noprep/rs.txt" -l hisat2 > /dev/null 2>&1
check "no preprocessing, without --pe_as_se: unchanged" "$(table "$tmp/pas_noprep")" \
      'sample_A,1000,1000,0,90,910 sample_S,500,500,0,5,495 '
exit $fail
