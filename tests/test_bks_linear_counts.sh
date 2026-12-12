#!/usr/bin/env bash
## Linear fragments on the backsplice ends (ccp_bks_linear_counts.R, which
## calls the ccp2tools package) and their import into ccp_bks_linexp.csv
## (ccp_circrna_expression.R), on a BAM whose counts are known by
## construction. Requires samtools, Rscript and the ccp2tools R package (as
## installed by install_circompara) on R_LIBS. Usage, from the repo root:
##   bash tests/test_bks_linear_counts.sh
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
export PATH="$repo/src/utils/R:$PATH"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
fail=0

hla='HLA-A*01:01:01:01'
seq=$(printf 'A%.0s' $(seq 100)); qual=$(printf 'I%.0s' $(seq 100))
rec () { printf '%s\t%s\t%s\t%s\t60\t%s\t%s\t%s\t0\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "${6:-*}" "${7:-0}" "$seq" "$qual"; }
{
    printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:5000\n@SQ\tSN:%s\tLN:3000\n' "$hla"
    ## intron 501-1000 ends on the base before the circRNA chr1:1001-2000
    rec a_start_fwd 0   chr1 451  50M500N50M
    ## intron 2001-2500 starts on the base after the circRNA end
    rec b_end_fwd   0   chr1 1951 50M500N50M
    rec c_unspliced 0   chr1 951  100M          # unspliced across the start
    rec d_softclip  0   chr1 1001 30S70M        # backsplice read
    rec e_offbyone  0   chr1 451  50M501N50M    # intron ends inside
    rec f_start_rev 16  chr1 451  50M500N50M    # reverse strand
    rec g_pair      99  chr1 451  50M500N50M = 1951   # mates on both ends
    rec g_pair      147 chr1 1951 50M500N50M = 451
    rec h_pair      99  chr1 461  40M500N60M = 471    # both mates, same end
    rec h_pair      147 chr1 471  30M500N70M = 461
    rec i_secondary 256 chr1 451  50M500N50M
    rec k_hla       0   "$hla" 301 50M150N50M   # intron 351-500
} > reads.sam
samtools sort -o smp_hisat2.bam reads.sam 2> /dev/null
samtools index smp_hisat2.bam
printf '%s\tsampleX\n' "$work/smp_hisat2.bam" > bam_files.tsv

## CirComPara2 unique_circ_ids.gtf.gz (GTF coordinates)
{
    printf 'chr1\t.\t.\t1001\t2000\t.\t+\t.\tgene_id "chr1:1001-2000:+";\n'
    printf 'chr1\t.\t.\t1001\t2000\t.\t-\t.\tgene_id "chr1:1001-2000:-";\n'
    printf 'chr1\t.\t.\t1001\t3000\t.\t+\t.\tgene_id "chr1:1001-3000:+";\n'
    printf '%s\t.\t.\t501\t800\t.\t+\t.\tgene_id "%s:501-800:+";\n' "$hla" "$hla"
} | gzip -c > unique_circ_ids.gtf.gz

## expected "circ_id,lin_any" lines (BED IDs) for each library type
check () {
    local label=$1 opts=$2 expected=$3
    ccp_bks_linear_counts.R -c unique_circ_ids.gtf.gz -b bam_files.tsv $opts \
        -t 1 -o "$label.csv" > "$label.log" 2>&1 || { echo "FAIL $label: exit $?"; tail "$label.log"; fail=1; return; }
    local got
    got=$(awk -F, 'NR > 1 { print $2 "," $5 }' "$label.csv")
    if [ "$got" == "$expected" ]; then echo "ok   $label"; else
        echo "FAIL $label"; echo "got:"; echo "$got"; echo "expected:"; echo "$expected"; fail=1; fi
}
## unstranded: a, f, g, h at the start, b, g at the end; strands merged
check unstranded '-s 0 -n' "chr1:1000-2000,5
chr1:1000-3000,4
$hla:500-800,1"
## FR / F: read 1 (or the single read) on the circRNA strand
check forward '-s 1' "chr1:1000-2000:+,4
chr1:1000-2000:-,1
chr1:1000-3000:+,3
$hla:500-800:+,1"
## RF / R (dUTP): read 1 antisense
check reverse '-s 2' "chr1:1000-2000:+,1
chr1:1000-2000:-,4
chr1:1000-3000:+,1
$hla:500-800:+,0"
## stranded library with UNSTRANDED_CIRCS: both strands counted
check reverse_unstrcircs '-s 2 -n' "chr1:1000-2000,5
chr1:1000-3000,4
$hla:500-800,1"
## sample name from the BAM list, header and settings stored
if head -1 reverse.csv | grep -q '^sample_id,circ_id,lin_start,lin_end,lin_any,method,strand_specific,count_unspliced$' &&
   awk -F, 'NR > 1 && ($1 != "sampleX" || $7 != 2) { bad = 1 } END { exit bad }' reverse.csv; then
    echo "ok   stored format"; else echo "FAIL stored format"; head -3 reverse.csv; fail=1; fi

## ccp_bks_linexp.csv from a list of count files
echo "$work/reverse.csv" > bks_lin_frag_counts.csv.list.txt
ccp_circrna_expression.R -l bks_lin_frag_counts.csv.list.txt -o out > xpr.log 2>&1 ||
    { echo "FAIL ccp_circrna_expression.R"; tail xpr.log; fail=1; }
expected="sample_id,circ_id,lin.reads,lin_start,lin_end
sampleX,chr1:1000-2000:+,1,1,0
sampleX,chr1:1000-2000:-,4,3,2
sampleX,chr1:1000-3000:+,1,1,0
sampleX,$hla:500-800:+,0,0,0"
if [ "$(cat out/ccp_bks_linexp.csv)" == "$expected" ]; then echo "ok   ccp_bks_linexp.csv"; else
    echo "FAIL ccp_bks_linexp.csv"; cat out/ccp_bks_linexp.csv; fail=1; fi

## no circRNA: header only, no error
: | gzip -c > empty.gtf.gz
if ccp_bks_linear_counts.R -c empty.gtf.gz -b bam_files.tsv -o empty.csv > empty.log 2>&1 &&
   [ "$(wc -l < empty.csv)" -eq 1 ]; then echo "ok   no circRNAs"; else echo "FAIL no circRNAs"; cat empty.log; fail=1; fi

exit $fail
