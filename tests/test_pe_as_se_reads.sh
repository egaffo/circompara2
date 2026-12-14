#!/usr/bin/env bash
## PE_AS_SE read stream: pe_as_se_reads.py merges the survivors of both mates
## into one single-end FASTQ whose read names (cut at the first space, as
## HISAT2 does) are the same for the two mates of a fragment; the mate number
## stays in the description, and trim_read_header.py -m turns it into the
## \1 / \2 suffix of the circRNA single-end stream.
## Requires python2. Run from the repo root: bash tests/test_pe_as_se_reads.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
pas="python2 $repo/src/utils/python/pe_as_se_reads.py"
th="python2 $repo/src/utils/python/trim_read_header.py"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0

## mate 1: paired survivors (P) and one unpaired survivor (U); old-style /1 IDs
printf '@r1/1 1:N:0:AC len=4\nAACG\n+\nABCD\n@r2/1\nTTTT\n+\nIIII\n' | gzip -c > "$tmp/m1.P.fq.gz"
printf '@r3/1 desc\nGGGA\n+\nEFGH\n' | gzip -c > "$tmp/m1.U.fq.gz"
## mate 2: paired survivors, unpaired survivor r4 (its mate 1 was dropped), plain file
printf '@r1/2 2:N:0:AC len=4\nCCCA\n+\nJKLM\n@r2/2\nGGGG\n+\nIIII\n' | gzip -c > "$tmp/m2.P.fq.gz"
printf '@r4 x\nACGT\n+\nNOPQ\n' > "$tmp/m2.U.fq"
: | gzip -c > "$tmp/empty.fq.gz"

check () { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2' expected '$3'"; fail=1; fi; }
heads () { awk 'NR % 4 == 1' | tr '\n' '|'; }
seqs  () { awk 'NR % 4 == 2' | tr '\n' ' '; }
quals () { awk 'NR % 4 == 0' | tr '\n' ' '; }

out=$($pas -1 "$tmp/m1.P.fq.gz" "$tmp/m1.U.fq.gz" -2 "$tmp/m2.P.fq.gz" "$tmp/m2.U.fq" "$tmp/empty.fq.gz")
check "headers: ID without /1 /2, mate number, description kept" "$(echo "$out" | heads)" \
      '@r1 1 1:N:0:AC len=4|@r2 1|@r3 1 desc|@r1 2 2:N:0:AC len=4|@r2 2|@r4 2 x|'
check "unstranded: sequences as given" "$(echo "$out" | seqs)" 'AACG TTTT GGGA CCCA GGGG ACGT '
check "BAM-like names (cut at space) equal for the mates of a fragment" \
      "$(echo "$out" | awk 'NR % 4 == 1 {sub(/^@/, ""); print $1}' | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}')" \
      'r1:2 r2:2 r3:1 r4:1 '

out=$($pas --revcomp-mate 1 -1 "$tmp/m1.P.fq.gz" "$tmp/m1.U.fq.gz" -2 "$tmp/m2.P.fq.gz" "$tmp/m2.U.fq")
check "RF: mate 1 reverse complemented, names unchanged" "$(echo "$out" | seqs)" 'CGTT AAAA TCCC CCCA GGGG ACGT '
check "RF: mate 1 qualities reversed" "$(echo "$out" | quals)" 'DCBA IIII HGFE JKLM IIII NOPQ '
check "RF: no revcomp_of_ prefix" "$(echo "$out" | heads)" \
      '@r1 1 1:N:0:AC len=4|@r2 1|@r3 1 desc|@r1 2 2:N:0:AC len=4|@r2 2|@r4 2 x|'

out=$($pas --revcomp-mate 2 -1 "$tmp/m1.P.fq.gz" -2 "$tmp/m2.P.fq.gz" "$tmp/m2.U.fq")
check "FR: mate 2 reverse complemented" "$(echo "$out" | seqs)" 'AACG TTTT TGGG CCCC ACGT '

## mate 2 must not lose a /1-like ending that is not its own mate tag
printf '@a/1\nA\n+\nI\n' > "$tmp/odd2.fq"
check "only the own mate tag is removed" "$($pas -1 "$tmp/empty.fq.gz" -2 "$tmp/odd2.fq" | heads)" '@a/1 2|'

## circRNA stream: trim_read_header.py -m
stream=$($pas -1 "$tmp/m1.P.fq.gz" "$tmp/m1.U.fq.gz" -2 "$tmp/m2.P.fq.gz" "$tmp/m2.U.fq")
check "trim_read_header -m: mate number becomes the suffix" "$(echo "$stream" | $th -m -s '\' -f - | heads)" \
      '@r1\1|@r2\1|@r3\1|@r1\2|@r2\2|@r4\2|'
check "trim_read_header -m -k: description kept, mate token removed" \
      "$(echo "$stream" | $th -m -k -s '\' -f - | heads)" \
      '@r1\1 1:N:0:AC len=4|@r2\1|@r3\1 desc|@r1\2 2:N:0:AC len=4|@r2\2|@r4\2 x|'
check "trim_read_header -m: sequences untouched" "$(echo "$stream" | $th -m -s '\' -f - | seqs)" \
      'AACG TTTT GGGA CCCA GGGG ACGT '

## malformed input must fail (no silent truncation)
printf '@bad\nACGT\n+\nII\n' > "$tmp/bad.fq"
if $pas -1 "$tmp/bad.fq" -2 "$tmp/empty.fq.gz" > /dev/null 2>&1; then
    echo "FAIL malformed FASTQ accepted"; fail=1
else
    echo "ok   malformed FASTQ rejected"
fi
if printf '@r1 x\nA\n+\nI\n' | $th -m -s '\' -f - > /dev/null 2>&1; then
    echo "FAIL trim_read_header -m accepted a header without mate number"; fail=1
else
    echo "ok   trim_read_header -m rejects a header without mate number"
fi
## mate IDs with a .1/.2 suffix (fastq-dump --readids): kept by default (with a
## warning), merged with --strip-mate-id
printf '@SRR9.1.1 a\nAC\n+\nII\n@SRR9.2.1\nGT\n+\nII\n' > "$tmp/rid1.fq"
printf '@SRR9.1.2 b\nCA\n+\nII\n@SRR9.2.2\nTG\n+\nII\n' > "$tmp/rid2.fq"
err=$($pas -1 "$tmp/rid1.fq" -2 "$tmp/rid2.fq" 2>&1 >/dev/null)
check "readids: IDs kept by default" "$($pas -1 "$tmp/rid1.fq" -2 "$tmp/rid2.fq" 2>/dev/null | heads)" \
      '@SRR9.1.1 1 a|@SRR9.2.1 1|@SRR9.1.2 2 b|@SRR9.2.2 2|'
check "readids: warning suggests PE_AS_SE_STRIP_MATE_ID" \
      "$(echo "$err" | grep -c 'warning: .*PE_AS_SE_STRIP_MATE_ID')" '1'
check "readids: --strip-mate-id merges the mates" \
      "$($pas --strip-mate-id -1 "$tmp/rid1.fq" -2 "$tmp/rid2.fq" | heads)" \
      '@SRR9.1 1 a|@SRR9.2 1|@SRR9.1 2 b|@SRR9.2 2|'
printf '@S_7_1\nAC\n+\nII\n' > "$tmp/us1.fq"; printf '@S_7_2\nCA\n+\nII\n' > "$tmp/us2.fq"
check "readids: --strip-mate-id with _1/_2" \
      "$($pas --strip-mate-id -1 "$tmp/us1.fq" -2 "$tmp/us2.fq" | heads)" '@S_7 1|@S_7 2|'
check "Casava IDs: --strip-mate-id changes nothing, no warning" \
      "$($pas --strip-mate-id -1 "$tmp/m1.P.fq.gz" -2 "$tmp/m2.P.fq.gz" 2>&1 | heads)" \
      '@r1 1 1:N:0:AC len=4|@r2 1|@r1 2 2:N:0:AC len=4|@r2 2|'
## plain fastq-dump IDs (SRR.<spot>, same in both mates): stripping would
## merge spot 1 of mate 1 with spot 2 of mate 2, so it is refused
printf '@SRR9.1\nAC\n+\nII\n@SRR9.2\nGT\n+\nII\n' > "$tmp/spot1.fq"
printf '@SRR9.1\nCA\n+\nII\n@SRR9.2\nTG\n+\nII\n' > "$tmp/spot2.fq"
if $pas --strip-mate-id -1 "$tmp/spot1.fq" -2 "$tmp/spot2.fq" > /dev/null 2>&1; then
    echo "FAIL --strip-mate-id accepted spot-numbered IDs"; fail=1
else
    echo "ok   --strip-mate-id refuses spot-numbered IDs"
fi
## as the bundled test reads (first spot not 1 or 2): refused too, from the
## first IDs being equal already
printf '@SRR9.506 506 length=2\nAC\n+\nII\n@SRR9.1\nGT\n+\nII\n' > "$tmp/spot506_1.fq"
printf '@SRR9.506 506 length=2\nCA\n+\nII\n@SRR9.2\nTG\n+\nII\n' > "$tmp/spot506_2.fq"
err=$($pas --strip-mate-id -1 "$tmp/spot506_1.fq" -2 "$tmp/spot506_2.fq" 2>&1 >/dev/null) && rc=0 || rc=$?
check "--strip-mate-id refuses equal mate IDs (SRR.506)" "$rc:$(echo "$err" | grep -c 'already have the same read ID')" '1:1'
check "spot-numbered IDs: no warning by default" \
      "$($pas -1 "$tmp/spot1.fq" -2 "$tmp/spot2.fq" 2>&1 >/dev/null | wc -l | tr -d ' ')" '0'
check "readids: trim_read_header -m after --strip-mate-id" \
      "$($pas --strip-mate-id -1 "$tmp/rid1.fq" -2 "$tmp/rid2.fq" | $th -m -s '\' -f - | heads)" \
      '@SRR9.1\1|@SRR9.2\1|@SRR9.1\2|@SRR9.2\2|'

exit $fail
