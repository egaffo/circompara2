#!/usr/bin/env bash
## trim_read_header.py: mates get distinct IDs in the single-end stream,
## with (default) or without (-k, FIX_READ_HEADER=False) header trimming (D6).
## Requires python2. Run from the repo root: bash tests/test_trim_read_header.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
th="python2 $repo/src/utils/python/trim_read_header.py"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
printf '@r1 1:N:0:AC len=4\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n' | gzip -c > "$tmp/m1.fq.gz"
printf '@r1 2:N:0:AC len=4\nGGGG\n+\nIIII\n@r2\nCCCC\n+\nIIII\n' | gzip -c > "$tmp/m2.fq.gz"

check () { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2' expected '$3'"; fail=1; fi; }
heads () { awk 'NR % 4 == 1' | tr '\n' ' '; }

check "trim (FIX_READ_HEADER=True)" "$($th -s '\' -f "$tmp/m1.fq.gz" -r "$tmp/m2.fq.gz" | heads)" \
      '@r1\1 @r2\1 @r1\2 @r2\2 '
check "keep header (FIX_READ_HEADER=False)" "$($th -k -s '\' -f "$tmp/m1.fq.gz" -r "$tmp/m2.fq.gz" | heads)" \
      '@r1\1 1:N:0:AC len=4 @r2\1 @r1\2 2:N:0:AC len=4 @r2\2 '
check "sequences in mate order" "$($th -k -s '\' -f "$tmp/m1.fq.gz" -r "$tmp/m2.fq.gz" | awk 'NR % 4 == 2' | tr '\n' ' ')" \
      'ACGT TTTT GGGG CCCC '
check "single file, no suffix" "$($th -s '\' -f "$tmp/m1.fq.gz" | heads)" '@r1\ @r2\ '
exit $fail
