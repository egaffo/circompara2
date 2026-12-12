#!/usr/bin/env bash
## Installer downloads are verified: every archive that install_tools.py
## downloads with wget is checked with sha256sum, a download with a wrong
## checksum makes the step fail and is deleted, and the pip commands use the
## constraints file. Uses a dry run of the installer (scons -n) and a stub
## wget, so no network is needed.
## Optional: CCP2_INSTALL_DIR=<an installation> also checks that the
## recorded checksums match the archives in <installation>/tools.
## Requires scons 3.1.2/python2 on PATH. From the repo root:
##   bash tests/test_installer_downloads.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

## installation in a virtualenv (as in the README and the Dockerfile). Without
## a virtualenv the installer also downloads get-pip.py, which is not
## checksummed: the file is regenerated upstream (it changed in 2026-12).
mkdir -p "$tmp/home" "$tmp/venv/bin"
touch "$tmp/venv/bin/pip2"
cp -r "$repo/src" "$repo/VERSION" "$tmp/home/"
( cd "$tmp/home" && CIRCOMPARA_HOME="$tmp/home" VIRTUAL_ENV="$tmp/venv" \
    scons -n -f src/sconstructs/install_tools.py > "$tmp/dry.log" 2>&1 ) \
    || { echo "FAIL installer dry run"; tail "$tmp/dry.log"; exit 1; }

grep -E 'wget ' "$tmp/dry.log" > "$tmp/wget.txt" || true
n=$(wc -l < "$tmp/wget.txt")
[ "$n" -ge 20 ] && ok "installer dry run lists $n downloads" \
                || bad "installer dry run lists only $n downloads (expected >= 20)"
nochk=$(grep -vc 'sha256sum -c' "$tmp/wget.txt" || true)
[ "$nochk" -eq 0 ] && ok "every download is followed by a SHA-256 check" \
                   || { bad "$nochk downloads without SHA-256 check"; grep -v 'sha256sum -c' "$tmp/wget.txt"; }
## every checksum is a 64-hex string
nbadhash=$(grep -vcE 'echo "[0-9a-f]{64} ' "$tmp/wget.txt" || true)
[ "$nbadhash" -eq 0 ] && ok "checksums are 64-digit hex" || bad "$nbadhash malformed checksums"

## pip installs use the constraints file
npip=$(grep -c '^pip install' "$tmp/dry.log" || true)
npipc=$(grep -c '^pip install -c .*python2_constraints.txt' "$tmp/dry.log" || true)
[ "$npip" -gt 0 ] && [ "$npip" -eq "$npipc" ] \
    && ok "all $npip pip commands use python2_constraints.txt" \
    || bad "pip commands without constraints: $npipc of $npip"
## the constraints agree with the versions requested by the installer
for spec in pysam==0.15.4 biopython==1.76 Cython==0.29.19 HTSeq==0.12.4 pybedtools==0.8.2 circexplorer2==2.3.8; do
    pkg=${spec%%==*}; ver=${spec#*==}
    grep -iq "^$pkg==$ver\$" "$repo/src/sconstructs/python2_constraints.txt" \
        || bad "python2_constraints.txt does not pin $spec"
done

## a download with a wrong checksum fails and leaves no file behind
mkdir -p "$tmp/stub" "$tmp/home/tools"
printf '#!/bin/sh\n## stub: wget -O <file> <url>\necho fake > "$2"\n' > "$tmp/stub/wget"
chmod +x "$tmp/stub/wget"
cmd=$(grep -m1 'CIRI_v2.0.6.zip' "$tmp/wget.txt")
if ( cd "$tmp/home" && PATH="$tmp/stub:$PATH" bash -c "$cmd" ) > "$tmp/fetch.log" 2>&1; then
    bad "download with a wrong checksum did not fail"
else
    ok "download with a wrong checksum fails"
fi
[ ! -e "$tmp/home/tools/CIRI_v2.0.6.zip" ] && ok "corrupted download is deleted" \
    || bad "corrupted download left in tools/"

## optional: checksums match an existing installation's archives
if [ -n "${CCP2_INSTALL_DIR:-}" ]; then
    nchk=0
    while read -r line; do
        h=$(sed -E 's/.*echo "([0-9a-f]{64}) +tools\/([^"]+)".*/\1/' <<< "$line")
        f=$(sed -E 's/.*echo "([0-9a-f]{64}) +tools\/([^"]+)".*/\2/' <<< "$line")
        [ -f "$CCP2_INSTALL_DIR/tools/$f" ] || continue
        nchk=$((nchk + 1))
        echo "$h  $CCP2_INSTALL_DIR/tools/$f" | sha256sum -c --quiet - \
            || bad "checksum of $f differs from $CCP2_INSTALL_DIR/tools/$f"
    done < "$tmp/wget.txt"
    ok "$nchk archives of $CCP2_INSTALL_DIR checked"
fi

[ $fail -eq 0 ] && echo "test_installer_downloads: all passed" || echo "test_installer_downloads: FAILED"
exit $fail
