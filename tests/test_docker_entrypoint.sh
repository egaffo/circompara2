#!/usr/bin/env bash
## Docker image recipe and entry point, checked without Docker:
## - Dockerfile: base image pinned by digest, version label = VERSION, no
##   clone of a moving branch, the entry point script exists;
## - src/utils/bash/ccp2_docker_entrypoint (run with stub circompara2 and
##   setpriv commands): runs the pipeline for options/PARAM=value, runs other
##   commands, stops with a clear message without vars.py or with a
##   non-writable project directory, gives a writable HOME.
## The image itself is tested by .github/workflows/docker.yml (build + test
## data as non-root). From the repo root: bash tests/test_docker_entrypoint.sh
set -uo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
ep=$repo/src/utils/bash/ccp2_docker_entrypoint
tmp=$(mktemp -d); trap 'chmod -R u+w "$tmp"; rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

## Dockerfile
df=$repo/Dockerfile
grep -qE '^ARG BASE_IMAGE=[^ ]+@sha256:[0-9a-f]{64}$' "$df" \
    && ok "base image pinned by digest" || bad "base image not pinned by digest"
v=$(head -1 "$repo/VERSION")
grep -qx "ARG CCP2_VERSION=$v" "$df" \
    && ok "image version label = VERSION ($v)" || bad "ARG CCP2_VERSION differs from VERSION ($v)"
[ "$(grep -c 'git clone' "$df")" -eq "$(grep -c 'checkout -q "\$commit"' "$df")" ] \
    && ok "every git clone is checked out at a commit" || bad "git clone without checkout of a pinned commit"
grep -q 'ccp2_docker_entrypoint' "$df" && [ -x "$ep" ] \
    && ok "entry point script exists and is executable" || bad "entry point script"
grep -q 'sha256sum -c' "$df" && ok "Dockerfile downloads are checksummed" || bad "no checksum in Dockerfile"

## entry point with stubs
mkdir -p "$tmp/bin" "$tmp/proj" "$tmp/home"
printf '#!/bin/sh\necho "circompara2 called: $*"\n' > "$tmp/bin/circompara2"
printf '#!/bin/sh\necho "mytool called: $*"\n' > "$tmp/bin/mytool"
chmod +x "$tmp/bin/"*
run () { ( cd "$1" && shift && HOME="$tmp/home" PATH="$tmp/bin:$PATH" CCP2_RUN_AS_ROOT=1 bash "$ep" "$@" ) > "$tmp/out" 2>&1; }

run "$tmp/proj" -j4; rc=$?
[ $rc -eq 2 ] && grep -q 'no vars.py' "$tmp/out" \
    && ok "no vars.py: exit 2 with a message" || { bad "no vars.py: rc=$rc"; cat "$tmp/out"; }
run "$tmp/proj" -h; rc=$?
[ $rc -eq 0 ] && grep -qx 'circompara2 called: -h' "$tmp/out" \
    && ok "-h without vars.py runs circompara2 -h" || { bad "-h: rc=$rc"; cat "$tmp/out"; }
run "$tmp/proj" GENOME_FASTA=g.fa META=m.csv; rc=$?
[ $rc -eq 0 ] && grep -qx 'circompara2 called: GENOME_FASTA=g.fa META=m.csv' "$tmp/out" \
    && ok "PARAM=value without vars.py runs the pipeline" || { bad "params: rc=$rc"; cat "$tmp/out"; }
touch "$tmp/proj/vars.py"
run "$tmp/proj"; rc=$?
[ $rc -eq 0 ] && grep -qx 'circompara2 called: ' "$tmp/out" \
    && ok "no arguments: runs circompara2" || { bad "no args: rc=$rc"; cat "$tmp/out"; }
run "$tmp/proj" -j4 MIN_READS=3; rc=$?
[ $rc -eq 0 ] && grep -qx 'circompara2 called: -j4 MIN_READS=3' "$tmp/out" \
    && ok "options and parameters passed to circompara2" || { bad "options: rc=$rc"; cat "$tmp/out"; }
run "$tmp/proj" mytool a b; rc=$?
[ $rc -eq 0 ] && grep -qx 'mytool called: a b' "$tmp/out" \
    && ok "another command of the image is run" || { bad "command: rc=$rc"; cat "$tmp/out"; }
run "$tmp/proj" no_such_command_xyz; rc=$?
[ $rc -eq 2 ] && grep -q 'neither a command' "$tmp/out" \
    && ok "unknown command: exit 2 with a message" || { bad "unknown command: rc=$rc"; cat "$tmp/out"; }
if [ "$(id -u)" != 0 ]; then
    chmod a-w "$tmp/proj"
    run "$tmp/proj" -j4; rc=$?
    chmod u+w "$tmp/proj"
    [ $rc -eq 2 ] && grep -q 'not writable' "$tmp/out" \
        && ok "non-writable project directory: exit 2 with a message" || { bad "non-writable: rc=$rc"; cat "$tmp/out"; }
fi
## HOME not writable -> a new one under /tmp
( cd "$tmp/proj" && HOME=/ PATH="$tmp/bin:$PATH" CCP2_RUN_AS_ROOT=1 bash "$ep" bash -c 'echo "HOME=$HOME"; touch "$HOME/x" && echo writable' ) > "$tmp/out" 2>&1
grep -q '^HOME=/tmp/ccp2_home\.' "$tmp/out" && grep -qx writable "$tmp/out" \
    && ok "HOME=/ replaced by a writable directory" || { bad "HOME"; cat "$tmp/out"; }
## remove only the directory made by this test
h=$(sed -n 's/^HOME=//p' "$tmp/out")
case "$h" in /tmp/ccp2_home.*) rm -f "$h/x"; rmdir "$h" ;; esac

[ $fail -eq 0 ] && echo "test_docker_entrypoint: all passed" || echo "test_docker_entrypoint: FAILED"
exit $fail
