#!/usr/bin/env bash
## Source of the ccp2tools R package in the installer (install_tools.py):
## CCP2TOOLS_GIT, if set, is the only source; otherwise GitHub, then
## CCP2TOOLS_LOCAL, then <CIRCOMPARA_HOME>/../ccp2tools, the first that has
## CCP2TOOLS_COMMIT. Builds only the ccp2tools target with stub R scripts and
## local git repositories (GitHub is redirected to a local repository with
## git's url.<base>.insteadOf), so no network and no R are needed.
## Requires scons 3.1.2/python2 (SCONS=<path>, default: scons on PATH) and git.
## From the repo root:
##   bash tests/test_ccp2tools_source.sh
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
SCONS=${SCONS:-scons}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok ()  { echo "ok   $*"; }
bad () { echo "FAIL $*"; fail=1; }

## git repositories: "github" has commit A only, "clone" has A and B
g () { git -c user.name=t -c user.email=t@t -c init.defaultBranch=main "$@"; }
g init -q "$tmp/github"
echo a > "$tmp/github/f"; g -C "$tmp/github" add f; g -C "$tmp/github" commit -qm A
A=$(git -C "$tmp/github" rev-parse HEAD)
g clone -q "$tmp/github" "$tmp/clone"
echo b > "$tmp/clone/f"; g -C "$tmp/clone" commit -qam B
B=$(git -C "$tmp/clone" rev-parse HEAD)

## stubs: install_R_libs.R makes the R_libs target, install_ccp2tools.R
## records which commit it was given
mkdir -p "$tmp/stubs" "$tmp/venv/bin"
touch "$tmp/venv/bin/pip2"
cat > "$tmp/stubs/install_R_libs.R" <<'EOF'
#!/bin/sh
mkdir -p "$CIRCOMPARA_HOME/tools/R_libs/data.table/R"
touch "$CIRCOMPARA_HOME/tools/R_libs/data.table/R/data.table"
EOF
cat > "$tmp/stubs/install_ccp2tools.R" <<'EOF'
#!/bin/sh
git -C "$1" rev-parse HEAD > "$CIRCOMPARA_HOME/installed_commit"
EOF
chmod +x "$tmp/stubs/"*

## run the ccp2tools target in a fresh CIRCOMPARA_HOME (<tmp>/<name>/home,
## so that <CIRCOMPARA_HOME>/../ccp2tools is <tmp>/<name>/ccp2tools)
run () {  # run <name> [VAR=value ...]; output in $tmp/<name>.log
  local name=$1; shift
  local home="$tmp/$name/home"
  [ -d "$home" ] || { mkdir -p "$home"; cp -r "$repo/src" "$repo/VERSION" "$home/"; }
  ( cd "$home" && env -u CCP2TOOLS_GIT -u CCP2TOOLS_LOCAL -u CCP2TOOLS_COMMIT \
      PATH="$tmp/stubs:$PATH" CIRCOMPARA_HOME="$home" VIRTUAL_ENV="$tmp/venv" \
      GIT_CONFIG_COUNT=1 \
      GIT_CONFIG_KEY_0="url.$tmp/github.insteadOf" \
      GIT_CONFIG_VALUE_0="https://github.com/egaffo/ccp2tools.git" \
      "$@" "$SCONS" -f src/sconstructs/install_tools.py \
      "$home/tools/R_libs/ccp2tools/ccp2tools_commit.txt" ) \
      > "$tmp/$name.log" 2>&1
}
record () { cat "$tmp/$1/home/tools/R_libs/ccp2tools/ccp2tools_commit.txt" 2>/dev/null | tr '\n' ' '; }

## 1. commit on GitHub: installed from GitHub
if run gh CCP2TOOLS_COMMIT="$A" \
   && [ "$(record gh)" = "$A https://github.com/egaffo/ccp2tools.git " ]; then
  ok "commit on GitHub: installed from GitHub"
else bad "commit on GitHub: $(record gh)"; tail -5 "$tmp/gh.log"; fi

## 2. commit not on GitHub, no local clone: fails with a clear message
if run none CCP2TOOLS_COMMIT="$B"; then
  bad "commit not on GitHub and no clone: the install did not fail"
elif grep -q "Set CCP2TOOLS_LOCAL or CCP2TOOLS_GIT" "$tmp/none.log"; then
  ok "commit not on GitHub and no clone: fails with a message"
else bad "commit not on GitHub and no clone: no message"; tail -5 "$tmp/none.log"; fi

## 3. commit not on GitHub, CCP2TOOLS_LOCAL has it
if run local CCP2TOOLS_COMMIT="$B" CCP2TOOLS_LOCAL="$tmp/clone" \
   && [ "$(record local)" = "$B $tmp/clone " ] \
   && [ "$(cat "$tmp/local/home/installed_commit")" = "$B" ]; then
  ok "commit not on GitHub: installed from CCP2TOOLS_LOCAL"
else bad "CCP2TOOLS_LOCAL: $(record local)"; tail -5 "$tmp/local.log"; fi

## 4. a different fallback list does not re-install the same commit
run local CCP2TOOLS_COMMIT="$B" CCP2TOOLS_LOCAL="$tmp/elsewhere" || true
if grep -q "is up to date" "$tmp/local.log"; then
  ok "same commit, other CCP2TOOLS_LOCAL: not re-installed"
else bad "same commit, other CCP2TOOLS_LOCAL: re-installed"; tail -5 "$tmp/local.log"; fi

## 5. commit not on GitHub, clone next to CIRCOMPARA_HOME
mkdir -p "$tmp/sib"; git clone -q "$tmp/clone" "$tmp/sib/ccp2tools"
if run sib CCP2TOOLS_COMMIT="$B" \
   && [ "$(record sib)" = "$B $tmp/sib/ccp2tools " ]; then
  ok "commit not on GitHub: installed from ../ccp2tools"
else bad "../ccp2tools: $(record sib)"; tail -5 "$tmp/sib.log"; fi

## 6. an explicit CCP2TOOLS_GIT is the only source (no fallback)
mkdir -p "$tmp/expl"; git clone -q "$tmp/clone" "$tmp/expl/ccp2tools"
if run expl CCP2TOOLS_COMMIT="$B" CCP2TOOLS_GIT="$tmp/github" \
     CCP2TOOLS_LOCAL="$tmp/clone"; then
  bad "explicit CCP2TOOLS_GIT without the commit: fell back to another source"
else ok "explicit CCP2TOOLS_GIT without the commit: fails, no fallback"; fi

exit $fail
