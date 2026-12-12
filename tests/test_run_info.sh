#!/usr/bin/env bash
## Run provenance (run_info/) written by the circompara wrapper and main.py,
## checked on dry runs ('circompara -n') of the test dataset:
## - run_info/<run>/ is complete (invocation, log, copies of vars.py and
##   meta.csv, parameters.json, checksums, tool versions, targets);
## - the wrapper returns SCons' exit status and records it;
## - parameters.json round-trips: a vars.py regenerated from it gives the same
##   variables, resolved parameters and commands;
## - a parameter change since the last build is reported;
## - no run_info for help (-h) or with CCP2_RUN_INFO=0.
## Requires python2.7 + scons 3.1.2 on PATH (as tests/dryrun_configs.sh).
## Usage, from anywhere: bash tests/test_run_info.sh
set -uo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
wrapper=$repo/src/utils/bash/circompara
runinfo_py=$repo/src/utils/python/ccp2_run_info.py
work=$(mktemp -d)
trap "[ -n \"${KEEP:-}\" ] || rm -rf \"$work\"" EXIT; echo "work: $work"
fail=0
ok () { echo "ok   $1"; }
ko () { echo "FAIL $1"; fail=1; }
check () { if eval "$2"; then ok "$1"; else ko "$1"; fi; }

cp -rL "$repo/test_circompara/." "$work/"
rm -f "$work"/*/.sconsign.dblite
cd "$work/analysis" || exit 1
rm -rf run_info

## commands of a dry run: the log without timestamps and SCons' own messages
commands () { sed -E 's/^[0-9-]{10} [0-9:]{8} //' "$1/circompara.log" | grep -v '^scons:\|^circompara:' | sort; }
## python helper: value of a JSON path in a parameters.json
jget () { python2 -c "import json,sys; d=json.load(open(sys.argv[1])); print(json.dumps(eval('d' + sys.argv[2]), sort_keys=True))" "$1" "$2"; }

## 1. a stranded PE_AS_SE configuration, read checksums on
"$wrapper" -n PE_AS_SE=True "HISAT2_EXTRA_PARAMS=--seed 7 --rna-strandness RF" \
    "STRINGTIE_PARAMS=--rf" "CIRCRNA_METHODS=ciri,dcc,findcirc" CHECKSUM_READS=True \
    > out1.txt 2>&1
rc=$?
check "dry run exit 0" "[ $rc -eq 0 ]"
run1=$(readlink -f run_info/latest)
check "run_info/latest points to a run directory" "[ -d '$run1' ] && [ '$(basename "$run1")' != latest ]"
for f in invocation.tsv circompara.log vars.py meta.csv parameters.json checksums.tsv \
         tool_versions.tsv python_packages.txt R_packages.tsv targets.tsv targets_rebuilt.txt; do
    check "run_info has $f" "[ -s '$run1/$f' ]"
done
for k in run_id command working_directory user host start_time end_time duration_seconds \
         exit_status circompara_home circompara2_version git_describe build_mode files_rebuilt; do
    check "invocation.tsv has $k" "grep -q '^$k	.' '$run1/invocation.tsv'"
done
check "exit status recorded" "grep -qx 'exit_status	0' '$run1/invocation.tsv'"
check "build mode dry-run" "grep -qx 'build_mode	dry-run' '$run1/invocation.tsv'"
check "command line recorded" "grep '^command	' '$run1/invocation.tsv' | grep -q 'PE_AS_SE=True'"
check "working directory recorded" "grep -qx 'working_directory	$PWD' '$run1/invocation.tsv'"
check "log lines timestamped" "grep -qE '^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8} scons: done building targets' '$run1/circompara.log'"
check "log has the commands" "grep -q 'hisat2 ' '$run1/circompara.log'"
check "terminal output not timestamped" "grep -q '^scons: done building targets' out1.txt"
check "vars.py copied as given" "cmp -s vars.py '$run1/vars.py'"
check "meta.csv copied as given" "cmp -s meta.csv '$run1/meta.csv'"

## parameters.json: variables as given, resolved and derived values
p1=$run1/parameters.json
check "variables: user value" "[ \"\$(jget $p1 \"['variables']['HISAT2_EXTRA_PARAMS']\")\" = '\"--seed 7 --rna-strandness RF\"' ]"
check "variables: default value" "[ \"\$(jget $p1 \"['variables']['MIN_READS']\")\" = '2' ]"
check "given keys include command line ones" "jget $p1 \"['given']\" | grep -q PE_AS_SE"
check "resolved LIB_STRANDNESS F (PE_AS_SE)" "[ \"\$(jget $p1 \"['resolved']['LIB_STRANDNESS']\")\" = '\"F\"' ]"
check "resolved INPUT_LIB_STRANDNESS RF" "[ \"\$(jget $p1 \"['resolved']['INPUT_LIB_STRANDNESS']\")\" = '\"RF\"' ]"
check "resolved CIRCRNA_METHODS" "[ \"\$(jget $p1 \"['resolved']['CIRCRNA_METHODS']\")\" = '[\"ciri\", \"dcc\", \"findcirc\"]' ]"
check "resolved CIRC_MAPPING per sample (PE_AS_SE: all SE)" "[ \"\$(jget $p1 \"['resolved']['CIRC_MAPPING_PER_SAMPLE']['sample_A']['PE']\")\" = '[]' ]"
check "resolved StringTie --fr" "[ \"\$(jget $p1 \"['resolved']['STRINGTIE_PARAMS']\")\" = '\"--fr\"' ]"
check "HISAT2 seed recorded" "[ \"\$(jget $p1 \"['random_seeds']['HISAT2']\")\" = '\"7\"' ]"

## checksums
fa=$(readlink -f ../annotation/CFLAR_HIPK3.fa); gtf=$(readlink -f ../annotation/CFLAR_HIPK3.gtf)
check "FASTA md5" "grep -P '^GENOME_FASTA\t' '$run1/checksums.tsv' | grep -q $(md5sum < "$fa" | cut -c1-32)"
check "GTF md5" "grep -P '^ANNOTATION\t' '$run1/checksums.tsv' | grep -q $(md5sum < "$gtf" | cut -c1-32)"
check "read md5 with CHECKSUM_READS=True" "grep -P '^READS:sample_A\t' '$run1/checksums.tsv' | grep -q $(md5sum < ../reads/readsA_1.fastq.gz | cut -c1-32)"
check "tool versions table" "head -1 '$run1/tool_versions.tsv' | grep -q '^tool	version	path' && grep -q '^hisat2	' '$run1/tool_versions.tsv' && grep -q '^CIRI2	' '$run1/tool_versions.tsv'"
check "targets listed (dry run: would be rebuilt)" "grep -q 'executed' '$run1/targets.tsv' && [ -s '$run1/targets_rebuilt.txt' ]"

## 2. round trip: vars.py regenerated from parameters.json
python2 "$runinfo_py" vars "$p1" > vars_rt.py
check "vars.py regenerated" "[ -s vars_rt.py ] && grep -q '^PE_AS_SE = ' vars_rt.py"
cp vars.py vars_orig.py; cp vars_rt.py vars.py
"$wrapper" -n > out2.txt 2>&1
check "dry run with regenerated vars.py exit 0" "[ $? -eq 0 ]"
run2=$(readlink -f run_info/latest)
check "second run has its own directory" "[ '$run1' != '$run2' ]"
check "round trip: same variables" "[ \"\$(jget $p1 \"['variables']\")\" = \"\$(jget $run2/parameters.json \"['variables']\")\" ]"
check "round trip: same resolved parameters" "python2 '$runinfo_py' diff '$p1' '$run2/parameters.json' > /dev/null"
check "round trip: same commands" "diff <(commands '$run1') <(commands '$run2') > /dev/null"
check "round trip: no command line variables" "[ \"\$(jget $run2/parameters.json \"['command_line_variables']\")\" = '{}' ]"
cp vars_orig.py vars.py

## 3. exit status of a failing configuration
"$wrapper" -n CIRCRNA_METHODS=ciri,cirri > out3.txt 2>&1
rc=$?
run3=$(readlink -f run_info/latest)
check "failing configuration: wrapper exit 1" "[ $rc -eq 1 ]"
check "failing configuration: exit status recorded" "grep -qx 'exit_status	1' '$run3/invocation.tsv'"
check "failing configuration: error in log" "grep -q 'unsupported CIRCRNA_METHODS' '$run3/circompara.log'"

## 4. parameters changed since the last build (a build is simulated by
## recording run 1 as the last build)
cp "$p1" run_info/last_build_parameters.json
"$wrapper" -n PE_AS_SE=True "HISAT2_EXTRA_PARAMS=--seed 7 --rna-strandness RF" \
    "STRINGTIE_PARAMS=--rf" "CIRCRNA_METHODS=ciri,dcc,findcirc" CHECKSUM_READS=True \
    MIN_READS=5 > out4.txt 2>&1
run4=$(readlink -f run_info/latest)
check "parameter change reported" "grep -q 'WARNING: parameters changed since the last build.*MIN_READS' out4.txt"
check "parameters_changed.tsv lists only MIN_READS" "[ \"\$(cut -f1 '$run4/parameters_changed.tsv' | tail -n +2)\" = MIN_READS ]"
check "dry run does not replace the last build parameters" "cmp -s '$p1' run_info/last_build_parameters.json"
"$wrapper" -n PE_AS_SE=True "HISAT2_EXTRA_PARAMS=--seed 7 --rna-strandness RF" \
    "STRINGTIE_PARAMS=--rf" "CIRCRNA_METHODS=ciri,dcc,findcirc" CHECKSUM_READS=True > out5.txt 2>&1
check "same parameters: no warning" "! grep -q 'WARNING: parameters changed' out5.txt"

## 5. no run_info for help or when disabled
n=$(ls run_info | wc -l)
"$wrapper" -h > /dev/null 2>&1
CCP2_RUN_INFO=0 "$wrapper" -n > /dev/null 2>&1
check "no run_info for -h and CCP2_RUN_INFO=0" "[ $(ls run_info | wc -l) -eq $n ]"

## 5b. help works in a directory without vars.py and meta.csv
mkdir -p emptydir
( cd emptydir && "$wrapper" -h > ../outh.txt 2>&1 )
check "help without meta.csv: exit 0" "[ $? -eq 0 ]"
check "help lists the parameters" "grep -q '^META:' outh.txt && grep -q '^PE_AS_SE:' outh.txt"
check "help writes no run_info" "[ ! -e emptydir/run_info ]"

## 6. a user ID without a name (e.g. docker run -u 1234): coreutils' id -un
## prints the number and fails; invocation.tsv must keep one 'user' line
mkdir -p stubbin
realid=$(command -v id)
printf '#!/bin/sh\nif [ "$1" = -un ]; then %s -u; exit 1; fi\nexec %s "$@"\n' "$realid" "$realid" > stubbin/id
chmod +x stubbin/id
PATH=$PWD/stubbin:$PATH "$wrapper" -n > out6.txt 2>&1
run6=$(readlink -f run_info/latest)
check "unnamed user: one user line with the numeric ID" "[ \"\$(grep -c '^user	' '$run6/invocation.tsv')\" = 1 ] && grep -qx \"user	\$(id -u)\" '$run6/invocation.tsv'"
check "invocation.tsv: every line is key<TAB>value" "awk -F'\t' 'NF != 2 {exit 1}' '$run6/invocation.tsv'"

if [ $fail -ne 0 ]; then echo "test_run_info: FAILED"; exit 1; fi
echo "test_run_info: all checks passed"
