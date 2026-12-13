#!/usr/bin/env bash
# Stub-run the pipeline across analysis-mode and option combinations.
#
# Every process has a `stub:` block that writes correctly named placeholder outputs,
# so this checks the workflow wiring (channels, file staging, optional branches)
# in seconds without QIIME 2, PICRUSt2 or R. Input validation, metadata expansion
# and routing run for real. All inputs are synthetic.
#
# Usage: tests/stub_matrix/run.sh [work_dir] [case-name-filter]
# Set NEXTFLOW to the nextflow launcher if it is not on PATH.
set -u
REPO=$(cd "$(dirname "$0")/../.." && pwd)
M=$(mkdir -p "${1:-${TMPDIR:-/tmp}/antradrishti_stub_matrix}" && cd "${1:-${TMPDIR:-/tmp}/antradrishti_stub_matrix}" && pwd)
ONLY=${2:-}
NF=${NEXTFLOW:-nextflow}
rm -rf "$M/cases" "$M/data"
python3 -I "$REPO/tests/stub_matrix/make_cases.py" "$M" > /dev/null || { echo "case generation failed"; exit 1; }
export GMP_MAX_MEMORY=${GMP_MAX_MEMORY:-'6 GB'} GMP_MAX_CPUS=${GMP_MAX_CPUS:-2} NXF_ANSI_LOG=false
pass=0; fail=0
for case_dir in "$M"/cases/*/; do
  name=$(basename "$case_dir")
  if [ -n "$ONLY" ] && [[ "$name" != *"$ONLY"* ]]; then continue; fi
  cd "$case_dir"
  "$NF" -q run "$REPO/main.nf" -stub-run -params-file params.json -w work > run.out 2>&1
  code=$?
  if [ $code -eq 0 ]; then
    pass=$((pass+1)); echo "PASS  $name"
  else
    fail=$((fail+1)); echo "FAIL  $name (exit $code)"
    grep -E "ERROR ~|Caused by|collision|exceeds|No such|missing" run.out | head -n 8 | sed 's/^/      /'
  fi
done
echo "stub matrix: $pass passed, $fail failed"
[ $fail -eq 0 ]
