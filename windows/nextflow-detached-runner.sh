#!/usr/bin/env bash
set -uo pipefail

project_root=$1
params_file=$2
config_file=$3
profile=$4
status_file=$5

write_status() {
  local rc=$?
  printf '%s\n' "$rc" > "${status_file}.tmp"
  mv -f "${status_file}.tmp" "$status_file"
}
trap write_status EXIT
trap 'exit 143' TERM
trap 'exit 129' HUP
trap 'exit 130' INT

cd "$project_root"
source ./activate-linux.sh
nextflow_status=0
nextflow \
  -c "$config_file" \
  run main.nf \
  -profile "$profile" \
  -resume \
  -params-file "$params_file" || nextflow_status=$?

# Nextflow's SIGTERM handler can return zero after terminating an active task.
# A successful AntraDrishti run must also have produced its final unified report.
outdir=$(python3 - "$params_file" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    print(json.load(handle)["outdir"])
PY
)
if [[ $nextflow_status -eq 0 && ! -s "$outdir/gut_microbiome_report.html" ]]; then
  printf '%s\n' \
    "AntraDrishti completion check failed: final report is missing from $outdir" \
    >&2
  nextflow_status=97
fi

exit "$nextflow_status"
