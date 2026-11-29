#!/usr/bin/env bash
set -euo pipefail

runner=$1
project_root=$2
params_file=$3
config_file=$4
profile=$5
status_file=$6
log_file=$7
pid_file=$8

rm -f "$status_file" "$pid_file"
nohup setsid bash "$runner" \
  "$project_root" \
  "$params_file" \
  "$config_file" \
  "$profile" \
  "$status_file" \
  > "$log_file" 2>&1 < /dev/null &

pid=$!
printf '%s\n' "$pid" > "$pid_file"
printf '%s\n' "$pid"
