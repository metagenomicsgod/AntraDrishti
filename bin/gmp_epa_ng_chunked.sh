#!/usr/bin/env bash
# Run epa-ng with a smaller query chunk so PICRUSt2 placement memory stays bounded.
#
# PICRUSt2 2.6 always calls epa-ng with "--chunk-size 5000", so up to 5000
# query sequences are scored against every reference branch at once.  With
# 2000 oriented ASVs that needed ~20 GB and the Linux OOM killer stopped the
# run.  Each query is placed independently, so a smaller chunk gives the same
# placements with proportionally less memory.  The PICRUSt2 task puts this
# script first on PATH as "epa-ng" and sets GMP_REAL_EPA_NG to the real binary.
set -euo pipefail

real="${GMP_REAL_EPA_NG:?GMP_REAL_EPA_NG must point to the real epa-ng binary}"
chunk="${GMP_EPA_NG_CHUNK_SIZE:-500}"
args=()
while (($#)); do
  if [[ "$1" == "--chunk-size" && $# -ge 2 ]]; then
    args+=("--chunk-size" "$chunk")
    shift 2
    continue
  fi
  args+=("$1")
  shift
done
exec "$real" "${args[@]}"
