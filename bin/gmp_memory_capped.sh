#!/usr/bin/env bash
# Run a command under a hard memory cap so it cannot exhaust the whole machine.
#
# Usage: gmp_memory_capped.sh <command> [args...]
#
# On WSL a sudden multi-gigabyte allocation that reaches the VM limit can crash
# the entire WSL virtual machine ("Wsl/Service/E_UNEXPECTED") instead of letting
# Linux stop one program, which also kills Studio and every running analysis.
# When a systemd user session is available the command runs in its own scope
# capped at (total RAM - GMP_MEMORY_RESERVE_MB).  Swap stays allowed, so a step
# that merely needs swap still completes; if the cap is still exceeded the whole
# scope is stopped, this script exits 137 and writes "memory_cap_exceeded" to
# $GMP_MEMORY_CAP_STATUS (when set).  Without systemd the command runs uncapped.
set -uo pipefail

reserve_mb="${GMP_MEMORY_RESERVE_MB:-1536}"
status_file="${GMP_MEMORY_CAP_STATUS:-/dev/null}"
total_mb=$(awk '/^MemTotal:/ {print int($2 / 1024)}' /proc/meminfo)
swap_total_mb=$(awk '/^SwapTotal:/ {print int($2 / 1024)}' /proc/meminfo)
cap_mb=$(( total_mb - reserve_mb ))
# Leave 1 GB of swap for the rest of the system as well.
swap_cap_mb="${GMP_MEMORY_SWAP_MAX_MB:-$(( swap_total_mb > 1024 ? swap_total_mb - 1024 : 0 ))}"

if (( cap_mb > 1024 )) && command -v systemd-run >/dev/null 2>&1 \
    && systemd-run --user --scope -q -p MemoryMax=64M true >/dev/null 2>&1; then
  unit="gmp-capped-$$-$RANDOM"
  echo "memory_cap_mb=${cap_mb} swap_cap_mb=${swap_cap_mb}" > "$status_file"
  systemd-run --user --scope -q --unit="$unit" -p MemoryMax="${cap_mb}M" \
    -p MemorySwapMax="${swap_cap_mb}M" -p OOMPolicy=kill "$@"
  status=$?
  # A memory kill of any process in the scope stops the whole scope (OOMPolicy=kill).
  if (( status == 137 )) || { (( status != 0 )) && journalctl --user -u "$unit.scope" -q --no-pager 2>/dev/null | grep -qi "oom"; }; then
    echo "memory_cap_exceeded cap_mb=${cap_mb} swap_cap_mb=${swap_cap_mb}" > "$status_file"
    exit 137
  fi
  exit "$status"
fi

echo "uncapped (systemd user session unavailable)" > "$status_file"
exec "$@"
