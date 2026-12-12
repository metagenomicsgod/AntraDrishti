#!/usr/bin/env bash

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
  echo "Source this file so its environment variables remain active:" >&2
  echo "  source ./activate-linux.sh" >&2
  exit 2
fi

export PATH="${HOME}/.local/bin:${PATH}"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/micromamba}"
export NXF_CONDA_CACHEDIR="${NXF_CONDA_CACHEDIR:-${HOME}/.cache/gut-microbiome-pipeline/conda}"
mkdir -p "${NXF_CONDA_CACHEDIR}"

# Ceiling for any single task's memory and CPU request (read by nextflow.config resourceLimits).
# Without it Nextflow refuses a task whose request exceeds this machine/WSL allocation
# ("Process requirement exceeds available memory"). 1 GB is left for the OS and Nextflow itself.
if [[ -z "${GMP_MAX_MEMORY:-}" ]]; then
  mem_total_kb=$(awk '/^MemTotal:/ {print $2}' /proc/meminfo 2>/dev/null)
  if [[ -n "${mem_total_kb}" ]]; then
    mem_limit_gb=$(( mem_total_kb / 1048576 - 1 ))
    (( mem_limit_gb < 2 )) && mem_limit_gb=2
    export GMP_MAX_MEMORY="${mem_limit_gb} GB"
  fi
fi
if [[ -z "${GMP_MAX_CPUS:-}" ]] && command -v nproc >/dev/null 2>&1; then
  export GMP_MAX_CPUS="$(nproc)"
fi

system_ca_bundle=/etc/ssl/certs/ca-certificates.crt
if [[ -r "${system_ca_bundle}" ]]; then
  export SSL_CERT_FILE="${system_ca_bundle}"
  export REQUESTS_CA_BUNDLE="${system_ca_bundle}"
  export CURL_CA_BUNDLE="${system_ca_bundle}"
  if command -v micromamba >/dev/null 2>&1; then
    micromamba config set ssl_verify "${system_ca_bundle}" >/dev/null
  fi
else
  echo "Warning: Ubuntu CA bundle was not found at ${system_ca_bundle}" >&2
fi

echo "AntraDrishti Linux environment activated"
echo "  MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX}"
echo "  NXF_CONDA_CACHEDIR=${NXF_CONDA_CACHEDIR}"
echo "  SSL_CERT_FILE=${SSL_CERT_FILE:-not set}"
echo "  Task limits: ${GMP_MAX_MEMORY:-not detected} memory, ${GMP_MAX_CPUS:-not detected} CPUs"
if command -v micromamba >/dev/null 2>&1; then
  echo "  micromamba ssl_verify=$(micromamba config get ssl_verify 2>/dev/null | awk '{print $2}')"
fi
