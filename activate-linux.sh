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
if command -v micromamba >/dev/null 2>&1; then
  echo "  micromamba ssl_verify=$(micromamba config get ssl_verify 2>/dev/null | awk '{print $2}')"
fi
