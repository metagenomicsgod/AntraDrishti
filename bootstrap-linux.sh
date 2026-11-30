#!/usr/bin/env bash
set -euo pipefail

INSTALL_DIR="${HOME}/.local/bin"
NXF_HOME="${NXF_HOME:-${HOME}/.nextflow}"
INSTALL_MICROMAMBA=false

if [[ "${1:-}" == "--with-micromamba" ]]; then
  INSTALL_MICROMAMBA=true
elif [[ $# -gt 0 ]]; then
  echo "Usage: $0 [--with-micromamba]" >&2
  exit 2
fi

if ! command -v java >/dev/null 2>&1; then
  echo "Java was not found. On Ubuntu run:" >&2
  echo "  sudo apt update && sudo apt install -y openjdk-21-jre-headless curl git python3" >&2
  exit 1
fi

java_major=$(java -version 2>&1 | awk -F'[".]' '/version/ {print $2; exit}')
if [[ -z "${java_major}" || "${java_major}" -lt 17 ]]; then
  echo "Java 17 or later is required; detected: ${java_major:-unknown}" >&2
  exit 1
fi

mkdir -p "${INSTALL_DIR}" "${NXF_HOME}"
if ! command -v nextflow >/dev/null 2>&1; then
  tmp_dir=$(mktemp -d)
  trap 'rm -rf "${tmp_dir}"' EXIT
  (
    cd "${tmp_dir}"
    curl -fsSL https://get.nextflow.io | bash
    install -m 0755 nextflow "${INSTALL_DIR}/nextflow"
  )
fi

export PATH="${INSTALL_DIR}:${PATH}"
export NXF_HOME
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/micromamba}"

if [[ "${INSTALL_MICROMAMBA}" == true ]] && ! command -v micromamba >/dev/null 2>&1; then
  tmp_mamba=$(mktemp -d)
  trap 'rm -rf "${tmp_mamba}"' EXIT
  mamba_archive="${tmp_mamba}/micromamba.tar.bz2"
  curl -fLsS https://micro.mamba.pm/api/micromamba/linux-64/latest \
    -o "${mamba_archive}"
  python3 - "${mamba_archive}" "${tmp_mamba}/micromamba" <<'PY'
import shutil
import sys
import tarfile

archive, destination = sys.argv[1:]
with tarfile.open(archive, mode="r:bz2") as package:
    member = package.getmember("bin/micromamba")
    source = package.extractfile(member)
    if source is None:
        raise RuntimeError("bin/micromamba is missing from the downloaded archive")
    with source, open(destination, "wb") as output:
        shutil.copyfileobj(source, output)
PY
  install -m 0755 "${tmp_mamba}/micromamba" "${INSTALL_DIR}/micromamba"
fi

echo "Java: $(java -version 2>&1 | head -n 1)"
echo "Nextflow: $(nextflow -version | awk '/version/ {print $2; exit}')"
echo "Add this to your shell profile if needed: export PATH=\"${INSTALL_DIR}:\$PATH\""
if command -v micromamba >/dev/null 2>&1; then
  if [[ -r /etc/ssl/certs/ca-certificates.crt ]]; then
    micromamba config set ssl_verify /etc/ssl/certs/ca-certificates.crt >/dev/null
  fi
  echo "Micromamba: $(micromamba --version)"
  echo "MAMBA_ROOT_PREFIX: ${MAMBA_ROOT_PREFIX:-${HOME}/micromamba}"
else
  echo "Micromamba was not found. Run ./bootstrap-linux.sh --with-micromamba before using -profile conda." >&2
fi
echo "Before running the pipeline, load its Linux environment: source ./activate-linux.sh"

# Install the pinned, redistributable taxonomy classifier from its authoritative
# provider.  The 209 MB artifact cannot be stored in normal GitHub source, so
# the installer verifies its SHA-256 digest before making it available.
echo "Preparing the public SILVA and Target Species references..."
python3 "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/bin/setup_references.py"
echo "Public reference setup is complete."
