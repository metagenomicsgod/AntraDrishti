#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
source ./activate-linux.sh

PORT="${ANTRADRISHTI_STUDIO_PORT:-${ARGUT_STUDIO_PORT:-8080}}"
HOST="${ANTRADRISHTI_STUDIO_HOST:-127.0.0.1}"
STATE_DIR="$ROOT/studio-data"
PID_FILE="$STATE_DIR/studio.pid"
LOG_FILE="$STATE_DIR/studio-server.log"
MODE="${1:-}"
mkdir -p "$STATE_DIR"

pid_is_studio() {
  local pid="${1:-}"
  [[ "$pid" =~ ^[0-9]+$ ]] || return 1
  kill -0 "$pid" 2>/dev/null || return 1
  [[ -r "/proc/$pid/cmdline" ]] || return 1
  tr '\0' ' ' < "/proc/$pid/cmdline" | grep -q 'studio/server.py'
}

saved_pid=""
if [[ -s "$PID_FILE" ]]; then
  saved_pid="$(tr -dc '0-9' < "$PID_FILE")"
fi

stop_studio() {
  if pid_is_studio "$saved_pid"; then
    echo "Stopping AntraDrishti Studio process $saved_pid"
    kill "$saved_pid"
    for _ in {1..20}; do
      pid_is_studio "$saved_pid" || break
      sleep 0.25
    done
  fi
  rm -f "$PID_FILE"
}

if [[ "$MODE" == "--stop" ]]; then
  stop_studio
  echo "AntraDrishti Studio stopped. Active Nextflow jobs use separate sessions and are not deleted."
  exit 0
fi

if [[ "$MODE" == "--status" ]]; then
  if curl -fsS --max-time 2 "http://127.0.0.1:${PORT}/api/health" >/dev/null 2>&1; then
    echo "AntraDrishti Studio is running at http://127.0.0.1:${PORT}${saved_pid:+ (PID $saved_pid)}"
    exit 0
  fi
  echo "AntraDrishti Studio is not running."
  exit 1
fi

if [[ "$MODE" == "--restart" ]]; then
  stop_studio
elif curl -fsS --max-time 2 "http://127.0.0.1:${PORT}/api/health" >/dev/null 2>&1; then
  echo "AntraDrishti Studio is already running at http://127.0.0.1:${PORT}"
  echo "Open http://localhost:${PORT} in Windows."
  exit 0
fi

# A fresh public clone has no large database artifacts.  Install the pinned
# CC-BY SILVA classifier automatically so Studio users do not have to discover
# paths, releases, or checksums manually.  Set this variable to 0 only for an
# intentionally offline installation.
if [[ ! -s "$ROOT/references/silva_classifier.qza" || \
      ! -s "$ROOT/references/ion_target_species/Microbiome_health_panel_reference.fasta" || \
      ! -s "$ROOT/references/ion_target_species/target_reference_metadata.tsv" ]]; then
  if [[ "${ANTRADRISHTI_AUTO_INSTALL_REFERENCES:-1}" == "1" ]]; then
    echo "A public reference is not installed; downloading and verifying required references now."
    if ! python3 "$ROOT/bin/setup_references.py"; then
      echo "WARNING: Public references could not be installed automatically. Studio will open, but the affected analysis branch requires network access or manually installed references." >&2
    fi
  else
    echo "Automatic reference installation is disabled; analysis requires locally installed reference files." >&2
  fi
fi

if [[ "$MODE" == "--foreground" ]]; then
  echo "Starting AntraDrishti Studio in foreground mode on ${HOST}:${PORT}"
  echo "Press Ctrl+C once when you want to stop Studio."
  exec python3 studio/server.py --host "$HOST" --port "$PORT"
fi

# Run Studio outside the terminal's session so terminal closure or SIGHUP does
# not freeze the browser at a stale RUNNING snapshot or terminate its monitor.
echo "Starting persistent AntraDrishti Studio on ${HOST}:${PORT}"
nohup setsid python3 studio/server.py --host "$HOST" --port "$PORT" \
  >> "$LOG_FILE" 2>&1 < /dev/null &
studio_pid=$!
echo "$studio_pid" > "$PID_FILE"
disown "$studio_pid" 2>/dev/null || true

ready=false
for _ in {1..40}; do
  if curl -fsS --max-time 1 "http://127.0.0.1:${PORT}/api/health" >/dev/null 2>&1; then
    ready=true
    break
  fi
  if ! pid_is_studio "$studio_pid"; then
    break
  fi
  sleep 0.25
done

if [[ "$ready" != true ]]; then
  echo "AntraDrishti Studio did not start. Recent server log:" >&2
  tail -n 40 "$LOG_FILE" >&2 || true
  rm -f "$PID_FILE"
  exit 1
fi

echo "AntraDrishti Studio is ready at http://127.0.0.1:${PORT} (PID $studio_pid)"
if [[ "$HOST" == "0.0.0.0" || "$HOST" == "::" ]]; then
  wsl_ip="$(hostname -I 2>/dev/null | awk '{print $1}')"
  echo "WSL network fallback is active."
  if [[ -n "$wsl_ip" ]]; then
    echo "Open http://${wsl_ip}:${PORT} in Windows."
  fi
else
  echo "It is safe to close this terminal. Open http://localhost:${PORT} in Windows."
  echo "If Windows localhost forwarding is unavailable, restart with:"
  echo "  ANTRADRISHTI_STUDIO_HOST=0.0.0.0 ./studio/start-linux.sh --restart"
fi
echo "Server log: $LOG_FILE"
echo "Status: ./studio/start-linux.sh --status"
echo "Restart after updates: ./studio/start-linux.sh --restart"
echo "Stop Studio: ./studio/start-linux.sh --stop"
