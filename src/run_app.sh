#!/usr/bin/env bash
# BarcodeID — portable launcher (Linux / macOS).
# Windows users: run run_app.bat instead.
set -euo pipefail
cd "$(dirname "$0")"

PY="${PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
  echo "[ERROR] python3 not found. Install Python 3.10 or later." >&2
  exit 1
fi

if ! "$PY" -c 'import sys; sys.exit(sys.version_info < (3, 10))'; then
  echo "[ERROR] The web interface needs Python 3.10 or later; the command line alone runs on Python 3.9 or later." >&2
  exit 1
fi

# Create / reuse a local virtual environment.
if [ ! -d ".venv" ]; then
  echo "[INFO] Creating virtual environment (.venv)..."
  "$PY" -m venv .venv
fi
# shellcheck disable=SC1091
source .venv/bin/activate

echo "[INFO] Installing dependencies..."
pip install -q --upgrade pip
pip install -q -r requirements.txt

PORT="${PORT:-8501}"
echo "[BarcodeID] Open http://localhost:${PORT} in your browser (Ctrl+C to stop)."
exec streamlit run app.py \
  --server.port "${PORT}" \
  --server.headless true \
  --browser.gatherUsageStats false
