#!/usr/bin/env bash
# Launch the Streamlit app (Linux / WSL)
# Usage: ./run.sh

set -euo pipefail
cd "$(dirname "$0")"

if [[ -f .venv/bin/activate ]]; then
  # shellcheck disable=SC1091
  source .venv/bin/activate
fi

exec python -m streamlit run app.py
