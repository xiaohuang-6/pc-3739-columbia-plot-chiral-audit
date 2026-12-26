#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ "${1:-}" == "--tamper" ]]; then
  exec python3 "${SCRIPT_DIR}/code/verify_all.py" tamper "${SCRIPT_DIR}"
fi
exec python3 "${SCRIPT_DIR}/code/verify_all.py" verify "${SCRIPT_DIR}"
