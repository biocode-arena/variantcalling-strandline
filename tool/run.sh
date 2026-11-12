#!/usr/bin/env bash
set -euo pipefail
CALLER_DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ ! -f "$CALLER_DIR/caller.so" ]]; then
    "$CALLER_DIR/build.sh"
fi
exec python3 "$CALLER_DIR/driver.py" "$@"
