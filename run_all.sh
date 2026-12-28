#!/usr/bin/env bash
set -euo pipefail
umask 077
HERE="$(cd "$(dirname "$0")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg
if [[ -d "$HERE/.r-library" ]]; then export R_LIBS_USER="$HERE/.r-library"; fi
exec python3 -B "$HERE/tools/run.py" "$@"
