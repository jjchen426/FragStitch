#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -d "$here/../../../../runs/bbscreening_benchmark/comparisons/20261126_fragment_length" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite historical/locked comparison run directory: $here/../../../../runs/bbscreening_benchmark/comparisons/20261126_fragment_length" >&2
  echo "Set FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to intentionally rerun this locked analysis." >&2
  exit 2
fi
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
"$python" -B -u "$here/analyze.py" --config "$here/config.yaml" "$@"
