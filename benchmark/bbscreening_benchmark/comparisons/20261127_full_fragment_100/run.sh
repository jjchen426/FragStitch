#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ -d "$here/../../../../runs/bbscreening_benchmark/comparisons/20261127_full_fragment_100" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite historical/locked comparison run directory: $here/../../../../runs/bbscreening_benchmark/comparisons/20261127_full_fragment_100" >&2
  echo "Set FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to intentionally rerun this locked analysis." >&2
  exit 2
fi
py=/home/junjiechen/miniforge3/envs/chembio/bin/python
geometry_py=/home/junjiechen/miniforge3/envs/boltz/bin/python
mdtraj_site=/home/junjiechen/miniforge3/envs/bioemu2/lib/python3.12/site-packages
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"$py" -B "$here/analyze.py" support
"$py" -B "$here/figures.py" coverage
"$geometry_py" -B -u -c 'import runpy, sys; sys.path.append(sys.argv.pop(1)); runpy.run_path(sys.argv.pop(1), run_name="__main__")' "$mdtraj_site" "$here/analyze.py" coordinates
"$py" -B "$here/summarize.py"
"$py" -B "$here/figures.py" diagnostics
"$py" -B "$here/verify.py"
