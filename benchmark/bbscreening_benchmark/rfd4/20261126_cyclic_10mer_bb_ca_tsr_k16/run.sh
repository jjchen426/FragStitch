#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
cfg_run="$("$python" -c 'from pathlib import Path; import sys,yaml; p=Path(sys.argv[1]).resolve(); print((p.parent / yaml.safe_load(p.read_text())["benchmark"]["output_dir"]).resolve())' "$here/config.yaml")"
if [[ -n "${RUN_DIR:-}" ]]; then
  run="$RUN_DIR"
elif [[ -n "${RUN_ID:-}" ]]; then
  run="${cfg_run}_runs/${RUN_ID}"
else
  run="$cfg_run"
  if [[ -d "$run" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
    echo "Refusing to overwrite historical/locked run directory: $run" >&2
    echo "Pass RUN_ID=<r001> or RUN_DIR=<new_run_dir> for an isolated new run (or FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to resume)." >&2
    exit 2
  fi
fi
exec "$python" -B -u "$here/../../scripts/benchmark_model/run_benchmark.py" --config "$here/config.yaml" --output-dir "$run" "$@"
