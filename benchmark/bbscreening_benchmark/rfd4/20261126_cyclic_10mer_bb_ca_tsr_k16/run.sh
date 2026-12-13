#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
cfg_run="$("$python" -c 'from pathlib import Path; import sys,yaml; p=Path(sys.argv[1]).resolve(); print((p.parent / yaml.safe_load(p.read_text())["benchmark"]["output_dir"]).resolve())' "$here/config.yaml")"
if [[ -n "${RUN_DIR:-}" ]]; then
  run="$RUN_DIR"
elif [[ -n "${RUN_ID:-}" ]]; then
  run="$here/../../../../runs/$(date +%Y-%m)/bbscreening_20261126_cyclic_10mer_bb_ca_tsr_k16/${RUN_ID}"
else
  run="$cfg_run"
fi
if [[ -d "$run" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite existing run directory: $run" >&2
  echo "Pass a fresh RUN_ID=<r001> or RUN_DIR=<new_run_dir> (or FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to explicitly resume)." >&2
  exit 2
fi
exec "$python" -B -u "$here/../../scripts/benchmark_model/run_benchmark.py" --config "$here/config.yaml" --output-dir "$run" "$@"
