#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
cfg_run="$("$python" -c 'from pathlib import Path; import sys,yaml; p=Path(sys.argv[1]).resolve(); print((p.parent / yaml.safe_load(p.read_text())["benchmark"]["output_dir"]).resolve())' "$here/config.yaml")"
if [[ -n "${RUN_DIR:-}" ]]; then
  run="$RUN_DIR"
elif [[ -n "${RUN_ID:-}" ]]; then
  run="$here/../../../../runs/$(date +%Y-%m)/bbscreening_20261125_linear_5mer_bb_ca_tsr_k16_seed142/${RUN_ID}"
else
  run="$cfg_run"
fi
if [[ -d "$run" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite existing run directory: $run" >&2
  echo "Pass a fresh RUN_ID=<r001> or RUN_DIR=<new_run_dir> (or FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to explicitly resume)." >&2
  exit 2
fi
final="$here/../../../../final/bbscreening_benchmark/rfd4/20261125_linear_5mer_bb_ca_tsr_k16_seed142"
"$python" -B -u "$scripts/benchmark_model/run_benchmark.py" --config "$here/config.yaml" --output-dir "$run" "$@"
"$python" -B "$scripts/benchmark_model/geometric_filter.py" "$run" --model rfd4 --workers 4
"$python" -B "$scripts/benchmark_model/export_final.py" --run "$run"
"$python" -B "$scripts/benchmark_model/export_final.py" --run "$run" --filtered
if [[ "${FRAGSTITCH_ALLOW_FINAL_PUBLISH:-0}" == "1" ]]; then
  "$python" -B "$scripts/benchmark_model/export_final.py" --run "$run" --destination "$final" --allow-final-publish
  "$python" -B "$scripts/benchmark_model/export_final.py" --run "$run" --destination "${final}_filtered" --filtered --allow-final-publish
else
  echo "[info] Review exports written under $run/results/review. Set FRAGSTITCH_ALLOW_FINAL_PUBLISH=1 after explicit authorization to publish to final/."
fi
