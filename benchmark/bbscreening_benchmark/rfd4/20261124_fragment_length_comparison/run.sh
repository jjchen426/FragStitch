#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
if [[ "${FRAGSTITCH_ALLOW_FINAL_PUBLISH:-0}" == "1" ]]; then
  "$python" -B "$here/../../scripts/final_analysis/plot_benchmark_comparisons.py" --config "$here/config.yaml" --allow-final-publish "$@"
else
  out="${OUT_DIR:-$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison/review_plots}"
  echo "[info] Writing preview plots under $out. Set FRAGSTITCH_ALLOW_FINAL_PUBLISH=1 after explicit authorization to publish to final/."
  "$python" -B "$here/../../scripts/final_analysis/plot_benchmark_comparisons.py" --config "$here/config.yaml" --output-dir "$out" "$@"
fi
