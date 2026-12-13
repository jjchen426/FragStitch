#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
if [[ -d "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite historical/locked results directory: $here/../../../../runs/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results" >&2
  echo "Set FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to intentionally rerun this locked analysis." >&2
  exit 2
fi
"$python" -B "$scripts/final_analysis/k1_step_run.py" --config "$here/config.yaml" "$@"
/home/junjiechen/install/RFdiffusion4-proteina/run.sh python "$scripts/final_analysis/k1_step_analyze.py" --config "$here/config.yaml"
if [[ "${FRAGSTITCH_ALLOW_FINAL_PUBLISH:-0}" == "1" ]]; then
  mkdir -p "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic"
  find "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/" \;
  cp -p -- "$here/README.md" "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/README.md"
else
  echo "[info] Analysis outputs kept in runs/. Set FRAGSTITCH_ALLOW_FINAL_PUBLISH=1 after explicit authorization to publish to final/."
fi
