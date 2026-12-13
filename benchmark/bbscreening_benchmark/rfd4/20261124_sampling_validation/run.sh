#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
if [[ -d "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results" && "${FRAGSTITCH_ALLOW_LOCKED_RERUN:-0}" != "1" ]]; then
  echo "Refusing to overwrite historical/locked results directory: $here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results" >&2
  echo "Set FRAGSTITCH_ALLOW_LOCKED_RERUN=1 to intentionally rerun this locked analysis." >&2
  exit 2
fi
"$python" -B "$scripts/final_analysis/sampling_validation_run.py" --config "$here/config.yaml" "$@"
"$python" -B "$scripts/final_analysis/sampling_validation_evaluate.py" --manifest "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/jobs.json" --output "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/evaluation"
"$python" -B "$scripts/final_analysis/sampling_validation_summarize.py" --evaluation "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/evaluation" --output "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/summary" --run-json "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/run.json"
if [[ "${FRAGSTITCH_ALLOW_FINAL_PUBLISH:-0}" == "1" ]]; then
  mkdir -p "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_sampling_validation"
  find "$here/../../../../runs/bbscreening_benchmark/rfd4/20261124_sampling_validation/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_sampling_validation/" \;
  cp -p -- "$here/README.md" "$here/../../../../final/bbscreening_benchmark/rfd4/20261124_sampling_validation/README.md"
else
  echo "[info] Analysis outputs kept in runs/. Set FRAGSTITCH_ALLOW_FINAL_PUBLISH=1 after explicit authorization to publish to final/."
fi
