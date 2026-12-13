#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
"$python" -B "$scripts/final_analysis/sampling_validation_run.py" --config "$here/config.yaml" "$@"
"$python" -B "$scripts/final_analysis/sampling_validation_evaluate.py" --manifest "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/jobs.json" --output "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/evaluation"
"$python" -B "$scripts/final_analysis/sampling_validation_summarize.py" --evaluation "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/evaluation" --output "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/results/summary" --run-json "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/run.json"
mkdir -p "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation"
find "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/" \;
cp -p -- "$here/README.md" "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/README.md"
