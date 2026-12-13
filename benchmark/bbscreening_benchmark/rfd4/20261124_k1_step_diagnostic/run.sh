#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
"$python" -B "$scripts/final_analysis/k1_step_run.py" --config "$here/config.yaml" "$@"
/home/junjiechen/install/RFdiffusion4-proteina/run.sh python "$scripts/final_analysis/k1_step_analyze.py" --config "$here/config.yaml"
mkdir -p "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic"
find "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/" \;
cp -p -- "$here/README.md" "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/README.md"
