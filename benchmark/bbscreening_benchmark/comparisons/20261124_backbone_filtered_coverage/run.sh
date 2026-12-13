#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
"$python" -B "$scripts/final_analysis/run_backbone_filtered_coverage.py" --config "$here/config.yaml" "$@"
mkdir -p "$here/../../../../../final/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage"
find "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../../final/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage/" \;
cp -p -- "$here/README.md" "$here/../../../../../final/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage/README.md"
