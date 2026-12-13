#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
"$python" -B "$scripts/final_analysis/analyze_tsr_geometry_quality.py" --config "$here/config.yaml" "$@"
mkdir -p "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_geometry_quality"
find "$here/../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_geometry_quality/results" -maxdepth 1 -type f \( -name '*.csv' -o -name 'summary.json' \) -exec cp -p -- {} "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_geometry_quality/" \;
cp -p -- "$here/README.md" "$here/../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_geometry_quality/README.md"
