#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
/home/junjiechen/miniforge3/envs/chembio/bin/python -B "$here/../../scripts/final_analysis/plot_combined_seed_coverage.py" --config "$here/config.yaml" "$@"
