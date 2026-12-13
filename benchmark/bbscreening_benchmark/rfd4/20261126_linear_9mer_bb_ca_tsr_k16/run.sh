#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
exec /home/junjiechen/miniforge3/envs/chembio/bin/python -B -u "$here/../../scripts/benchmark_model/run_benchmark.py" --config "$here/config.yaml" "$@"
