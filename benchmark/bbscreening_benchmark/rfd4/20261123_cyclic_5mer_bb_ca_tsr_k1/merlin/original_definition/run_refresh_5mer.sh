#!/usr/bin/env bash
set -euo pipefail
config_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_root="$(cd -- "$config_dir/../../../.." && pwd)"
benchmark_python="${BENCHMARK_PYTHON:-/home/junjiechen/miniforge3/envs/chembio/bin/python}"
cd "$project_root"
exec "$benchmark_python" -B -u \
  "$project_root/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py" \
  --config "$config_dir/config_refresh_5mer.yaml" "$@"
