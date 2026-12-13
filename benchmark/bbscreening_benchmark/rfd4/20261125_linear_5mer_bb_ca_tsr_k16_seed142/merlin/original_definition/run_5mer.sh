#!/usr/bin/env bash
set -euo pipefail
exec /home/junjiechen/miniforge3/envs/chembio/bin/python -B -u /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16_seed142/config_5mer.yaml "$@"
