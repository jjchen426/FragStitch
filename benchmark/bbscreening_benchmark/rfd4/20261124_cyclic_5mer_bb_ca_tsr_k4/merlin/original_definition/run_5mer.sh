#!/usr/bin/env bash
set -euo pipefail
exec /home/junjiechen/miniforge3/envs/chembio/bin/python -B -u /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261124_bbscreening_rfd4_tsr_k4_cyclic/run_prepared.py --config /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261124_bbscreening_rfd4_tsr_k4_cyclic/config_5mer.yaml "$@"
