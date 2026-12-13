#!/usr/bin/env bash
set -euo pipefail
project=/home/junjiechen/work/AFscreening
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
entry="$project/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py"
child=""
stop_sequence() {
  trap '' TERM INT
  if [[ -n "$child" ]]; then
    kill -TERM "$child" 2>/dev/null || true
    wait "$child" || true
  fi
  exit "$1"
}
trap 'stop_sequence 143' TERM
trap 'stop_sequence 130' INT
run_length() {
  local dataset="$1"
  local length="$2"
  local experiment="20261122_bbscreening_rfd4_hotspot_changed_${dataset}"
  local config="$project/method_development/rfdscreening/$experiment/config_rfd4_${length}mer.yaml"
  local log="$project/runs/rfdscreening/$experiment/sequence_${length}mer.log"
  if [[ "$length" == 5 ]]; then
    local condition="20261123_rfd4_hyperparams/${dataset}_5mer_bb_ca_tsr_k16"
    config="$project/method_development/rfdscreening/$condition/config.yaml"
    log="$project/runs/rfdscreening/$condition/sequence.log"
  fi
  "$python" -u -B "$entry" --config "$config" >>"$log" 2>&1 &
  child=$!
  wait "$child"
  child=""
}
if [[ "${1:-}" == "--wait-current-linear" ]]; then
  linear_pid="$2"
  linear_start="$3"
  while "$python" -B -c 'from pathlib import Path; import sys; p=Path("/proc")/sys.argv[1]/"stat"; fields=p.read_text().rsplit(")",1)[1].split() if p.exists() else []; raise SystemExit(0 if fields and fields[0] != "Z" and fields[19] == sys.argv[2] else 1)' "$linear_pid" "$linear_start"; do
    sleep 20
  done
  "$python" -B -c 'from pathlib import Path; import sys,yaml; s=yaml.safe_load(Path(sys.argv[1]).read_text()); raise SystemExit(0 if s.get("stage")=="complete" else "Linear 5mer did not complete; cyclic 5mer remains queued")' "$project/runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/run.yaml"
elif [[ $# == 0 ]]; then
  run_length linear 5
else
  printf 'Usage: %s [--wait-current-linear PID START_TICKS]\n' "$0" >&2
  exit 2
fi
run_length cyclic 5
run_length linear 3
run_length cyclic 3
