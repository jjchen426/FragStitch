#!/usr/bin/env bash
set -euo pipefail
cd /home/tiger/work/rfdscreening_update_20261119/AFscreening
child=""
stop_sequence() { trap "" TERM INT; if [[ -n "$child" ]]; then kill -TERM "$child" 2>/dev/null || true; wait "$child" || true; fi; exit "$1"; }
trap 'stop_sequence 143' TERM
trap 'stop_sequence 130' INT
echo "Waiting for the existing linear5mer and its archive supervisor;5mer is not relaunched."
while true; do
  if /home/tiger/miniforge3/envs/analysis/bin/python -B -c 'import pathlib,sys,json,yaml
record=json.loads(pathlib.Path(sys.argv[1]).read_text());state=yaml.safe_load(pathlib.Path(sys.argv[2]).read_text()) or {}
def live(pid,start_ticks=None):
 p=pathlib.Path('"'"'/proc'"'"')/str(pid)
 try:
  fields=p.joinpath('"'"'stat'"'"').read_text().split()
  return fields[2]!='"'"'Z'"'"' and (start_ticks is None or fields[21]==str(start_ticks))
 except (FileNotFoundError,ProcessLookupError):return False
old=record['"'"'preserved_5mer_supervisor'"'"']
if live(old['"'"'pid'"'"'],old['"'"'start_ticks'"'"']):raise SystemExit(75)
pid=state.get('"'"'launcher_pid'"'"')
if pid and live(pid):raise SystemExit(75)
d=state.get('"'"'models'"'"',{}).get('"'"'rfd4'"'"',{})
assert state.get('"'"'stage'"'"')=='"'"'complete'"'"','"'"'Existing5mer did not complete successfully: '"'"'+str(state.get('"'"'stage'"'"'))
assert d.get('"'"'execution_status'"'"')=='"'"'stage_complete'"'"' and d.get('"'"'failed_jobs'"'"',0)==0,'"'"'Existing5mer has failed jobs'"'"'
assert d.get('"'"'completed_jobs'"'"')==d.get('"'"'execution_jobs'"'"') and d.get('"'"'hotspot_tasks'"'"')==143,'"'"'Existing5mer is incomplete'"'"'
assert state.get('"'"'pending_jobs'"'"')==0 and not state.get('"'"'gpu_jobs'"'"') and not state.get('"'"'analysis_jobs'"'"',0),'"'"'Existing5mer still has work'"'"'
print('"'"'Existing5mer succeeded and its archive supervisor exited. Starting preserved3mer, then merged4/6/7/8mer.'"'"',flush=True)
' /home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/_work/future_length_migration.json /home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/run.yaml; then
    break
  else
    rc=$?
    if [ "$rc" -ne 75 ]; then
      echo "Existing5mer stopped or failed; later lengths were not started." >&2
      exit "$rc"
    fi
  fi
  sleep 30
done
echo "Starting linear RFD4 3mer (143 hotspots)"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/config_3mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting linear RFD4 4mer (368 hotspots)"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/config_4mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting linear RFD4 6mer (368 hotspots)"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/config_6mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting linear RFD4 7mer (368 hotspots)"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/config_7mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting linear RFD4 8mer (368 hotspots)"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/config_8mer.yaml &
child=$!
wait "$child"
child=""
