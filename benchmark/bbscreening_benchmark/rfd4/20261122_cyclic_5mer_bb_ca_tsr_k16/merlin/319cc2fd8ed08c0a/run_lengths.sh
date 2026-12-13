#!/usr/bin/env bash
set -euo pipefail
cd /home/tiger/work/rfdscreening_update_20261119/AFscreening
child=""
stop_sequence() { trap "" TERM INT; if [[ -n "$child" ]]; then kill -TERM "$child" 2>/dev/null || true; wait "$child" || true; fi; exit "$1"; }
trap 'stop_sequence 143' TERM
trap 'stop_sequence 130' INT
echo "Waiting for the preserved cyclic 5mer run and its archive supervisor."
while true; do
  if /home/tiger/miniforge3/envs/analysis/bin/python -B -c 'import pathlib,sys,json,yaml,datetime
state_path,config_path,supervisor_pid,controller_pid,status_path=sys.argv[1:]
def active(pid,kind):
 p=pathlib.Path("/proc")/pid
 try:
  return p.exists() and p.joinpath("stat").read_text().split()[2]!="Z" and kind.encode() in p.joinpath("cmdline").read_bytes() and config_path.encode() in p.joinpath("cmdline").read_bytes()
 except FileNotFoundError:return False
def save(status,detail):
 pathlib.Path(status_path).write_text(json.dumps({"status":status,"updated_at":datetime.datetime.now().astimezone().isoformat(),"preserved_5mer_supervisor_pid":int(supervisor_pid),"preserved_5mer_controller_pid":int(controller_pid),"detail":detail},indent=2))
s=yaml.safe_load(pathlib.Path(state_path).read_text()) or {}
if active(controller_pid,"run_benchmark.py"):
 save("waiting_5mer_completion",{"stage":s.get("stage"),"completed_jobs":s.get("models",{}).get("rfd4",{}).get("completed_jobs")});raise SystemExit(75)
m=s.get("models",{}).get("rfd4",{})
ready=s.get("stage")=="complete" and m.get("execution_status")=="stage_complete" and m.get("hotspot_tasks")==78 and m.get("failed_jobs",0)==0 and m.get("completed_jobs")==m.get("execution_jobs") and not s.get("gpu_jobs") and s.get("analysis_jobs",0)==0 and s.get("pending_jobs")==0
if not ready:
 save("blocked_5mer_not_successful",{"stage":s.get("stage"),"execution_status":m.get("execution_status"),"failed_jobs":m.get("failed_jobs")});raise SystemExit(1)
if active(supervisor_pid,"merlin_supervise.py"):
 save("waiting_5mer_archive_exit",{"supervisor_pid":int(supervisor_pid)});raise SystemExit(75)
save("starting_3mer_original_allocation",{"3mer_hotspots":78,"later_lengths":[4,6,7,8],"later_hotspots_per_length":176})
print("Current 5mer completed successfully and its archive supervisor exited.",flush=True)
' /home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16/run.yaml /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_5mer.yaml 259830 259831 /home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/_work/future_length_queue.json; then
    break
  else
    rc=$?
    if [ "$rc" -ne 75 ]; then
      echo "Current 5mer did not complete successfully; later lengths remain stopped." >&2
      exit "$rc"
    fi
  fi
  sleep 30
done
echo "Starting cyclic RFD4 3mer"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_3mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting cyclic RFD4 4mer"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_4mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting cyclic RFD4 6mer"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_6mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting cyclic RFD4 7mer"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_7mer.yaml &
child=$!
wait "$child"
child=""
echo "Starting cyclic RFD4 8mer"
/home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/merlin_supervise.py --archive-root /home/tiger/work/rfdscreening_update_20261119 --hdfs-dir hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic --label rfd4 --interval-seconds 3600 --staging-dir /home/tiger/cyclic-bootstrap-downloads/snapshots -- /home/tiger/miniforge3/envs/analysis/bin/python -B -u /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config /home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/config_8mer.yaml &
child=$!
wait "$child"
child=""
