"""Run prepared controlled tasks without rebuilding their batches or groups."""
import argparse
import fcntl
import json
from pathlib import Path
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--config", type=Path, required=True)
args = parser.parse_args()
project = Path(__file__).resolve().parents[5]
shared = project / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
sys.path.insert(0, str(shared))
import run_benchmark as runner
import scheduler

def keep_control_batch(batch, samples):
    """Keep the successful control batch fixed, including after an OOM."""
    return None

scheduler.smaller_batch = keep_control_batch

config = runner.read_config(args.config)
root = Path(config["output_dir"])
with (root / "_work/launcher.lock").open("a") as lock:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    runner.validate_task_inputs(root, ["rfd4"], mapping_path=Path(config["inputs_dir"]) / "hotspots_mapping.csv")
    saved = json.loads((root / "_work/control_execution.json").read_text())
    expected = {row["task_id"]: row["k4_command"] for row in saved["owners"]}
    for job in scheduler.jobs_for(root, "rfd4", config, ledger={}):
        if job["task"]["command"] != expected[job["key"][1]]:
            raise ValueError("Prepared command differs from the recorded controlled command")
    raise SystemExit(scheduler.run(config, analysis_script=shared / "analysis.py"))
