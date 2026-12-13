"""Run the four declared single-hotspot sampling conditions with native RFD4."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import yaml


ROOT = Path(__file__).resolve().parents[5]
BENCHMARK = ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
sys.path.insert(0, str(BENCHMARK))
from table_io import timestamp

spec = importlib.util.spec_from_file_location("rfd4_runner", BENCHMARK / "1_run_rfd4.py")
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def prepare(config):
    output = ROOT / config["output"]
    work = output / "_work"
    work.mkdir(parents=True, exist_ok=True)
    source = yaml.safe_load((ROOT / config["source_input"]).read_text())
    selected = {config["hotspot_id"]: source[config["hotspot_id"]]}
    input_path = work / "input.yaml"
    input_path.write_text(yaml.safe_dump(selected, sort_keys=False))
    assert selected[config["hotspot_id"]]["contig"] == "PEP:5-5,/0,A87-162"
    assert Path(selected[config["hotspot_id"]]["input"]).is_file()
    assert config["samples_per_condition"] % config["batch_size"] == 0
    assert len({condition["gpu"] for condition in config["conditions"]}) == len(config["conditions"])
    plans = []
    for condition in config["conditions"]:
        condition_work = work / condition["id"]
        condition_work.mkdir(exist_ok=True)
        condition_input = condition_work / "input.yaml"
        condition_input.write_text(input_path.read_text())
        options = {"root": config["native_root"], "script": str(Path(config["native_root"]) / "run.sh"),
                   "checkpoint_bundle": config["checkpoint_bundle"], "compile_lengths": "auto"}
        if condition["k"] != 16:
            options["bb_ca_tsr_k"] = condition["k"]
        settings = {"rfd4": options, "seed": config["seed"],
                    "samples_per_hotspot": config["samples_per_condition"]}
        raw = output / "results" / condition["id"] / "raw"
        command = runner.build_command(settings, condition_input, raw,
                                       total_length=config["receptor_length"] + config["peptide_length"],
                                       batch_size=config["batch_size"])
        command[2] = str(Path(__file__).with_name("k1_step_capture_trajectory.py"))
        assert condition["nsteps"] % 60 == 0
        factor = condition["nsteps"] // 60
        recycle = [[width * factor, depth] for width, depth in ((5, 6), (10, 5), (5, 4), (10, 3), (20, 2), (10, 1))]
        assert sum(width for width, depth in recycle) == condition["nsteps"]
        if factor != 1:
            command.extend([f"generation.args.nsteps={condition['nsteps']}",
                            "generation.n_recycle_schedule=" + json.dumps(recycle, separators=(",", ":")),
                            f"generation.model.bb_ca.schedule.tail_steps={10 * factor}",
                            f"generation.model.local_latents.schedule.tail_steps={10 * factor}"])
        command.extend([f"generation.args.save_trajectory_every={condition['save_every']}",
                        "generation.args.dump_noisy_trajectories=true"])
        frames = [step for step in range(condition["nsteps"])
                  if step % condition["save_every"] == 0 or step == condition["nsteps"] - 1]
        assert len(frames) == 13
        plans.append({**condition, "command": command, "cwd": config["native_root"],
                      "input": str(condition_input), "raw": str(raw), "recycle_schedule": recycle,
                      "tail_steps": 10 * factor, "snapshot_iterations": frames,
                      "log": str(condition_work / "generation.log")})
    revision = subprocess.check_output(["git", "-C", config["native_root"], "rev-parse", "HEAD"], text=True).strip()
    write_json(output / "settings.json", {**config, "native_git_revision": revision, "plans": plans})
    return output, plans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    output, plans = prepare(config)
    if args.prepare_only:
        print(f"Prepared {len(plans)} conditions at {output}", flush=True)
        return
    state = {"status": "running", "started": timestamp(), "conditions": {}}
    processes = {}
    for plan in plans:
        environment = {**os.environ, "CUDA_VISIBLE_DEVICES": str(plan["gpu"]),
                       "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4"}
        with open(plan["log"], "a") as log:
            process = subprocess.Popen(plan["command"], cwd=plan["cwd"], env=environment,
                                       stdout=log, stderr=subprocess.STDOUT)
        processes[plan["id"]] = process
        state["conditions"][plan["id"]] = {"status": "running", "pid": process.pid,
                                             "started": timestamp(), "log": plan["log"]}
        write_json(output / "run.json", state)
    while processes:
        for name, process in list(processes.items()):
            code = process.poll()
            if code is None:
                continue
            state["conditions"][name].update(status="generated" if code == 0 else "failed",
                                               exit_code=code, finished=timestamp())
            del processes[name]
            print(f"{name}: exit_code={code}", flush=True)
            write_json(output / "run.json", state)
        if processes:
            time.sleep(5)
    failed = any(row["exit_code"] for row in state["conditions"].values())
    state.update(status="failed" if failed else "generated", finished=timestamp())
    write_json(output / "run.json", state)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
