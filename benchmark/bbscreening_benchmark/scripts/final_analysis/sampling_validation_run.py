"""Run a declared five-target RFD4 parameter matrix with one process per GPU."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
BENCHMARK = HERE.parent / "benchmark_model"
sys.path.insert(0, str(BENCHMARK))
from table_io import timestamp

spec = importlib.util.spec_from_file_location("rfd4_runner", BENCHMARK / "1_run_rfd4.py")
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n")
    temporary.replace(path)


def step_overrides(steps):
    if steps % 60 or steps < 60:
        raise ValueError("This experiment scales the native 60-step grid by an integer.")
    if steps == 60:
        return []
    factor = steps // 60
    schedule = [[width * factor, depth] for width, depth in
                ((5, 6), (10, 5), (5, 4), (10, 3), (20, 2), (10, 1))]
    return [f"generation.args.nsteps={steps}",
            "generation.n_recycle_schedule=" + json.dumps(schedule, separators=(",", ":")),
            f"generation.model.bb_ca.schedule.tail_steps={10 * factor}",
            f"generation.model.local_latents.schedule.tail_steps={10 * factor}"]


def prepare(config_path):
    config = yaml.safe_load(config_path.read_text())
    output = (config_path.parent / config["output_dir"]).resolve()
    source = (config_path.parent / config["source_dir"]).resolve()
    inputs = output / "_work/inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    jobs = []
    for target, hotspot in config["targets"].items():
        with np.load(source / target / "complete_rmsd.npz", allow_pickle=False) as bundle:
            metadata = json.loads(str(bundle["metadata_json"]))
            index = bundle["hotspot_id"].tolist().index(hotspot)
            task_path = Path(metadata["task_paths"][index])
        task = yaml.safe_load(task_path.read_text())
        source_input = next(value.split("=", 1)[1] for value in task["command"] if value.startswith("inputs="))
        key = f"{target}_{hotspot}"
        selection = {key: yaml.safe_load(Path(source_input).read_text())[key]}
        input_path = inputs / f"{key}.yaml"
        input_path.write_text(yaml.safe_dump(selection, sort_keys=False))
        length = int(task["row"]["receptor_length"])
        batch = runner.choose_batch_size(length, samples_per_hotspot=config["samples"])
        for condition in config["conditions"]:
            work = output / "_work" / condition["id"] / target
            raw = output / "results" / condition["id"] / target / "raw"
            options = {"root": config["native_root"], "script": str(Path(config["native_root"]) / "run.sh"),
                       "checkpoint_bundle": config["checkpoint_bundle"], "compile_lengths": "auto"}
            if condition["k"] != 16:
                options["bb_ca_tsr_k"] = condition["k"]
            settings = {"rfd4": options, "seed": config["seed"], "samples_per_hotspot": config["samples"]}
            command = runner.build_command(settings, input_path, raw,
                                           total_length=length + config["peptide_length"], batch_size=batch)
            command = [f"hydra.run.dir={work / 'hydra'}" if value.startswith("hydra.run.dir=") else value
                       for value in command]
            command.append("skip_existing=false")
            if condition["sigma"] != 3:
                command.append(f"generation.model.bb_ca.simulation_step_params.tsr_sigma={condition['sigma']}")
            command.extend(step_overrides(condition["steps"]))
            jobs.append({"condition": condition["id"], "target": target, "hotspot": hotspot,
                         "task_yaml": str(task_path), "raw_dir": str(raw), "k": condition["k"],
                         "sigma": condition["sigma"], "steps": condition["steps"], "samples": config["samples"],
                         "batch_size": batch, "receptor_length": length, "command": command,
                         "cwd": config["native_root"], "log": str(work / "generation.log")})
    # Long jobs enter first to avoid leaving one expensive job at the queue tail.
    jobs.sort(key=lambda job: (-job["steps"] * job["receptor_length"] ** 2, job["condition"], job["target"]))
    manifest = output / "jobs.json"
    if manifest.exists() and json.loads(manifest.read_text()) != jobs:
        raise ValueError("Existing jobs differ; use a new output directory for changed conditions.")
    write_json(manifest, jobs)
    revision = subprocess.check_output(["git", "-C", config["native_root"], "rev-parse", "HEAD"], text=True).strip()
    write_json(output / "settings.json", {**config, "native_git_revision": revision, "source_config": str(config_path)})
    return config, output, jobs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    config, output, jobs = prepare(args.config.resolve())
    if args.prepare_only:
        print(f"Prepared {len(jobs)} jobs: {output / 'jobs.json'}", flush=True)
        return
    state_path = output / "run.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else {"jobs": {}, "started": timestamp()}
    pending = [job for job in jobs if state["jobs"].get(job["condition"] + "/" + job["target"], {}).get("status") != "complete"]
    for job in pending:
        if Path(job["raw_dir"]).exists():
            raise RuntimeError(f"Partial output requires an explicit fresh replay: {job['raw_dir']}")
    running = {}
    state["status"] = "running"
    while pending or running:
        for gpu in config["gpus"]:
            if gpu in running or not pending:
                continue
            if shutil.disk_usage(output).free < 50 * 1024 ** 3:
                raise RuntimeError("Less than 50 GiB free disk space.")
            job = pending.pop(0)
            key = job["condition"] + "/" + job["target"]
            raw = Path(job["raw_dir"])
            if raw.exists():
                raise RuntimeError(f"Partial output requires an explicit fresh replay: {raw}")
            log_path = Path(job["log"])
            log_path.parent.mkdir(parents=True, exist_ok=True)
            environment = {**os.environ, "CUDA_VISIBLE_DEVICES": str(gpu), "OPENBLAS_NUM_THREADS": "1",
                           "OMP_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "PYTHONDONTWRITEBYTECODE": "1"}
            with log_path.open("a") as log:
                process = subprocess.Popen(job["command"], cwd=job["cwd"], env=environment,
                                           stdout=log, stderr=subprocess.STDOUT)
            state["jobs"][key] = {"status": "running", "gpu": gpu, "pid": process.pid, "started": timestamp()}
            running[gpu] = (process, job)
            write_json(state_path, state)
            print(f"START gpu={gpu} {key} batch={job['batch_size']}", flush=True)
        for gpu, (process, job) in list(running.items()):
            code = process.poll()
            if code is None:
                continue
            key = job["condition"] + "/" + job["target"]
            count = len(list(Path(job["raw_dir"]).rglob(f"{job['target']}_{job['hotspot']}_*_generated.cif*")))
            success = code == 0 and count == job["samples"]
            state["jobs"][key].update(status="complete" if success else "failed", exit_code=code,
                                      structures=count, finished=timestamp())
            del running[gpu]
            print(f"DONE gpu={gpu} {key} code={code} structures={count}", flush=True)
        state["updated"] = timestamp()
        write_json(state_path, state)
        if pending or running:
            time.sleep(5)
    state["status"] = "complete" if all(row["status"] == "complete" for row in state["jobs"].values()) else "failed"
    write_json(state_path, state)
    if state["status"] != "complete":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
