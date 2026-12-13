"""Schedule prepared model jobs with bounded GPU generation and serial CPU analysis."""

from collections import Counter, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import csv
import glob
import os
from pathlib import Path
import queue
import re
import shutil
import signal
import subprocess
import threading
import time

import yaml

from benchmark_common import MODELS, read_csv, timestamp
from gpu_packing import GpuPacking, query_snapshot
from group_archive import archive_group, recover_pending_archives

FIELDS = ("model", "task_id", "gpu", "pid", "started_at", "generation_ended_at",
          "ended_at", "model_returncode", "analysis_returncode", "analysis_complete", "status")


def save_yaml(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(yaml.safe_dump(data, sort_keys=False))
    temporary.replace(path)


def load_manifest(root, model):
    """Normalize historical launcher paths once at the manifest boundary."""
    rows = read_csv(Path(root) / "_work" / model / "tasks.csv")
    for row in rows:
        if not row.get("work_dir"):
            script = Path(row.pop("script_path"))
            owner = script.name.removesuffix(".run.sh").removesuffix(".sh")
            row["work_dir"] = str(script.parent)
            row["log_path"] = str(script.parent / ("model.log" if owner == "run" else f"{owner}.log"))
        log = Path(row["log_path"])
        row["attempts_path"] = row.get("attempts_path") or str(
            Path(row["work_dir"]) / ("generation_attempts.yaml" if log.name == "model.log"
                                      else f"{log.stem}.generation_attempts.yaml"))
        row.pop("script_path", None)
    return rows


def rfd4_group_jobs(job, config):
    """Persist disjoint hotspot owners; existing structures stay in their original directory."""
    samples = config["samples_per_hotspot"]
    gpu_count = len(config["gpus"])
    job["samples_per_hotspot"] = samples
    plan_path = job["work"] / "hotspot_groups.yaml"
    if plan_path.exists():
        plan = yaml.safe_load(plan_path.read_text())
    else:
        if gpu_count == 1:
            return [job]
        command = job["task"]["command"]
        raw = Path(next(arg.split("=", 1)[1] for arg in command if arg.startswith("out_dir=")))
        input_path = Path(next(arg.split("=", 1)[1] for arg in command if arg.startswith("inputs=")))
        ordered_keys = list(yaml.safe_load(input_path.read_text()))
        by_key = {}
        existing, empty = [], []
        existing_remaining = 0
        for path in job["paths"]:
            task = yaml.safe_load(path.read_text())
            key = f"{task['row']['complex_id']}_{task['row']['hotspot_id']}"
            by_key[key] = path
        for key in ordered_keys:
            if key not in by_key:
                continue
            path = by_key[key]
            task = yaml.safe_load(path.read_text())
            matches = [(Path(value), re.fullmatch(task["sample_regex"], Path(value).name))
                       for value in glob.glob(task["generated_glob"], recursive=True)]
            matches = [(value, match) for value, match in matches if match is not None]
            (existing if matches else empty).append((key, path))
            if matches:
                completed = {int(match[1]) for value, match in matches
                             if 0 <= int(match[1]) < samples and value.stat().st_size > 0}
                existing_remaining += samples - len(completed)
        # Add new sites to the original owner when its partial sites leave it underfilled.
        if existing and empty:
            count = min(gpu_count, len(empty) + 1)
            target = (existing_remaining + samples * len(empty) + count - 1) // count
            while existing_remaining < target and len(empty) > count - 1:
                existing.append(empty.pop(0))
                existing_remaining += samples
            order = {key: index for index, key in enumerate(ordered_keys)}
            existing.sort(key=lambda item: order[item[0]])
        groups = [existing] if existing else []
        count = min(gpu_count - len(groups), len(empty))
        for index in range(count):
            groups.append(empty[index * len(empty) // count:(index + 1) * len(empty) // count])
        if len(groups) < 2:
            return [job]
        plan = {"complex_id": job["complex_id"], "raw_dir": str(raw), "groups": []}
        for index, members in enumerate(groups):
            group_id = f"{job['key'][1]}__group{index:02d}"
            work = job["work"]
            output = raw if existing and index == 0 else raw / "shards" / f"{index:02d}"
            overrides = {"out_dir": str(output), "hydra.run.dir": str(work / f"group{index:02d}.hydra"),
                         "subset_to_examples": "[" + ",".join(key for key, _ in members) + "]",
                         "gen_njobs": "1", "job_id": "null", "run_name_": group_id}
            args = [arg for arg in command if arg.split("=", 1)[0] not in overrides]
            args.extend(f"{key}={value}" for key, value in overrides.items())
            plan["groups"].append({"task_id": group_id, "work": str(work),
                                   "paths": [str(path) for _, path in members], "command": args})
        # Save membership first so an interrupted preparation reuses the same owners.
        save_yaml(plan_path, plan)

    jobs = []
    for group in plan["groups"]:
        work = job["work"]
        owner = group["task_id"].rsplit("__", 1)[-1]
        log_path = work / f"{owner}.log"
        attempts_path = work / f"{owner}.generation_attempts.yaml"
        work.mkdir(parents=True, exist_ok=True)
        paths = list(map(Path, group["paths"]))
        first = yaml.safe_load(paths[0].read_text())
        # Keep saved ownership and output locations while refreshing prepared model arguments.
        group_keys = {"out_dir", "hydra.run.dir", "subset_to_examples", "gen_njobs", "job_id", "run_name_"}
        command = [arg for arg in first["command"] if arg.split("=", 1)[0] not in group_keys]
        command.extend(arg for arg in group["command"] if arg.split("=", 1)[0] in group_keys)
        if not any(arg.startswith("run_name_=") for arg in command):
            command.append(f"run_name_={group['task_id']}")
        batch = next(int(arg.split("=", 1)[1]) for arg in command if arg.startswith("batch_size="))
        attempts = yaml.safe_load(attempts_path.read_text()) if attempts_path.exists() else []
        if attempts:
            cap = min(batch, int(attempts[-1]["batch_size"]))
            batch = next(value for value in range(cap, 0, -1) if samples % value == 0)
            command = [f"batch_size={batch}" if arg.startswith("batch_size=") else arg for arg in command]
        group["command"] = command
        for path in paths:
            task = yaml.safe_load(path.read_text())
            key = f"{task['row']['complex_id']}_{task['row']['hotspot_id']}"
            task.update(command=command, execution_group=group["task_id"], batch_size=batch,
                        num_of_batch=samples // batch,
                        generated_glob=str(Path(plan["raw_dir"]) / "**" / f"{key}_*_generated.cif*"))
            save_yaml(path, task)
        first = yaml.safe_load(paths[0].read_text())
        jobs.append({**job, "key": ("rfd4", group["task_id"]), "work": work,
                     "paths": paths, "task": first, "batch_size": batch,
                     "log_path": log_path, "attempts_path": attempts_path})
    save_yaml(plan_path, plan)
    return jobs


def jobs_for(root, model, config, ledger=None, complex_ids=None):
    ledger = {} if ledger is None else ledger
    peptide_length = config["peptide_length"]
    samples = config["samples_per_hotspot"]
    jobs = []
    for row in load_manifest(root, model):
        if complex_ids is not None and row.get("complex_id") not in complex_ids:
            continue
        if row["status"] == "awaiting_crop":
            continue
        work = Path(row["work_dir"])
        paths = ([Path(value) for value in row["analysis_tasks"].split(";") if value]
                 if row.get("analysis_tasks") else [Path(row["task_path"])] if row.get("task_path")
                 else sorted(work.glob("*.task.yaml")))
        if row["status"] != "ready" or not paths:
            raise ValueError(f"Task is not ready: {model}/{row['task_id']}")
        task = yaml.safe_load(paths[0].read_text())
        batch = next((int(arg.split("=", 1)[1]) for arg in task["command"]
                      if arg.startswith("batch_size=")), int(task.get("batch_size", 1 if model == "rfd" else samples)))
        total_length = int(task["row"]["receptor_length"]) + peptide_length
        job = {"key": (model, row["task_id"]), "work": work,
               "log_path": Path(row["log_path"]), "attempts_path": Path(row["attempts_path"]),
               "paths": paths, "task": task, "total_length": total_length,
               "complex_id": task["row"]["complex_id"], "batch_size": batch,
               "samples_per_hotspot": samples}
        grouped = work / "hotspot_groups.yaml"
        record = ledger.get(job["key"], {})
        analysis_only = (str(record.get("model_returncode")) == "0"
                         and record.get("status") in ("generation_complete", "analyzing"))
        eligible = (total_length >= 300 and len(paths) > 1
                    and record.get("status") not in ("complete", "failed"))
        expanded = (rfd4_group_jobs(job, config) if model == "rfd4" and not row.get("analysis_tasks")
                    and not analysis_only
                    and (grouped.exists() or eligible)
                    else [job])
        cap = config.get("rfd4", {}).get("batch_size") if model == "rfd4" else None
        if cap is not None:
            if type(cap) is not int or cap < 1:
                raise ValueError("RFD4 batch_size must be a positive integer")
            for owner in expanded:
                saved = ledger.get(owner["key"], {})
                if saved.get("status") in ("complete", "generation_complete", "analyzing"):
                    continue
                bound = min(cap, owner["batch_size"])
                batch = next(value for value in range(bound, 0, -1) if samples % value == 0)
                if batch < owner["batch_size"]:
                    set_rfd4_batch(owner, batch)
        if len(expanded) > 1 and job["key"] in ledger:
            ledger[job["key"]]["status"] = "partitioned"
        jobs.extend(expanded)
    # Stable sorting keeps the manifest's hotspot order within each protein.
    jobs.sort(key=lambda job: job["total_length"])
    return jobs


def execution_counts(jobs, ledger):
    """Count current execution jobs separately from fully completed protein complexes."""
    states = [ledger.get(job["key"], {}).get("status") for job in jobs]
    by_complex = {}
    for job, status in zip(jobs, states):
        by_complex.setdefault(job["complex_id"], []).append(status)
    return {"execution_jobs": len(jobs), "completed_jobs": states.count("complete"),
            "failed_jobs": states.count("failed"),
            "completed_complexes": sum(all(value == "complete" for value in values)
                                       for values in by_complex.values()),
            "failed_complexes": sum("failed" in values for values in by_complex.values())}


def log_tail(path, offset=0):
    if not path.exists():
        return ""
    with path.open("rb") as handle:
        handle.seek(max(offset, path.stat().st_size - 65536))
        return handle.read().decode("utf-8", errors="replace")


def cuda_oom(text):
    return bool(re.search(r"CUDA(?: error:)? out of memory|CUDA.*OutOfMemoryError", text, re.I))


def has_owned_outputs(job):
    """Inspect every hotspot owned by this process, including RFD companion files."""
    for path in job["paths"]:
        task = yaml.safe_load(path.read_text())
        pattern = task.get("generated_glob")
        if not pattern:
            continue
        patterns = [pattern]
        if job["key"][0] == "rfd" and pattern.endswith(".pdb"):
            patterns.append(pattern[:-4] + ".trb")
            patterns.append(pattern[:-4] + ".trb.gz")
        if any(glob.glob(value, recursive=True) for value in patterns):
            return True
    return False




def active_owner_pid(job, record):
    """Do not archive an orphaned native worker that outlived its controller."""
    command = job["task"]["command"]
    markers = [value for value in command
               if value.split("=", 1)[0].lstrip("+") in ("out_dir", "inference.output_prefix", "hydra.run.dir")]
    bg_input = command[command.index("--run") + 1] if job["key"][0] == "boltzgen" and "--run" in command else None
    bg_group = command[command.index("--group") + 1] if "--group" in command else None
    if not markers and bg_input is None:
        return None
    for path in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            args = path.read_bytes().decode(errors="replace").split("\0")
        except OSError:
            continue
        if any(value in args for value in markers):
            return int(path.parent.name)
        if bg_input is not None and "--run" in args:
            index = args.index("--run")
            if index + 1 >= len(args) or args[index + 1] != bg_input:
                continue
            group = args[args.index("--group") + 1] if "--group" in args and args.index("--group") + 1 < len(args) else None
            if group == bg_group:
                return int(path.parent.name)
    return None


def output_budget_complete(job):
    """Check the saved sample slots without changing invalid-sample accounting."""
    samples = int(job.get("samples_per_hotspot", 100))
    for path in job["paths"]:
        task = yaml.safe_load(path.read_text())
        if not task.get("generated_glob") or not task.get("sample_regex"):
            return False
        slots = []
        for value in glob.glob(task["generated_glob"], recursive=True):
            match = re.fullmatch(task["sample_regex"], Path(value).name)
            if match is not None and Path(value).is_file():
                slots.append(int(match[1]) - int(task.get("sample_offset", 0)))
        if len(slots) != samples or set(slots) != set(range(samples)):
            return False
    return bool(job["paths"])


def archive_root(job, logs):
    """Resolve the run-owned archive location for controllers and direct workers."""
    root = job.get("_runtime_config", {}).get("output_dir") or job["task"].get("row", {}).get("run_root")
    if root:
        return Path(root)
    logs = Path(logs)
    return logs.parent if logs.name == "_work" else logs


def smaller_batch(batch, samples):
    return next((value for value in range(min(batch // 2, samples), 0, -1)
                 if samples % value == 0), None)


def set_rfd4_batch(job, batch):
    """Change execution batch size while retaining replicas and native resume."""
    samples = job.get("samples_per_hotspot", 100)
    command = [f"batch_size={batch}" if arg.startswith("batch_size=") else arg
               for arg in job["task"]["command"]]
    # The pinned native inference config defaults skip_existing to true.
    skip_existing = next((arg.split("=", 1)[1].lower() for arg in reversed(command)
                          if arg.lstrip("+").startswith("skip_existing=")), "true")
    if (f"num_replicates={samples}" not in command or skip_existing != "true"
            or "~skip_existing" in command):
        raise ValueError(f"RFD4 OOM recovery requires {samples} replicas and skip_existing=true")
    if batch < 1 or samples % batch:
        raise ValueError("RFD4 batch size must divide the sample budget")
    if sum(arg.startswith("batch_size=") for arg in command) != 1:
        raise ValueError("Expected one batch_size argument in the RFD4 command")
    for path in job["paths"]:
        task = yaml.safe_load(path.read_text())
        task.update(command=command, batch_size=batch, num_of_batch=samples // batch)
        save_yaml(path, task)
    job["task"].update(command=command, batch_size=batch, num_of_batch=samples // batch)
    job["batch_size"] = batch



def rfd4_batch_history(job):
    """Reuse successful batches for this receptor, preferring the nearest padded length."""
    if job["key"][0] != "rfd4":
        return None
    row = job["task"].get("row", {})
    if not row.get("receptor_cif"):
        return None
    config = job.get("_runtime_config", {})
    root = Path(config.get("output_dir") or row["run_root"]).resolve()
    pattern = config.get("rfd4", {}).get("batch_history_glob")
    roots = {root, *(Path(value).resolve() for value in glob.glob(pattern) if pattern)} if pattern else {root}
    runtime = {"batch_size", "batch_history_glob", "retest_complexes", "retest_on_free_gpus"}
    recipe = {k: v for k, v in config.get("rfd4", {}).items() if k not in runtime}
    memory = config.get("runtime_gpu_memory", {}).get("minimum_total_bytes")

    def padded_length(command, total):
        value = next((arg.split("=", 1)[1] for arg in command if arg.startswith("compile_lengths=")), "null")
        lengths = yaml.safe_load(value)
        return min((int(n) for n in lengths if int(n) >= total), default=total) if lengths else total

    length = padded_length(job["task"]["command"], job["total_length"])
    evidence = []
    for previous in sorted(roots):
        settings = config
        if previous != root:
            path = previous / "settings.yaml"
            if not path.is_file():
                continue
            settings = yaml.safe_load(path.read_text())
            old_recipe = {k: v for k, v in settings.get("rfd4", {}).items() if k not in runtime}
            if (old_recipe != recipe or memory is None
                    or settings.get("runtime_gpu_memory", {}).get("minimum_total_bytes") != memory):
                continue
        work = previous / "_work" / "rfd4" / job["complex_id"]
        tasks = sorted(work.glob("*.task.yaml"))
        if not tasks:
            continue
        old_row = yaml.safe_load(tasks[0].read_text())["row"]
        if (Path(old_row.get("receptor_cif", "")).resolve() != Path(row["receptor_cif"]).resolve()
                or any(old_row.get(key) != row.get(key) for key in
                       ("complex_id", "receptor_length", "retained_ranges", "segments_json"))):
            continue
        total = int(old_row["receptor_length"]) + int(settings["peptide_length"])
        for path in sorted(work.glob("*generation_attempts.yaml")):
            attempts = yaml.safe_load(path.read_text()) or []
            for attempt in attempts:
                # An OOM or an attempt still running is not successful size evidence.
                if (attempt.get("returncode") != 0 or not attempt.get("ended_at")
                        or attempt.get("cuda_oom") or not attempt.get("command")):
                    continue
                batch = attempt.get("batch_size")
                if type(batch) is not int or batch < 1:
                    continue
                evidence.append({"path": str(path), "batch_size": batch,
                                 "padded_length": padded_length(attempt["command"], total),
                                 "ended_at": attempt["ended_at"]})
    if not evidence:
        return None
    source = min(evidence, key=lambda item: (abs(item["padded_length"] - length),
                 item["padded_length"] < length, item["batch_size"]))
    bound = min(job["batch_size"], source["batch_size"])
    samples = job.get("samples_per_hotspot", 100)
    batch = next(value for value in range(bound, 0, -1) if samples % value == 0)
    if batch >= job["batch_size"]:
        return None
    return {"source": source, "previous_batch_size": job["batch_size"],
            "batch_size": batch, "padded_length": length}


def prepare_group_restart(job):
    """Isolate native completion metadata while retaining the explicit output path."""
    if job["key"][0] != "rfd4":
        return
    command = job["task"]["command"]
    if not any(arg.startswith("out_dir=") for arg in command):
        return
    command = [arg for arg in command if arg.split("=", 1)[0].lstrip("+") != "run_name_"]
    command.append(f"run_name_={job['key'][1]}")
    for path in job["paths"]:
        task = yaml.safe_load(path.read_text())
        task["command"] = command
        save_yaml(path, task)
    job["task"]["command"] = command


def resume_rfd4_oom(job, record, logs, *, apply=True):
    if job["key"][0] != "rfd4" or str(record.get("model_returncode", "0")) == "0":
        return False
    path = job.get("attempts_path", job["work"] / "generation_attempts.yaml")
    attempts = yaml.safe_load(path.read_text()) if path.exists() else []
    if attempts:
        oom = attempts[-1].get("cuda_oom", False)
    else:
        errors = re.findall(r"^\S*(?:Error|Exception):[^\n]*", log_tail(job.get("log_path", job["work"] / "model.log")), re.M)
        oom = bool(errors and cuda_oom(errors[-1]))
    batch = smaller_batch(job["batch_size"], job.get("samples_per_hotspot", 100))
    if not oom or batch is None:
        return False
    if not apply:
        return True
    previous = job["batch_size"]
    archived = archive_group(archive_root(job, logs), job, reason="resume_cuda_oom", record=record)
    prepare_group_restart(job)
    set_rfd4_batch(job, batch)
    with job.get("log_path", job["work"] / "model.log").open("a") as output:
        output.write(f"{timestamp()} archived={archived} previous_batch_size={previous} restart_batch_size={batch}\n")
    return True


def runtime_environment(model, config):
    """Scope configured RFD1 CUDA libraries to RFD1 child processes only."""
    runtime = config.get("runtime_environment", {}).get("rfd", {})
    prefixes = list(runtime.get("LD_LIBRARY_PATH_prefix", []))
    environment = os.environ.copy()
    inherited = [part for part in environment.get("LD_LIBRARY_PATH", "").split(":")
                 if part and part not in prefixes]
    libraries = (prefixes if model == "rfd" else []) + inherited
    if libraries:
        environment["LD_LIBRARY_PATH"] = ":".join(libraries)
    else:
        environment.pop("LD_LIBRARY_PATH", None)
    if model == "rfd" and runtime.get("DGLBACKEND"):
        environment["DGLBACKEND"] = runtime["DGLBACKEND"]
    return environment


def generate(job, gpu, events, logs, threads):
    log_path = job.get("log_path", job["work"] / "model.log")
    environment = runtime_environment(job["key"][0], job.get("_runtime_config", {}))
    environment.update(CUDA_VISIBLE_DEVICES=str(gpu), OMP_NUM_THREADS=str(threads),
                       MKL_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    try:
        job["task"] = yaml.safe_load(job["paths"][0].read_text())
        job["batch_size"] = next(
            (int(arg.split("=", 1)[1]) for arg in job["task"]["command"] if arg.startswith("batch_size=")),
            int(job["task"].get("batch_size", job["batch_size"])),
        )
        inherited = rfd4_batch_history(job)
        if inherited:
            set_rfd4_batch(job, inherited["batch_size"])
            with log_path.open("a") as log:
                log.write(f"{timestamp()} inherited_batch={inherited}\n")
        attempts_path = job.get("attempts_path", job["work"] / "generation_attempts.yaml")
        while True:
            attempts = yaml.safe_load(attempts_path.read_text()) if attempts_path.exists() else []
            # Close both handles before moving this attempt into the archive.
            with log_path.open("ab") as output, log_path.open("a") as log:
                offset = log_path.stat().st_size
                attempt = dict(started_at=timestamp(), batch_size=job["batch_size"], gpu=gpu,
                               log_offset=offset, command=job["task"]["command"][:])
                if inherited:
                    attempt["batch_inheritance"] = inherited
                process = subprocess.Popen(job["task"]["command"], cwd=job["task"]["cwd"],
                                           env=environment, stdout=output, stderr=subprocess.STDOUT)
                attempt["pid"] = process.pid
                attempts.append(attempt)
                save_yaml(attempts_path, attempts)
                events.put((job["key"], process.pid))
                log.write(f"{timestamp()} generation started gpu={gpu} pid={process.pid} batch_size={job['batch_size']} log_offset={offset}\n")
                log.flush()
                code = process.wait()
                oom = code != 0 and cuda_oom(log_tail(log_path, offset))
                attempt.update(ended_at=timestamp(), returncode=code, cuda_oom=oom,
                               log_end=log_path.stat().st_size)
                save_yaml(attempts_path, attempts)
                log.write(f"{timestamp()} generation ended returncode={code} cuda_oom={oom}\n")
            if code == 0:
                return 0
            root = archive_root(job, logs)
            archived = archive_group(root, job, reason="cuda_oom" if oom else "generation_failed",
                                     record={"model_returncode": code, "attempt": attempt})
            prepare_group_restart(job)
            stop = job.get("_stop_event")
            if stop is not None and stop.is_set():
                return code
            batch = smaller_batch(job["batch_size"], job.get("samples_per_hotspot", 100))
            if job["key"][0] == "rfd4" and oom:
                if batch is None:
                    return code
                set_rfd4_batch(job, batch)
            else:
                if job.get("_automatic_restarts", 0) >= 1:
                    return code
                job["_automatic_restarts"] = job.get("_automatic_restarts", 0) + 1
            with log_path.open("a") as log:
                log.write(f"{timestamp()} archived={archived} restarting whole owner batch_size={job['batch_size']}\n")
    except Exception as error:
        # A pending archive may already own the old log; never recreate its source.
        print(f"{timestamp()} {job['key']} generation/archive error: {error}", flush=True)
        return 127


def analyze(job, model_code, logs, python, threads, *, analysis_script):
    command = [python, "-B", str(analysis_script),
               "--analyze", *map(str, job["paths"]), "--model-returncode", str(model_code)]
    environment = runtime_environment("analysis", job.get("_runtime_config", {}))
    environment.update(CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=str(threads),
                       MKL_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    with job.get("log_path", job["work"] / "model.log").open("a") as output:
        output.write(f"{timestamp()} analysis started\n")
        output.flush()
        try:
            code = subprocess.run(command, env=environment, stdout=output,
                                  stderr=subprocess.STDOUT).returncode
            complete = code == 0
            for path in job["paths"]:
                task = yaml.safe_load(path.read_text())
                summary_path = Path(task["summary_path"]) if task.get("summary_path") else Path(task["results_dir"]) / "summary.yaml"
                summary = yaml.safe_load(summary_path.read_text()) if summary_path.exists() else {}
                complete = complete and summary.get("status") == "complete_budget"
            output.write(f"{timestamp()} analysis ended returncode={code} complete={complete}\n")
            return code, complete
        except Exception as error:
            output.write(f"{timestamp()} analysis error: {error}\n")
            return 127, False


def resources(root, path, stage, snapshot=None):
    free = shutil.disk_usage(root).free / 1024 ** 3
    if snapshot is not None:
        rows = [[str(gpu), str(device["used"]), str(device["util"])]
                for gpu, device in snapshot["devices"].items()]
    else:
        try:
            result = subprocess.run(["nvidia-smi", "--query-gpu=index,memory.used,utilization.gpu",
                                     "--format=csv,noheader,nounits"], capture_output=True,
                                    text=True, timeout=5, check=True)
            rows = list(csv.reader(result.stdout.splitlines()))
        except (OSError, subprocess.SubprocessError) as error:
            rows = [["unavailable", "", str(error)]]
    header = not path.exists()
    with path.open("a", newline="") as output:
        writer = csv.writer(output)
        if header:
            writer.writerow(["time", "stage", "gpu", "memory_used_MiB", "gpu_utilization_percent", "disk_free_GiB"])
        for gpu, memory, utilization in rows:
            writer.writerow([timestamp(), stage, gpu.strip(), memory.strip(), utilization.strip(), round(free, 3)])
    return free


def occupied_gpus():
    """Observe compute-process ownership without changing other GPU processes."""
    def query(arguments):
        result = subprocess.run(["nvidia-smi", *arguments, "--format=csv,noheader,nounits"],
                                capture_output=True, text=True, timeout=5, check=True)
        return list(csv.reader(result.stdout.splitlines()))

    devices = {uuid.strip(): int(index) for index, uuid in query(["--query-gpu=index,uuid"])}
    return {devices[row[0].strip()] for row in query(["--query-compute-apps=gpu_uuid"])
            if row and row[0].strip() in devices}


def rfd_environment(job, gpus):
    """Check the actual task interpreter before creating any RFD workers."""
    python = job["task"]["command"][0]
    command = [python, "-B", "-c",
               "import torch; "
               "ok = torch.version.cuda is not None and torch.cuda.is_available(); "
               "print(f'PyTorch={torch.__version__} CUDA={torch.version.cuda} available={ok}'); "
               "raise SystemExit(0 if ok else 1)"]
    environment = runtime_environment("rfd", job.get("_runtime_config", {}))
    environment["CUDA_VISIBLE_DEVICES"] = ",".join(map(str, gpus))
    try:
        result = subprocess.run(command, cwd=job["task"]["cwd"], env=environment,
                                capture_output=True, text=True, timeout=30)
        return dict(python=python, returncode=result.returncode,
                    detail=(result.stdout + result.stderr).strip())
    except (OSError, subprocess.SubprocessError) as error:
        return dict(python=python, returncode=127, detail=str(error))


def prepare_rfd_cache(root, job):
    """Initialize the native shared schedule once before parallel GPU workers."""
    shared = root / "_work/rfd/shared"
    shared.mkdir(parents=True, exist_ok=True)
    command = job["task"]["command"] + ["inference.num_designs=0",
                                       f"hydra.run.dir={shared / 'hydra'}"]
    environment = runtime_environment("rfd", job.get("_runtime_config", {}))
    environment.update(CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="4",
                       MKL_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4")
    state_path = shared / "cache_prepare.yaml"
    state = dict(started_at=timestamp(), command=command, cwd=job["task"]["cwd"],
                 status="running", num_designs=0, cpu_threads=4)
    save_yaml(state_path, state)
    with (shared / "cache_prepare.log").open("a") as output:
        output.write(f"{timestamp()} CPU schedule preparation started num_designs=0\n")
        output.flush()
        try:
            process = subprocess.Popen(command, cwd=job["task"]["cwd"], env=environment,
                                       stdout=output, stderr=subprocess.STDOUT)
            state["pid"] = process.pid
            save_yaml(state_path, state)
            code = process.wait()
        except OSError as error:
            output.write(f"{timestamp()} schedule preparation error: {error}\n")
            state["error"] = str(error)
            code = 127
        output.write(f"{timestamp()} CPU schedule preparation ended returncode={code}\n")
    state.update(ended_at=timestamp(), returncode=code, status="complete" if code == 0 else "failed",
                 files=[dict(path=str(path), bytes=path.stat().st_size)
                        for path in sorted((shared / "schedules").glob("*")) if path.is_file()])
    save_yaml(state_path, state)
    return code


def run(config, *, analysis_script):
    """Run prepared jobs under the controller's launcher lock."""
    root = Path(config["output_dir"])
    models = (config["model"],) if config.get("model") else tuple(config.get("models", MODELS))
    work = root / "_work"
    work.mkdir(parents=True, exist_ok=True)
    recover_pending_archives(root)
    logs = work
    ledger_path = work / "taskexecution.csv"
    ledger = {(row["model"], row["task_id"]): row for row in read_csv(ledger_path)} if ledger_path.exists() else {}
    state_path = root / "run.yaml"
    state = (yaml.safe_load(state_path.read_text()) or {}) if state_path.exists() else {}
    state.update(launcher_pid=os.getpid(), launcher_started_at=timestamp(), launcher_directory=str(work))
    state.pop("awaiting_input_complexes", None)
    for model in models:
        detail = state.setdefault("models", {}).setdefault(model, {})
        detail.update(workers=[], execution_status="pending")
    gpus = list(config["gpus"])
    reserve = float(config.get("disk_reserve_GiB", 50))
    threads = int(config.get("cpu_threads", 4))
    policy = config.get("gpu_packing", {})
    rfd_packing = (GpuPacking(policy, gpus, threads)
                   if "rfd" in models and policy.get("enabled", False) else None)
    packing = None
    events, stop = queue.Queue(), threading.Event()
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    signal.signal(signal.SIGINT, lambda *_: stop.set())

    def persist(model, status, pending, active, analyses, free):
        workers = [{"gpu": gpu, "task_id": job["key"][1],
                    "pid": ledger[job["key"]].get("pid", "")}
                   for job, gpu in active.values()]
        state.update(stage=status, current_model=model, updated_at=timestamp(), disk_free_GiB=round(free, 3),
                     disk_reserve_GiB=reserve, pending_jobs=pending, gpu_jobs=workers,
                     analysis_jobs=len(analyses), gpus=gpus, gpu_assignment={model: gpus})
        detail = state.setdefault("models", {}).setdefault(model, {})
        batches = dict(Counter(job["batch_size"] for job in jobs))
        detail.update(batch_size_counts=batches,
                      batch_size=next(iter(batches)) if len(batches) == 1 else "per_task")
        detail.update(execution_status=status, workers=workers, **execution_counts(jobs, ledger))
        if packing is not None:
            state["gpu_packing"] = packing.export()
        temporary = ledger_path.with_suffix(".csv.tmp")
        with temporary.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(ledger.values())
        temporary.replace(ledger_path)
        save_yaml(state_path, state)

    # Only RFD colocates complete owners; the other models retain one owner per GPU.
    with ThreadPoolExecutor(max_workers=rfd_packing.max_workers if rfd_packing else len(gpus)) as generators, ThreadPoolExecutor(max_workers=1) as analyst:
        for model in models:
            packing = rfd_packing if model == "rfd" else None
            if packing is None:
                state.pop("gpu_packing", None)
            records = ledger
            jobs = jobs_for(root, model, config, ledger)
            for job in jobs:
                job["_runtime_config"] = config
                job["_stop_event"] = stop
            if model == "rfd4":
                jobs.sort(key=lambda job: (job["complex_id"] not in config.get("rfd4", {}).get("retest_on_free_gpus", []),
                                           job["total_length"]))
            batches = dict(Counter(job["batch_size"] for job in jobs))
            detail = state.setdefault("models", {}).setdefault(model, {})
            detail.update(batch_size_counts=batches,
                          batch_size=next(iter(batches)) if len(batches) == 1 else "per_task")
            detail.update(complexes=len({job["complex_id"] for job in jobs}),
                          hotspot_tasks=sum(len(job["paths"]) for job in jobs),
                          samples_per_hotspot=config.get("samples_per_hotspot", 100))
            detail["prepared_execution_jobs"] = len(read_csv(root / "_work" / model / "tasks.csv"))
            available, active, analyses = deque(), {}, {}
            pending = deque()
            for job in jobs:
                record = ledger.get(job["key"], {})
                if record.get("status") == "complete":
                    continue
                existing_pid = active_owner_pid(job, record)
                if existing_pid is not None:
                    state["existing_owner"] = {"task_id": job["key"][1], "pid": existing_pid}
                    persist(model, "existing_generation_running", len(pending), {}, {}, shutil.disk_usage(root).free / 1024 ** 3)
                    return 1
                state.pop("existing_owner", None)
                analysis_only = (str(record.get("model_returncode")) == "0" and
                                 (record.get("status") in ("generation_complete", "analyzing")
                                  or (record.get("status") == "failed" and output_budget_complete(job))))
                if analysis_only:
                    record.update(status="analyzing", gpu="", pid="")
                    future = analyst.submit(analyze, job, 0, logs, config["analysis_python"], threads, analysis_script=analysis_script)
                    analyses[future] = job
                else:
                    attempts_path = job.get("attempts_path", job["work"] / "generation_attempts.yaml")
                    interrupted = (has_owned_outputs(job) or attempts_path.exists()
                                   or record.get("status") in ("failed", "generating", "archiving"))
                    if interrupted:
                        if not resume_rfd4_oom(job, record, root):
                            archive_group(root, job, reason="interrupted_owner", record=record)
                            prepare_group_restart(job)
                        job["_automatic_restarts"] = 1
                        ledger.pop(job["key"], None)
                    pending.append(job)
            next_monitor, free = 0.0, shutil.disk_usage(root).free / 1024 ** 3
            if model == "rfd" and pending and not stop.is_set():
                detail["environment"] = rfd_environment(pending[0], gpus)
                if detail["environment"]["returncode"] != 0:
                    persist(model, "blocked_environment", len(pending), active, analyses, free)
                    print(f"RFD generation requires CUDA: {detail['environment']}", flush=True)
                    return 1
                persist(model, "preparing_schedule", len(pending), active, analyses, free)
                if prepare_rfd_cache(root, pending[0]) != 0:
                    persist(model, "schedule_preparation_failed", len(pending), active, analyses, free)
                    return 1
            while pending or active or analyses:
                changed = False
                if packing is not None:
                    while not events.empty():
                        key, pid = events.get_nowait()
                        ledger[key]["pid"] = pid
                        packing.set_pid(key, pid)
                        changed = True
                if time.monotonic() >= next_monitor:
                    if packing is not None:
                        try:
                            snapshot = query_snapshot()
                            packing.refresh(snapshot)
                            free = resources(root, work / "resources.csv", model, snapshot=snapshot)
                            packing.log_processes(work / "process_resources.csv", timestamp(), model)
                            state["external_busy_gpus"] = sorted(gpu for gpu, pids in packing.external.items() if pids)
                            state.pop("gpu_query_error", None)
                        except (OSError, subprocess.SubprocessError, ValueError, KeyError) as error:
                            packing.fail_query(error)
                            state["gpu_query_error"] = str(error)
                        next_monitor = time.monotonic() + packing.interval
                    else:
                        free = resources(root, work / "resources.csv", model)
                        try:
                            occupied = occupied_gpus()
                            state.pop("gpu_query_error", None)
                        except (OSError, subprocess.SubprocessError) as error:
                            occupied = set(gpus)
                            state["gpu_query_error"] = str(error)
                        active_gpus = {gpu for _, gpu in active.values()}
                        available = deque(gpu for gpu in gpus if gpu not in occupied | active_gpus)
                        state["external_busy_gpus"] = sorted(occupied - active_gpus)
                        next_monitor = time.monotonic() + 30
                    changed = True
                free = shutil.disk_usage(root).free / 1024 ** 3
                while pending and free >= reserve and not stop.is_set():
                    if packing is not None:
                        choice = None
                        for index, candidate in enumerate(pending):
                            gpu = packing.choose(candidate)
                            if gpu is not None:
                                choice = (index, candidate, gpu)
                                break
                        if choice is None:
                            break
                        index, job, gpu = choice
                        # Reserve the actual pending execution setting, including saved OOM reductions.
                        task = yaml.safe_load(job["paths"][0].read_text())
                        batch = next((int(arg.split("=", 1)[1]) for arg in task["command"]
                                      if arg.startswith("batch_size=")), int(task.get("batch_size", job["batch_size"])))
                        job["task"], job["batch_size"] = task, batch
                        gpu = packing.choose(job)
                        if gpu is None:
                            continue
                        packing.reserve(job, gpu)
                        del pending[index]
                    else:
                        if not available:
                            break
                        job, gpu = pending.popleft(), available.popleft()
                    state["generation_started"] = True
                    ledger[job["key"]] = dict.fromkeys(FIELDS, "")
                    ledger[job["key"]].update(model=model, task_id=job["key"][1], gpu=gpu,
                                               started_at=timestamp(), status="generating")
                    future = generators.submit(generate, job, gpu, events, logs, threads)
                    active[future] = (job, gpu)
                    changed = True
                while not events.empty():
                    key, pid = events.get_nowait()
                    ledger[key]["pid"] = pid
                    if packing is not None:
                        packing.set_pid(key, pid)
                    changed = True
                for future in [item for item in active if item.done()]:
                    job, gpu = active.pop(future)
                    code = future.result()
                    if packing is not None:
                        packing.finish(job, code)
                    next_monitor = 0.0
                    ledger[job["key"]].update(generation_ended_at=timestamp(), model_returncode=code,
                                               status="analyzing" if code == 0 else "failed")
                    if code == 0:
                        analysis = analyst.submit(analyze, job, code, logs, config["analysis_python"], threads, analysis_script=analysis_script)
                        analyses[analysis] = job
                    else:
                        ledger[job["key"]].update(ended_at=timestamp(), analysis_complete=False)
                    changed = True
                for future in [item for item in analyses if item.done()]:
                    job = analyses.pop(future)
                    code, complete = future.result()
                    record = ledger[job["key"]]
                    record.update(ended_at=timestamp(), analysis_returncode=code, analysis_complete=complete,
                                  status="complete" if str(record["model_returncode"]) == "0" and code == 0 and complete else "failed")
                    if (record["status"] == "failed" and str(record["model_returncode"]) == "0"
                            and not output_budget_complete(job)):
                        archive_group(root, job, reason="incomplete_output_budget", record=record)
                        prepare_group_restart(job)
                        if job.get("_automatic_restarts", 0) < 1 and not stop.is_set():
                            job["_automatic_restarts"] = job.get("_automatic_restarts", 0) + 1
                            record.clear()
                            record.update(dict.fromkeys(FIELDS, ""))
                            record.update(model=job["key"][0], task_id=job["key"][1], status="pending")
                            pending.append(job)
                    changed = True
                status = ("stopping" if stop.is_set() else "waiting_disk" if free < reserve
                          else "waiting_gpu" if pending and not active and not available else "running")
                if changed:
                    persist(model, status, len(pending), active, analyses, free)
                if stop.is_set() and not active and not analyses:
                    persist(model, "paused", len(pending), active, analyses, free)
                    return 130
                futures = [*active, *analyses]
                if futures:
                    wait(futures, timeout=1, return_when=FIRST_COMPLETED)
                elif pending:
                    stop.wait(1)
            failed = any(ledger[job["key"]]["status"] == "failed" for job in jobs)
            persist(model, "failed_requires_resolution" if failed else "stage_complete", 0, {}, {}, free)
            if failed:
                return 1
            awaiting = sorted({row["complex_id"] for row in read_csv(root / "_work" / model / "tasks.csv")
                               if row["status"] == "awaiting_crop"})
            if awaiting:
                state["awaiting_input_complexes"] = awaiting
                persist(model, "waiting_for_inputs", 0, {}, {}, free)
                return 1
        complete = all(state["models"].get(model, {}).get("execution_status") == "stage_complete"
                       for model in config.get("models", models))
        state.update(stage="complete" if complete else "paused", updated_at=timestamp(),
                     gpu_jobs=[], analysis_jobs=0, gpu_assignment={})
        if complete:
            state["completed_at"] = timestamp()
        else:
            state.pop("completed_at", None)
        save_yaml(state_path, state)
    return 0
