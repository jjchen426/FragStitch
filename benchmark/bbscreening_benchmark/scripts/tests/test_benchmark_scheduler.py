"""Exercise explicit scheduling, flat ownership and resume without model processes."""

import csv
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
SPEC = importlib.util.spec_from_file_location("benchmark_scheduler", HERE / "benchmark_model/scheduler.py")
scheduler = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(scheduler)


class SchedulerTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.config = {"output_dir": str(self.root), "analysis_python": "test-python",
                       "final_dir": str(self.root / "final"), "seed": 42, "samples_per_hotspot": 100,
                       "models": list(scheduler.MODELS),
                       "gpus": [0], "disk_reserve_GiB": 0, "peptide_length": 5}
        self.rows = {model: [] for model in scheduler.MODELS}
        for model in scheduler.MODELS:
            self.manifest(model)

    def manifest(self, model):
        path = self.root / "_work" / model / "tasks.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=("task_id", "complex_id", "status",
                                    "work_dir", "log_path", "attempts_path", "script_path", "task_path", "analysis_tasks"))
            writer.writeheader()
            writer.writerows(self.rows[model])

    def task(self, model, name="target", hotspot="A108", length=100):
        work = self.root / "_work" / model / name
        work.mkdir(parents=True, exist_ok=True)
        log = work / (f"{hotspot}.log" if model == "rfd" else "model.log")
        task = {"command": ["model-python", "run.py", "batch_size=100"],
                "cwd": str(self.root), "row": {"receptor_length": length, "complex_id": name,
                                              "hotspot_id": hotspot}}
        path = work / f"{hotspot}.task.yaml"
        path.write_text(yaml.safe_dump(task))
        task_id = f"{name}_{hotspot}" if model == "rfd" else name
        self.rows[model].append({"task_id": task_id, "complex_id": name, "status": "ready",
                                 "work_dir": str(work), "log_path": str(log),
                                 "task_path": str(path), "analysis_tasks": ""})
        self.manifest(model)
        return {"key": (model, task_id), "work": work, "paths": [path], "task": task,
                "total_length": length + 5, "complex_id": name, "batch_size": 100,
                "log_path": log}

    def run_mocked(self, generate, analyze, occupied=None, only_model=None):
        config = dict(self.config)
        if only_model:
            config["model"] = only_model

        def analyze_selected(*args, analysis_script):
            self.assertEqual(analysis_script, HERE / "benchmark_model/analysis.py")
            return analyze(*args)

        with (patch.object(scheduler, "generate", side_effect=generate),
              patch.object(scheduler, "analyze", side_effect=analyze_selected),
              patch.object(scheduler, "occupied_gpus", side_effect=occupied or (lambda: set())),
              patch.object(scheduler.time, "monotonic", side_effect=iter(range(0, 100000, 31))),
              patch.object(scheduler, "resources", return_value=100),
              patch.object(scheduler.signal, "signal")):
            return scheduler.run(config, analysis_script=HERE / "benchmark_model/analysis.py")

    def test_independent_rfd4_run_needs_no_other_model_tasks(self):
        job = self.task("rfd4")
        for model in ("boltzgen", "rfd"):
            (self.root / "_work" / model / "tasks.csv").unlink()
        self.config.update(models=["rfd4"], gpus=list(range(8)))
        inputs = self.root / "_work/inputs"
        inputs.mkdir()
        (inputs / "hotspots_mapping.csv").write_text("complex_id,hotspot_id\ntarget,A108\n")
        native = job["work"] / "input.yaml"
        native.write_text("target_A108: {}\n")
        job["task"]["command"].append(f"inputs={native}")
        job["paths"][0].write_text(yaml.safe_dump(job["task"]))
        generated = []
        self.assertEqual(self.run_mocked(lambda job, *_: generated.append(job["key"]) or 0,
                                        lambda *_: (0, True), only_model="rfd4"), 0)
        state = yaml.safe_load((self.root / "run.yaml").read_text())
        self.assertEqual(state["stage"], "complete")
        self.assertEqual(list(state["models"]), ["rfd4"])
        self.assertEqual(generated, [("rfd4", "target")])
        self.assertEqual(state["gpus"], list(range(8)))
        for model in ("boltzgen", "rfd"):
            self.assertFalse((self.root / "_work" / model / "tasks.csv").exists())

    def test_job_size_uses_explicit_peptide_length(self):
        for model in scheduler.MODELS:
            self.task(model)
        self.config["peptide_length"] = 9
        for model in scheduler.MODELS:
            jobs = scheduler.jobs_for(self.root, model, self.config)
            self.assertEqual([job["total_length"] for job in jobs], [109])

    def test_legacy_manifest_paths_are_normalized_at_one_boundary(self):
        for model, filename, log, attempts in (
                ("rfd4", "run.sh", "model.log", "generation_attempts.yaml"),
                ("boltzgen", "group02.run.sh", "group02.log", "group02.generation_attempts.yaml"),
                ("rfd", "A108.sh", "A108.log", "A108.generation_attempts.yaml")):
            with self.subTest(model=model):
                job = self.task(model)
                row = self.rows[model][0]
                row.pop("work_dir")
                row.pop("log_path")
                row["script_path"] = str(job["work"] / filename)
                self.manifest(model)
                normalized = scheduler.load_manifest(self.root, model)[0]
                self.assertEqual(normalized["work_dir"], str(job["work"]))
                self.assertEqual(normalized["log_path"], str(job["work"] / log))
                self.assertEqual(normalized["attempts_path"], str(job["work"] / attempts))
                self.assertNotIn("script_path", normalized)
                self.assertFalse((job["work"] / filename).exists())

    def test_single_model_run_keeps_rfd_paused(self):
        for model in scheduler.MODELS:
            self.task(model)
        paused = {"execution_status": "paused", "completed_jobs": 8, "workers": []}
        (self.root / "run.yaml").write_text(yaml.safe_dump({
            "stage": "paused", "models": {"rfd": paused},
        }))
        generated = []

        def generate(job, *_):
            generated.append(job["key"])
            return 0

        with patch.object(scheduler, "rfd_environment") as environment:
            self.assertEqual(self.run_mocked(generate, lambda *_: (0, True),
                                            only_model="boltzgen"), 0)
        environment.assert_not_called()
        self.assertEqual(generated, [("boltzgen", "target")])
        state = yaml.safe_load((self.root / "run.yaml").read_text())
        self.assertEqual(state["models"]["rfd"], paused)
        self.assertEqual(state["models"]["boltzgen"]["execution_status"], "stage_complete")
        self.assertEqual(state["stage"], "paused")

    def test_single_model_config_needs_no_models_list_or_settings_file(self):
        self.task("rfd4")
        self.config.pop("models")
        self.config["model"] = "rfd4"
        self.assertFalse((self.root / "settings.yaml").exists())
        self.assertEqual(self.run_mocked(lambda *_: 0, lambda *_: (0, True)), 0)
        self.assertEqual(yaml.safe_load((self.root / "run.yaml").read_text())["stage"], "complete")


    def test_explicit_analysis_paths_keep_existing_group_ownership(self):
        first = self.task("rfd4", "old_group")
        second = self.task("rfd4", "other_hotspot")
        (first["work"] / "hotspot_groups.yaml").write_text("groups: []\n")
        paths = [first["paths"][0], second["paths"][0]]
        originals = [path.read_bytes() for path in paths]
        self.rows["rfd4"] = [{**self.rows["rfd4"][0], "analysis_tasks": ";".join(map(str, paths))}]
        self.manifest("rfd4")
        with patch.object(scheduler, "rfd4_group_jobs") as expand:
            jobs = scheduler.jobs_for(self.root, "rfd4", self.config)
        expand.assert_not_called()
        self.assertEqual(jobs[0]["paths"], paths)
        self.assertEqual([path.read_bytes() for path in paths], originals)

    def test_boltzgen_groups_are_loaded_at_stage_transition_with_independent_owners(self):
        self.task("rfd4", "first_stage")
        grouped = [self.task("boltzgen", hotspot=hotspot) for hotspot in ("A108", "A109")]
        self.rows["boltzgen"] = [{**self.rows["boltzgen"][0], "task_path": "",
                                  "analysis_tasks": ";".join(str(job["paths"][0]) for job in grouped)}]
        self.manifest("boltzgen")
        generated = []

        def generate(job, *_):
            if job["key"][0] == "rfd4":
                self.rows["boltzgen"] = []
                for index, group in enumerate(grouped):
                    group_id = f"group{index:02d}"
                    task = group["task"]
                    task["command"] = ["model-python", "run.py", "--run", str(group["work"] / "input.yaml"),
                                       "--group", group_id]
                    group["paths"][0].write_text(yaml.safe_dump(task))
                    self.rows["boltzgen"].append({"task_id": f"target__{group_id}", "complex_id": "target",
                        "status": "ready", "script_path": str(group["work"] / f"{group_id}.run.sh"),
                        "analysis_tasks": str(group["paths"][0])})
                self.manifest("boltzgen")
            else:
                generated.append(job)
            return 0

        self.assertEqual(self.run_mocked(generate, lambda *_: (0, True)), 0)
        self.assertEqual([job["key"][1] for job in generated], ["target__group00", "target__group01"])
        self.assertEqual([job["paths"] for job in generated], [group["paths"] for group in grouped])
        self.assertEqual([job["log_path"].name for job in generated], ["group00.log", "group01.log"])
        self.assertEqual([job["attempts_path"].name for job in generated],
                         ["group00.generation_attempts.yaml", "group01.generation_attempts.yaml"])
        self.assertEqual([job["task"]["command"][-1] for job in generated], ["group00", "group01"])
        detail = yaml.safe_load((self.root / "run.yaml").read_text())["models"]["boltzgen"]
        self.assertEqual((detail["execution_jobs"], detail["completed_jobs"], detail["complexes"],
                          detail["completed_complexes"], detail["hotspot_tasks"]), (2, 2, 1, 1, 2))


    def test_flat_groups_preserve_disjoint_owners_and_oom_updates_one_group(self):
        self.config.update(gpus=[2, 5], samples_per_hotspot=12)
        work = self.root / "_work/rfd4/target"
        work.mkdir()
        raw = self.root / "raw"
        input_path = work / "input.yaml"
        keys = [f"target_A{index}" for index in range(3)]
        input_path.write_text(yaml.safe_dump(dict.fromkeys(keys, {}), sort_keys=False))
        command = ["model-python", "run.py", f"inputs={input_path}", f"out_dir={raw}",
                   "batch_size=12", "num_replicates=12", "skip_existing=true", "seed=73"]
        paths = []
        for index, key in enumerate(keys):
            path = work / f"A{index}.task.yaml"
            path.write_text(yaml.safe_dump({"command": command, "cwd": str(self.root),
                "row": {"complex_id": "target", "hotspot_id": f"A{index}", "receptor_length": 400},
                "generated_glob": str(raw / f"{key}_*_generated.cif"), "sample_regex": rf"{key}_(\d+)_generated.cif"}))
            paths.append(path)
        job = {"key": ("rfd4", "target"), "complex_id": "target", "work": work,
               "paths": paths, "task": yaml.safe_load(paths[0].read_text()), "batch_size": 12}
        jobs = scheduler.rfd4_group_jobs(job, self.config)
        self.assertEqual(len(jobs), 2)
        self.assertEqual({path for group in jobs for path in group["paths"]}, set(paths))
        self.assertEqual(sum(len(group["paths"]) for group in jobs), len(paths))
        self.assertEqual({group["work"] for group in jobs}, {work})
        self.assertEqual(len({group["log_path"] for group in jobs}), 2)
        self.assertFalse((work / "groups").exists())
        others = {path: path.read_bytes() for group in jobs[1:]
                  for path in group["paths"]}
        scheduler.set_rfd4_batch(jobs[0], 6)
        self.assertIn("batch_size=6", jobs[0]["task"]["command"])
        self.assertFalse(list(work.glob("*.sh")))
        self.assertIn("num_replicates=12", jobs[0]["task"]["command"])
        self.assertIn("seed=73", jobs[0]["task"]["command"])
        self.assertEqual(jobs[0]["task"]["num_of_batch"], 2)
        self.assertEqual({path: path.read_bytes() for path in others}, others)
        self.config["gpus"] = [5]
        repeated = scheduler.rfd4_group_jobs(job, self.config)
        self.assertEqual([group["paths"] for group in repeated], [group["paths"] for group in jobs])
        self.assertEqual(repeated[0]["batch_size"], 6)
        prepared = yaml.safe_load(jobs[0]["paths"][0].read_text())
        prepared["command"] = ["fresh-python", *command[1:], "hf_ckpt_path=/fresh/checkpoint"]
        prepared.pop("execution_group")
        jobs[0]["paths"][0].write_text(yaml.safe_dump(prepared))
        jobs[0]["attempts_path"].write_text(yaml.safe_dump([{"batch_size": 6, "cuda_oom": False}]))
        old_output = next(arg for arg in repeated[0]["task"]["command"] if arg.startswith("out_dir="))
        refreshed = scheduler.rfd4_group_jobs(job, self.config)
        self.assertEqual(refreshed[0]["task"]["command"][0], "fresh-python")
        self.assertIn("hf_ckpt_path=/fresh/checkpoint", refreshed[0]["task"]["command"])
        self.assertIn(old_output, refreshed[0]["task"]["command"])
        self.assertIn("batch_size=6", refreshed[0]["task"]["command"])
        self.assertEqual([group["paths"] for group in refreshed], [group["paths"] for group in jobs])
        self.assertFalse(list(work.glob("*.sh")))

    def test_single_gpu_keeps_fresh_job_ungrouped(self):
        job = self.task("rfd4", length=400)
        self.assertEqual(scheduler.rfd4_group_jobs(job, self.config), [job])
        self.assertFalse((job["work"] / "hotspot_groups.yaml").exists())

    def test_current_batch_cap_lowers_pending_jobs_without_raising_saved_batches(self):
        self.config.update(samples_per_hotspot=21, rfd4={"batch_size": 5})
        fixtures = []
        for name, batch in (("pending", 7), ("reduced", 3), ("finished", 7)):
            job = self.task("rfd4", name)
            job["task"]["command"] = ["model-python", "run.py", "num_replicates=21",
                                      f"batch_size={batch}", "skip_existing=true", "seed=42"]
            job["paths"][0].write_text(yaml.safe_dump(job["task"]))
            fixtures.append(job)
        finished = fixtures[-1]["paths"][0].read_bytes()
        ledger = {fixtures[-1]["key"]: {"status": "complete", "model_returncode": 0}}
        jobs = scheduler.jobs_for(self.root, "rfd4", self.config, ledger)
        self.assertEqual([job["batch_size"] for job in jobs], [3, 3, 7])
        self.assertEqual(fixtures[-1]["paths"][0].read_bytes(), finished)
        self.config["rfd4"]["batch_size"] = 21
        again = scheduler.jobs_for(self.root, "rfd4", self.config, ledger)
        self.assertEqual([job["batch_size"] for job in again], [3, 3, 7])

    def test_oom_resume_uses_budget_divisors_and_preserves_seed(self):
        job = self.task("rfd4")
        job.update(samples_per_hotspot=21, batch_size=7)
        job["task"]["command"] = ["model-python", "run.py", "num_replicates=21",
                                  "batch_size=7", "skip_existing=true", "seed=73"]
        job["paths"][0].write_text(yaml.safe_dump(job["task"]))
        (job["work"] / "generation_attempts.yaml").write_text(yaml.safe_dump([{"cuda_oom": True}]))
        record = {"model_returncode": 1}
        self.assertTrue(scheduler.resume_rfd4_oom(job, record, self.root, apply=False))
        self.assertEqual(job["batch_size"], 7)
        self.assertTrue(scheduler.resume_rfd4_oom(job, record, self.root))
        self.assertEqual(job["batch_size"], 3)
        self.assertEqual(job["task"]["num_of_batch"], 7)
        self.assertIn("seed=73", job["task"]["command"])
        self.assertEqual(scheduler.smaller_batch(3, 21), 1)
        self.assertEqual(scheduler.smaller_batch(13, 13), 1)
        self.assertIsNone(scheduler.smaller_batch(1, 21))
        previous = job["paths"][0].read_bytes()
        with self.assertRaisesRegex(ValueError, "divide"):
            scheduler.set_rfd4_batch(job, 2)
        self.assertEqual(job["paths"][0].read_bytes(), previous)
        commands = []

        def launch(command, **kwargs):
            commands.append(command[:])
            code = 1 if len(commands) == 1 else 0
            if code:
                kwargs["stdout"].write(b"RuntimeError: CUDA out of memory\n")
                kwargs["stdout"].flush()
            self.assertEqual(kwargs["env"]["CUDA_VISIBLE_DEVICES"], "5")
            return SimpleNamespace(pid=len(commands), wait=lambda: code)

        with patch.object(scheduler.subprocess, "Popen", side_effect=launch):
            code = scheduler.generate(job, 5, scheduler.queue.Queue(), self.root, 1)
        self.assertEqual(code, 0)
        self.assertEqual(len(commands), 2)
        self.assertIn("batch_size=3", commands[0])
        self.assertIn("batch_size=1", commands[1])
        self.assertTrue(all("num_replicates=21" in command and "seed=73" in command
                            for command in commands))
        self.assertEqual(job["task"]["num_of_batch"], 21)

    def test_generated_only_resume_uses_cpu_while_free_gpu_runs_next_job(self):
        generated_job = self.task("rfd4", "generated", length=400)
        (generated_job["work"] / "A109.task.yaml").write_text(generated_job["paths"][0].read_text())
        self.rows["rfd4"][0]["task_path"] = ""
        self.task("rfd4", "next")
        record = dict.fromkeys(scheduler.FIELDS, "")
        record.update(model="rfd4", task_id="generated", status="analyzing", model_returncode=0,
                      gpu=0, pid=123, started_at="preserved")
        with (self.root / "_work/taskexecution.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=scheduler.FIELDS)
            writer.writeheader()
            writer.writerow(record)
        next_started = threading.Event()
        generated, analyzed = [], []

        def generate(job, *_):
            generated.append(job["key"])
            next_started.set()
            return 0

        def analyze(job, *_):
            analyzed.append(job["key"])
            if job["key"] == generated_job["key"]:
                self.assertTrue(next_started.wait(3))
            return 0, True

        self.assertEqual(self.run_mocked(generate, analyze), 0)
        self.assertEqual(generated, [("rfd4", "next")])
        self.assertEqual(analyzed, [("rfd4", "generated"), ("rfd4", "next")])
        ledger = scheduler.read_csv(self.root / "_work/taskexecution.csv")
        self.assertTrue(all(row["status"] == "complete" for row in ledger))
        self.assertEqual(ledger[0]["started_at"], "preserved")
        self.assertEqual(ledger[0]["gpu"], "")
        self.assertFalse((self.root / "_work/launcher").exists())

    def test_retests_take_priority_then_remaining_work_and_wait_for_busy_gpu(self):
        for name, length in (("fallback", 1), ("short_crop", 10), ("long_crop", 20)):
            self.task("rfd4", name, length=length)
        self.config["rfd4"] = {"retest_on_free_gpus": ["short_crop", "long_crop"]}
        generated, occupancy = [], [{0}, set()]

        def occupied():
            return occupancy.pop(0) if occupancy else set()

        def generate(job, *_):
            self.assertEqual(occupancy, [])
            generated.append(job["complex_id"])
            return 0

        self.assertEqual(self.run_mocked(generate, lambda *_: (0, True), occupied), 0)
        self.assertEqual(generated, ["short_crop", "long_crop", "fallback"])

    def test_analysis_reads_explicit_flat_summary(self):
        job = self.task("rfd")
        summary = self.root / "final/rfd/target/A108.summary.yaml"
        summary.parent.mkdir(parents=True)
        summary.write_text("status: complete_budget\n")
        job["task"]["summary_path"] = str(summary)
        job["paths"][0].write_text(yaml.safe_dump(job["task"]))
        with patch.object(scheduler.subprocess, "run", return_value=subprocess.CompletedProcess([], 0)) as run:
            self.assertEqual(scheduler.analyze(job, 0, self.root, "test-python", 1, analysis_script=HERE / "benchmark_model/analysis.py"), (0, True))
        self.assertEqual(run.call_args.args[0][2], str(HERE / "benchmark_model/analysis.py"))
        self.assertEqual(run.call_args.kwargs["env"]["CUDA_VISIBLE_DEVICES"], "")
        self.assertTrue(job["log_path"].exists())

    def test_awaiting_crop_runs_valid_jobs_and_blocks_later_models(self):
        self.task("rfd4", "valid")
        self.rows["rfd4"].append({"task_id": "blocked", "complex_id": "blocked", "status": "awaiting_crop",
                                  "script_path": "/missing/run.sh", "task_path": "/missing/task.yaml"})
        self.manifest("rfd4")
        generated = []

        def generate(job, *_):
            generated.append(job["key"])
            return 0

        self.assertEqual(self.run_mocked(generate, lambda *_: (0, True)), 1)
        self.assertEqual(generated, [("rfd4", "valid")])
        state = yaml.safe_load((self.root / "run.yaml").read_text())
        self.assertEqual(state["stage"], "waiting_for_inputs")
        self.assertEqual(state["awaiting_input_complexes"], ["blocked"])
        self.rows["rfd4"][1]["status"] = "unknown_status"
        self.manifest("rfd4")
        with self.assertRaisesRegex(ValueError, "Task is not ready"):
            scheduler.jobs_for(self.root, "rfd4", self.config)

    def test_gpu_occupancy_uses_compute_processes(self):
        responses = [subprocess.CompletedProcess([], 0, "0, GPU-zero\n1, GPU-one\n", ""),
                     subprocess.CompletedProcess([], 0, "GPU-one\nGPU-one\n", "")]
        with patch.object(scheduler.subprocess, "run", side_effect=responses):
            self.assertEqual(scheduler.occupied_gpus(), {1})

    def test_low_disk_waits_without_generation_and_stop_keeps_pending_work(self):
        self.task("rfd4")
        self.config.update(model="rfd4", disk_reserve_GiB=1)
        stop = threading.Event()

        def stop_waiting(_):
            state = yaml.safe_load((self.root / "run.yaml").read_text())
            self.assertEqual(state["stage"], "waiting_disk")
            stop.set()

        with (patch.object(scheduler.threading, "Event", return_value=stop),
              patch.object(stop, "wait", side_effect=stop_waiting),
              patch.object(scheduler, "generate") as generate,
              patch.object(scheduler, "analyze") as analyze,
              patch.object(scheduler, "occupied_gpus", return_value=set()),
              patch.object(scheduler, "resources", return_value=0),
              patch.object(scheduler.shutil, "disk_usage", return_value=SimpleNamespace(free=0)),
              patch.object(scheduler.signal, "signal")):
            self.assertEqual(scheduler.run(self.config, analysis_script=Path("analysis.py")), 130)
        generate.assert_not_called()
        analyze.assert_not_called()
        state = yaml.safe_load((self.root / "run.yaml").read_text())
        self.assertEqual(state["stage"], "paused")
        self.assertEqual(state["pending_jobs"], 1)

    def test_rfd_environment_checks_actual_interpreter(self):
        job = self.task("rfd")
        result = subprocess.CompletedProcess([], 1, "PyTorch=2.3 CUDA=None available=False\n", "")
        with patch.object(scheduler.subprocess, "run", return_value=result) as run:
            evidence = scheduler.rfd_environment(job, [0, 2])
        self.assertEqual(evidence["returncode"], 1)
        self.assertEqual(run.call_args.args[0][0], "model-python")
        self.assertEqual(run.call_args.kwargs["env"]["CUDA_VISIBLE_DEVICES"], "0,2")

    def test_explicit_settings_control_stage_order_and_block_invalid_rfd_environment(self):
        self.config["analysis_python"] = "saved-python"
        for model in scheduler.MODELS:
            self.task(model)
        generated, analyzed = [], []

        def generate(job, *_):
            generated.append(job["key"][0])
            return 0

        def analyze(job, code, logs, python, threads):
            analyzed.append((job["key"][0], python))
            return 0, True

        with (patch.object(scheduler, "rfd_environment", return_value={"returncode": 1, "detail": "CUDA=None"}),
              patch.object(scheduler, "prepare_rfd_cache") as cache):
            self.assertEqual(self.run_mocked(generate, analyze), 1)
        cache.assert_not_called()
        self.assertEqual(generated, ["rfd4", "boltzgen"])
        self.assertEqual(analyzed, [("rfd4", "saved-python"), ("boltzgen", "saved-python")])
        state = yaml.safe_load((self.root / "run.yaml").read_text())
        self.assertEqual(state["stage"], "blocked_environment")
        self.assertEqual(state["current_model"], "rfd")
        self.assertEqual(state["gpu_jobs"], [])


if __name__ == "__main__":
    unittest.main()
