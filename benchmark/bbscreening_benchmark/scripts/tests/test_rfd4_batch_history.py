"""Reuse measured RFD4 batches without changing sample ownership or model science."""

import copy
from pathlib import Path
import queue
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import scheduler
import run_benchmark


class BatchHistoryTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.root = self.base / "current"
        self.config = {"output_dir": str(self.root), "peptide_length": 6,
                       "runtime_gpu_memory": {"minimum_total_bytes": 80_000_000_000},
                       "rfd4": {"checkpoint_bundle": "checkpoint", "compile_lengths": "auto",
                                "batch_size": 100, "batch_history_glob": str(self.base / "*")}}
        self.row = {"complex_id": "target", "receptor_length": 315,
                    "receptor_cif": str(self.base / "inputs/target/receptor.cif"),
                    "run_root": str(self.root), "hotspot_id": "A1"}
        work = self.root / "_work/rfd4/target"
        work.mkdir(parents=True)
        command = ["native", "batch_size=100", "num_replicates=100", "seed=42", "~metrics",
                   "compile_lengths=[336]", "out_dir=raw"]
        task = {"row": self.row, "command": command, "cwd": str(self.base)}
        path = work / "A1.task.yaml"
        path.write_text(yaml.safe_dump(task))
        self.job = {"key": ("rfd4", "target__group01"), "complex_id": "target",
                    "work": work, "paths": [path], "task": task, "total_length": 321,
                    "samples_per_hotspot": 100, "batch_size": 100,
                    "log_path": work / "group01.log", "attempts_path": work / "group01.generation_attempts.yaml",
                    "_runtime_config": self.config}

    def history(self, name="previous", batch=25, peptide_length=5, code=0, **changes):
        root = self.base / name
        work = root / "_work/rfd4/target"
        work.mkdir(parents=True, exist_ok=True)
        settings = copy.deepcopy(self.config)
        settings.update(output_dir=str(root), peptide_length=peptide_length)
        settings.update(changes)
        (root / "settings.yaml").write_text(yaml.safe_dump(settings))
        task = copy.deepcopy(self.job["task"])
        (work / "A0.task.yaml").write_text(yaml.safe_dump(task))
        length = 16 * ((315 + peptide_length + 15) // 16)
        attempt = {"batch_size": batch, "command": [f"batch_size={batch}", f"compile_lengths=[{length}]"],
                   "returncode": code, "ended_at": "2026-12-08T14:00:00+08:00", "cuda_oom": False}
        path = work / "group00.generation_attempts.yaml"
        path.write_text(yaml.safe_dump([attempt]))
        return root, path, attempt

    def test_cross_length_inherits_only_initial_batch_and_records_source(self):
        _, source, _ = self.history()
        original = self.job["paths"][0].read_bytes()
        chosen = scheduler.rfd4_batch_history(self.job)
        self.assertEqual(chosen["batch_size"], 25)
        self.assertEqual(chosen["source"]["padded_length"], 320)
        self.assertEqual(chosen["padded_length"], 336)
        self.assertEqual(chosen["source"]["path"], str(source))
        self.assertEqual(self.job["paths"][0].read_bytes(), original)
        with patch.object(scheduler.subprocess, "Popen", return_value=SimpleNamespace(pid=123, wait=lambda: 0)) as launch:
            self.assertEqual(scheduler.generate(self.job, 0, queue.Queue(), self.root / "_work", 4), 0)
        command = launch.call_args.args[0]
        self.assertIn("batch_size=25", command)
        self.assertIn("num_replicates=100", command)
        self.assertIn("seed=42", command)
        attempt = yaml.safe_load(self.job["attempts_path"].read_text())[-1]
        self.assertEqual(attempt["batch_size"], 25)
        self.assertEqual(attempt["batch_inheritance"], chosen)

    def test_same_run_new_group_reads_success_at_dispatch(self):
        self.config["rfd4"].pop("batch_history_glob")
        self.history(name="current", peptide_length=6)
        self.assertEqual(scheduler.rfd4_batch_history(self.job)["batch_size"], 25)

    def test_exact_padded_length_beats_nearest_and_uses_smallest_success(self):
        self.history("shorter", batch=50)
        self.history("same_size", batch=25, peptide_length=7)
        self.history("same_size_other", batch=20, peptide_length=8)
        self.assertEqual(scheduler.rfd4_batch_history(self.job)["batch_size"], 20)

    def test_oom_failed_and_unfinished_attempts_do_not_supply_history(self):
        for changes in ({"returncode": 1, "cuda_oom": True}, {"returncode": 2},
                        {"returncode": None}, {"ended_at": None}, {"cuda_oom": True}):
            with self.subTest(changes=changes):
                _, path, attempt = self.history()
                attempt.update(changes)
                path.write_text(yaml.safe_dump([attempt]))
                self.assertIsNone(scheduler.rfd4_batch_history(self.job))

    def test_other_receptor_recipe_or_gpu_capacity_is_not_shared(self):
        root, _, _ = self.history()
        task_path = root / "_work/rfd4/target/A0.task.yaml"
        for field, value in (("receptor_cif", "/different/receptor.cif"),
                             ("receptor_length", 314), ("retained_ranges", "1-100")):
            with self.subTest(field=field):
                task = copy.deepcopy(self.job["task"])
                task["row"][field] = value
                task_path.write_text(yaml.safe_dump(task))
                self.assertIsNone(scheduler.rfd4_batch_history(self.job))
        self.history(rfd4={"checkpoint_bundle": "different"})
        self.assertIsNone(scheduler.rfd4_batch_history(self.job))
        self.history(runtime_gpu_memory={"minimum_total_bytes": 24_000_000_000})
        self.assertIsNone(scheduler.rfd4_batch_history(self.job))

    def test_never_raise_current_cap_and_preserve_nondefault_budget(self):
        self.history()
        self.job["batch_size"] = 10
        self.assertIsNone(scheduler.rfd4_batch_history(self.job))
        self.job.update(batch_size=30, samples_per_hotspot=30)
        self.assertEqual(scheduler.rfd4_batch_history(self.job)["batch_size"], 15)

    def test_other_models_do_not_inherit_rfd4_history(self):
        self.history()
        for model in ("boltzgen", "rfd"):
            self.job["key"] = (model, "target")
            self.assertIsNone(scheduler.rfd4_batch_history(self.job))

    def test_history_path_is_relative_to_yaml_and_runtime_only_on_resume(self):
        config = {**self.config, "model": "rfd4", "seed": 42, "samples_per_hotspot": 100, "gpus": [0]}
        config["rfd4"] = {**config["rfd4"], "batch_history_glob": "../runs/*"}
        path = self.base / "definition/config.yaml"
        path.parent.mkdir()
        path.write_text(yaml.safe_dump({"benchmark": config}))
        loaded = run_benchmark.read_config(path)
        self.assertEqual(loaded["rfd4"]["batch_history_glob"], str(self.base / "runs/*"))
        previous = copy.deepcopy(loaded)
        previous["rfd4"].pop("batch_history_glob")
        with patch.object(run_benchmark, "has_generation_history", side_effect=lambda _, m: m == "rfd4"):
            run_benchmark.check_existing_results(self.root, loaded, previous)
        loaded["rfd4"]["bb_ca_tsr_k"] = 8
        with patch.object(run_benchmark, "has_generation_history", side_effect=lambda _, m: m == "rfd4"):
            with self.assertRaises(ValueError):
                run_benchmark.check_existing_results(self.root, loaded, previous)


if __name__ == "__main__":
    unittest.main()
