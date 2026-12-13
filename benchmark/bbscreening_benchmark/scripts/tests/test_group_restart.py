"""Exercise archived whole-group restarts without GPU model processes."""

from copy import deepcopy
import contextlib
import csv
import io
from pathlib import Path
import queue
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

HERE = Path(__file__).resolve().parents[1]
SCRIPTS = HERE / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import benchmark_common as common
import group_archive
import run_benchmark as runner
import scheduler


class GroupRestartTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.initialize(self.base / "run")

    def initialize(self, root):
        self.root = root
        self.root.mkdir(parents=True)
        self.config = {"output_dir": str(root), "final_dir": str(root / "final"),
                       "analysis_python": "analysis-python", "seed": 73, "peptide_length": 5,
                       "samples_per_hotspot": 4, "models": ["rfd4"], "gpus": [0],
                       "disk_reserve_GiB": 0, "cpu_threads": 1, "rfd4": {"batch_size": 4}}
        common.write_yaml(root / "settings.yaml", self.config)
        self.work = root / "_work/rfd4/target"
        self.work.mkdir(parents=True)
        self.raw = root / "results/target/shards/00"
        self.raw.mkdir(parents=True)
        self.spec = self.work / "input.yaml"
        common.write_yaml(self.spec, {"target_A1": {}, "target_A2": {}})
        command = ["model-python", "run.py", f"inputs={self.spec}", f"out_dir={self.raw}",
                   "num_replicates=4", "batch_size=4", "seed=73", "skip_existing=true",
                   "subset_to_examples=[target_A1,target_A2]"]
        self.paths = []
        for site in ("A1", "A2"):
            path = self.work / f"{site}.task.yaml"
            task = {"model": "rfd4", "command": command[:], "cwd": str(root),
                    "batch_size": 4, "num_of_batch": 1, "execution_group": "target__group00",
                    "row": {"run_root": str(root), "complex_id": "target", "hotspot_id": site,
                            "receptor_length": 100},
                    "generated_glob": str(self.raw / f"target_{site}_*_generated.cif"),
                    "sample_regex": rf"target_{site}_(\d+)_generated\.cif",
                    "results_dir": str(root / "results/analysis/target"),
                    "summary_path": str(self.work / f"{site}.summary.yaml")}
            common.write_yaml(path, task)
            self.paths.append(path)
        self.log = self.work / "group00.log"
        self.attempts = self.work / "group00.generation_attempts.yaml"
        self.plan = self.work / "hotspot_groups.yaml"
        common.write_yaml(self.plan, {"complex_id": "target", "raw_dir": str(self.raw.parent.parent),
                                     "groups": [{"task_id": "target__group00", "work": str(self.work),
                                                 "paths": list(map(str, self.paths)), "command": command}]})
        common.write_csv(root / "_work/rfd4/tasks.csv", [{
            "task_id": "target__group00", "complex_id": "target", "model": "rfd4",
            "status": "ready", "work_dir": str(self.work), "log_path": str(self.log),
            "attempts_path": str(self.attempts), "analysis_tasks": ";".join(map(str, self.paths)),
            "batch_size": 4, "hotspot_count": 2,
        }])
        self.job = {"key": ("rfd4", "target__group00"), "complex_id": "target", "work": self.work,
                    "paths": self.paths, "task": yaml.safe_load(self.paths[0].read_text()),
                    "batch_size": 4, "total_length": 105, "samples_per_hotspot": 4,
                    "log_path": self.log, "attempts_path": self.attempts, "_runtime_config": self.config}

    def outputs(self, label, slots=range(4)):
        self.raw.mkdir(parents=True, exist_ok=True)
        result = {}
        for site in ("A1", "A2"):
            for index in slots:
                path = self.raw / f"target_{site}_{index}_generated.cif"
                content = f"{label} {site} slot {index}\n".encode()
                path.write_bytes(content)
                result[path] = content
        return result

    def record(self, status, model_code="", analysis_code=""):
        record = dict.fromkeys(scheduler.FIELDS, "")
        record.update(model="rfd4", task_id="target__group00", status=status,
                      model_returncode=model_code, analysis_returncode=analysis_code,
                      started_at="saved-original-start", gpu=0, pid=9876)
        common.write_csv(self.root / "_work/taskexecution.csv", [record], scheduler.FIELDS)
        return record

    def archived_payloads(self):
        return [path.read_bytes() for path in (self.root / "archive").rglob("*") if path.is_file()]

    def run_mocked(self, generate, analyze):
        with (patch.object(scheduler, "generate", side_effect=generate) as generated,
              patch.object(scheduler, "analyze", side_effect=analyze) as analyzed,
              patch.object(scheduler, "occupied_gpus", return_value=set()),
              patch.object(scheduler, "resources", return_value=100),
              patch.object(scheduler.time, "monotonic", side_effect=iter(range(0, 1_000_000, 31))),
              patch.object(scheduler.signal, "signal")):
            code = scheduler.run(self.config, analysis_script=SCRIPTS / "analysis.py")
        return code, generated, analyzed

    def assert_full_restart(self, prior_status, prior_code):
        originals = self.outputs("retained interrupted evidence", slots=(0,))
        old_log = b"old interrupted execution log\n"
        self.log.write_bytes(old_log)
        common.write_yaml(self.attempts, [{"batch_size": 4, "returncode": prior_code}])
        plan_before = self.plan.read_bytes()
        self.record(prior_status, prior_code)

        def generate(job, *_):
            self.assertFalse(list(self.raw.glob("*.cif")))
            archived = self.archived_payloads()
            self.assertTrue(all(content in archived for content in originals.values()))
            self.assertIn(old_log, archived)
            self.assertEqual(self.plan.read_bytes(), plan_before)
            command = job["task"]["command"]
            for option in ("seed=73", "num_replicates=4", "subset_to_examples=[target_A1,target_A2]"):
                self.assertIn(option, command)
            self.outputs("fresh complete invocation")
            return 0

        code, generated, analyzed = self.run_mocked(generate, lambda *_args, **_kwargs: (0, True))
        self.assertEqual(code, 0)
        self.assertEqual(generated.call_count, 1)
        self.assertEqual(analyzed.call_count, 1)
        self.assertEqual(len(list(self.raw.glob("*.cif"))), 8)
        self.assertEqual(common.read_csv(self.root / "_work/taskexecution.csv")[0]["status"], "complete")

    def test_startup_interrupted_partial_group_is_archived_before_full_restart(self):
        self.assert_full_restart("generating", "")

    def test_startup_failed_generation_is_archived_before_full_restart(self):
        self.assert_full_restart("failed", 17)

    def test_live_native_child_blocks_restart_without_moving_partial_outputs(self):
        original = self.outputs("still-running owner output", slots=(0,))
        self.log.write_text("live native child log\n")
        self.record("generating", "")
        with patch.object(scheduler, "active_owner_pid", return_value=12345) as active:
            code, generated, analyzed = self.run_mocked(
                lambda *_: self.fail("Live native owner must not be launched again"),
                lambda *_args, **_kwargs: self.fail("Live native owner must not be analyzed"))
        self.assertNotEqual(code, 0)
        active.assert_called()
        generated.assert_not_called()
        analyzed.assert_not_called()
        self.assertEqual({path: path.read_bytes() for path in original}, original)
        self.assertEqual(self.log.read_text(), "live native child log\n")
        self.assertFalse((self.root / "archive").exists())
        self.assertEqual(yaml.safe_load((self.root / "run.yaml").read_text())["stage"],
                         "existing_generation_running")

    def test_completed_group_is_skipped_without_archiving(self):
        original = self.outputs("completed scientific data")
        self.record("complete", 0, 0)
        code, generated, analyzed = self.run_mocked(lambda *_: self.fail("Completed group restarted"),
                                                  lambda *_args, **_kwargs: self.fail("Completed group reanalyzed"))
        self.assertEqual(code, 0)
        generated.assert_not_called()
        analyzed.assert_not_called()
        self.assertEqual({path: path.read_bytes() for path in original}, original)
        self.assertFalse((self.root / "archive").exists())

    def test_successful_generation_and_complete_budget_only_resume_analysis(self):
        for index, status in enumerate(("generation_complete", "analyzing", "failed")):
            with self.subTest(status=status):
                self.initialize(self.base / f"analysis-{index}")
                original = self.outputs("successful generation awaiting analysis")
                self.record(status, 0, 1 if status == "failed" else "")
                code, generated, analyzed = self.run_mocked(
                    lambda *_: self.fail("Successful complete generation restarted"),
                    lambda *_args, **_kwargs: (0, True))
                self.assertEqual(code, 0)
                generated.assert_not_called()
                self.assertEqual(analyzed.call_count, 1)
                self.assertEqual({path: path.read_bytes() for path in original}, original)
                self.assertFalse((self.root / "archive").exists())

    def test_runtime_oom_archives_partial_attempt_then_restarts_at_lower_batch(self):
        commands = []
        first_outputs = {}

        def launch(command, **kwargs):
            commands.append(command[:])
            if len(commands) == 1:
                first_outputs.update(self.outputs("partial OOM attempt", slots=(0,)))
                kwargs["stdout"].write(b"RuntimeError: CUDA out of memory\n")
                kwargs["stdout"].flush()
                return SimpleNamespace(pid=101, wait=lambda: 1)
            self.assertFalse(list(self.raw.glob("*.cif")))
            self.assertTrue(all(content in self.archived_payloads() for content in first_outputs.values()))
            self.outputs("complete lower-batch invocation")
            return SimpleNamespace(pid=102, wait=lambda: 0)

        with patch.object(scheduler.subprocess, "Popen", side_effect=launch):
            code = scheduler.generate(self.job, 0, queue.Queue(), self.root / "_work", 1)
        self.assertEqual(code, 0)
        self.assertEqual(len(commands), 2)
        self.assertIn("batch_size=4", commands[0])
        self.assertIn("batch_size=2", commands[1])
        self.assertTrue(all("seed=73" in command and "num_replicates=4" in command for command in commands))
        self.assertEqual(len(list(self.raw.glob("*.cif"))), 8)

    def test_runtime_zero_output_oom_keeps_batch_backoff(self):
        commands = []

        def launch(command, **kwargs):
            commands.append(command[:])
            if len(commands) == 1:
                kwargs["stdout"].write(b"RuntimeError: CUDA out of memory\n")
                kwargs["stdout"].flush()
                return SimpleNamespace(pid=101, wait=lambda: 1)
            self.outputs("complete after zero-output OOM")
            return SimpleNamespace(pid=102, wait=lambda: 0)

        with patch.object(scheduler.subprocess, "Popen", side_effect=launch):
            code = scheduler.generate(self.job, 0, queue.Queue(), self.root / "_work", 1)
        self.assertEqual(code, 0)
        self.assertEqual(len(commands), 2)
        self.assertIn("batch_size=4", commands[0])
        self.assertIn("batch_size=2", commands[1])

    def test_ordinary_generation_failures_archive_both_attempts_and_stop_after_one_retry(self):
        attempts = []
        payloads = []

        def launch(command, **kwargs):
            attempts.append(command[:])
            self.assertFalse(list(self.raw.glob("*.cif")))
            payloads.extend(self.outputs(f"ordinary failed attempt {len(attempts)}", slots=(0,)).values())
            return SimpleNamespace(pid=100 + len(attempts), wait=lambda: 17)

        native_generate = scheduler.generate
        with patch.object(scheduler.subprocess, "Popen", side_effect=launch):
            code, generated, _ = self.run_mocked(native_generate, lambda *_args, **_kwargs: (0, False))
        self.assertEqual(code, 1)
        self.assertEqual(generated.call_count, 1)
        self.assertEqual(len(attempts), 2)
        self.assertTrue(all("seed=73" in command and "num_replicates=4" in command for command in attempts))
        archived = self.archived_payloads()
        self.assertTrue(all(content in archived for content in payloads))
        self.assertFalse(list(self.raw.glob("*.cif")))
        self.assertEqual(common.read_csv(self.root / "_work/taskexecution.csv")[0]["status"], "failed")

    def test_success_code_with_incomplete_budget_archives_then_restarts_whole_group(self):
        attempts = []
        partial = []

        def generate(job, *_):
            attempts.append(job["task"]["command"][:])
            self.assertFalse(list(self.raw.glob("*.cif")))
            if len(attempts) == 1:
                partial.extend(self.outputs("successful return with missing budget", slots=(0,)).values())
            else:
                self.assertTrue(all(content in self.archived_payloads() for content in partial))
                self.outputs("complete budget after full restart")
            return 0

        code, generated, analyzed = self.run_mocked(generate,
            lambda *_args, **_kwargs: (0, len(list(self.raw.glob("*.cif"))) == 8))
        self.assertEqual(code, 0)
        self.assertEqual(generated.call_count, 2)
        self.assertEqual(analyzed.call_count, 2)
        self.assertEqual(len(list(self.raw.glob("*.cif"))), 8)
        self.assertTrue(all("seed=73" in command and "num_replicates=4" in command for command in attempts))

    def test_complete_outputs_survive_analysis_failure_and_next_launch_only_reanalyzes(self):
        def generate(job, *_):
            self.outputs("full scientific budget")
            return 0

        code, generated, analyzed = self.run_mocked(generate, lambda *_args, **_kwargs: (1, False))
        self.assertEqual(code, 1)
        self.assertEqual(generated.call_count, 1)
        self.assertEqual(analyzed.call_count, 1)
        original = {path: path.read_bytes() for path in self.raw.glob("*.cif")}
        self.assertEqual(len(original), 8)
        self.assertFalse((self.root / "archive").exists())
        code, generated, analyzed = self.run_mocked(
            lambda *_: self.fail("Analysis failure must not repeat completed generation"),
            lambda *_args, **_kwargs: (0, True))
        self.assertEqual(code, 0)
        generated.assert_not_called()
        self.assertEqual(analyzed.call_count, 1)
        self.assertEqual({path: path.read_bytes() for path in original}, original)
        self.assertFalse((self.root / "archive").exists())

    def test_restart_isolates_native_completion_marker_and_preserves_shared_sibling_marker(self):
        partial = self.outputs("old interrupted samples", slots=(0,))
        shared_marker = self.raw.parent / "results_inference_0.csv"
        shared_marker.write_text("owner,status\ntarget__group01,complete\n")
        shared_before = shared_marker.read_bytes()
        sibling = self.raw.parent / "01/target_A3_0_generated.cif"
        sibling.parent.mkdir()
        sibling.write_bytes(b"sibling completed output")
        for path in self.paths:
            task = yaml.safe_load(path.read_text())
            task["command"].append("+run_name_=inference")
            common.write_yaml(path, task)
        self.record("generating", "")
        commands = []

        def launch(command, **kwargs):
            commands.append(command[:])
            names = [arg.split("=", 1)[1] for arg in command
                     if arg.split("=", 1)[0].lstrip("+") == "run_name_"]
            self.assertEqual(names, ["target__group00"])
            self.assertIn(f"out_dir={self.raw}", command)
            self.assertIn("seed=73", command)
            self.assertIn("num_replicates=4", command)
            self.assertFalse(list(self.raw.glob("*.cif")))
            self.assertEqual(shared_marker.read_bytes(), shared_before)
            marker = self.raw.parent / f"results_{names[0]}_0.csv"
            # The pinned native worker exits early when its completion CSV exists.
            # Its group-specific name must therefore avoid the sibling's saved CSV.
            if not marker.exists():
                self.outputs("regenerated whole owner budget")
                marker.write_text("owner,status\ntarget__group00,complete\n")
            return SimpleNamespace(pid=101, wait=lambda: 0)

        native_generate = scheduler.generate
        with patch.object(scheduler.subprocess, "Popen", side_effect=launch):
            code, generated, analyzed = self.run_mocked(native_generate,
                lambda *_args, **_kwargs: (0, len(list(self.raw.glob("*.cif"))) == 8))
        self.assertEqual(code, 0)
        self.assertEqual(len(commands), 1)
        self.assertEqual(generated.call_count, 1)
        self.assertEqual(analyzed.call_count, 1)
        self.assertEqual(len(list(self.raw.glob("*.cif"))), 8)
        self.assertTrue(all(content in self.archived_payloads() for content in partial.values()))
        self.assertEqual(shared_marker.read_bytes(), shared_before)
        self.assertEqual(sibling.read_bytes(), b"sibling completed output")
        self.assertTrue((self.raw.parent / "results_target__group00_0.csv").is_file())

    def test_archive_failure_after_log_move_keeps_recovery_source_absent(self):
        original_move = group_archive._move
        payloads = []
        diagnostic = io.StringIO()

        def launch(command, **kwargs):
            payloads.extend(self.outputs("partial attempt before archive crash", slots=(0,)).values())
            kwargs["stdout"].write(b"RuntimeError: ordinary native failure\n")
            kwargs["stdout"].flush()
            return SimpleNamespace(pid=101, wait=lambda: 17)

        def move_then_fail(source, destination):
            original_move(source, destination)
            if Path(source) == self.log:
                raise OSError("simulated interruption after archive moved the log")

        with (contextlib.redirect_stdout(diagnostic),
              patch.object(scheduler.subprocess, "Popen", side_effect=launch),
              patch.object(group_archive, "_move", side_effect=move_then_fail)):
            code = scheduler.generate(self.job, 0, queue.Queue(), self.root / "_work", 1)
        self.assertEqual(code, 127)
        self.assertFalse(self.log.exists())
        journals = list((self.root / "archive").rglob("journal.yaml"))
        self.assertEqual(len(journals), 1)
        self.assertEqual(yaml.safe_load(journals[0].read_text())["status"], "pending")
        self.assertIn("simulated interruption after archive moved the log", diagnostic.getvalue())
        group_archive.recover_pending_archives(self.root)
        self.assertEqual(yaml.safe_load(journals[0].read_text())["status"], "completed")
        self.assertFalse(self.log.exists())
        self.assertFalse(list(self.raw.glob("*.cif")))
        self.assertTrue(all(content in self.archived_payloads() for content in payloads))
        self.assertTrue(all(path.is_file() for path in self.paths))

    def test_zero_output_started_owners_keep_definitions_and_scientific_conditions(self):
        for index, evidence in enumerate(("generation_attempt", "minimal_generation_attempt", "started_ledger")):
            with self.subTest(evidence=evidence):
                self.initialize(self.base / f"zero-output-{index}")
                if evidence != "started_ledger":
                    attempt = {"batch_size": 4}
                    if evidence == "generation_attempt":
                        attempt.update(pid=12345, started_at="2026-11-24T12:00:00+08:00", returncode=17,
                                       command=self.job["task"]["command"][:])
                    common.write_yaml(self.attempts, [attempt])
                else:
                    self.record("generating", "")
                self.assertFalse(list(self.raw.glob("*.cif")))
                paths = [*self.paths, self.plan, self.spec, self.root / "_work/rfd4/tasks.csv"]
                if evidence != "started_ledger":
                    paths.append(self.attempts)
                else:
                    paths.append(self.root / "_work/taskexecution.csv")
                before = {path: path.read_bytes() for path in paths}
                with patch.object(runner, "load_module", side_effect=AssertionError("Started owners must not be rebuilt")):
                    runner.prepare_models(self.config, SCRIPTS, self.root / "unused_mapping.csv")
                self.assertEqual({path: path.read_bytes() for path in paths}, before)
                runner.check_existing_results(self.root, self.config, deepcopy(self.config))
                changed = deepcopy(self.config)
                changed["seed"] = 74
                with self.assertRaisesRegex(ValueError, "seed"):
                    runner.check_existing_results(self.root, changed, deepcopy(self.config))
                self.assertFalse((self.root / "archive").exists())

    def test_prepared_owner_without_started_evidence_remains_rebuildable(self):
        self.assertFalse(self.attempts.exists())
        self.assertFalse((self.root / "_work/taskexecution.csv").exists())
        self.assertFalse(list(self.raw.glob("*.cif")))
        changed = deepcopy(self.config)
        changed["seed"] = 74
        runner.check_existing_results(self.root, changed, deepcopy(self.config))
        mapping = self.root / "unused_mapping.csv"
        with patch.object(runner, "load_module") as load:
            runner.prepare_models(changed, SCRIPTS, mapping)
        load.assert_called_once_with(SCRIPTS / "1_run_rfd4.py")
        load.return_value.prepare_tasks.assert_called_once_with(mapping, settings=changed)
        self.assertFalse(self.plan.exists())
        self.assertTrue(all(not path.exists() for path in self.paths))
        self.assertFalse((self.root / "archive").exists())

    def test_archived_group_retains_preparation_ownership_and_scientific_checks(self):
        self.outputs("archived before controller preparation", slots=(0,))
        before = {path: path.read_bytes() for path in [*self.paths, self.plan, self.spec]}
        group_archive.archive_group(self.root, self.job, reason="interrupted test fixture")
        self.assertFalse(list(self.raw.glob("*.cif")))
        with patch.object(runner, "load_module", side_effect=AssertionError("Archived owners must not be rebuilt")):
            runner.prepare_models(self.config, SCRIPTS, self.root / "unused_mapping.csv")
        self.assertEqual({path: path.read_bytes() for path in before}, before)
        runner.check_existing_results(self.root, self.config, deepcopy(self.config))
        changed = deepcopy(self.config)
        changed["seed"] = 74
        with self.assertRaisesRegex(ValueError, "seed"):
            runner.check_existing_results(self.root, changed, deepcopy(self.config))


if __name__ == "__main__":
    unittest.main()
