"""Check selected GPU capacities and prepared batches without loading GPU models."""

import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

SCRIPTS = Path(__file__).resolve().parents[1] / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import benchmark_common as common
import gpu_memory


def load_model(filename):
    spec = importlib.util.spec_from_file_location("memory_" + filename[:5], SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rfd4 = load_model("1_run_rfd4.py")
bg = load_model("2_run_bg.py")
THRESHOLD = 40_000_000_000


class SelectedMemoryTest(unittest.TestCase):
    def query(self, selected, output):
        with patch.object(gpu_memory.subprocess, "run", return_value=SimpleNamespace(stdout=output)) as run:
            report = gpu_memory.detect_selected_gpu_memory(selected)
        self.assertEqual(run.call_args.kwargs["timeout"], 5)
        self.assertTrue(run.call_args.kwargs["check"])
        self.assertIn("--query-gpu=index,uuid,memory.total", run.call_args.args[0])
        return report

    def test_selected_indices_ignore_unselected_small_card(self):
        report = self.query([2, "5"], "0, GPU-small, 24564\n2, GPU-two, 81920\n5, GPU-five, 40536\n")
        self.assertEqual(report["minimum_total_bytes"], 40536 * 1024 ** 2)
        self.assertEqual([row["index"] for row in report["devices"]], [2, 5])
        self.assertEqual(report["initial_batch_policy"], "default_100")
        self.assertEqual(report["threshold_bytes"], THRESHOLD)

    def test_mixed_selected_capacities_use_smallest(self):
        report = self.query([2, 5], "2, GPU-two, 81920\n5, GPU-five, 24564\n")
        self.assertEqual(report["minimum_total_bytes"], 24564 * 1024 ** 2)
        self.assertEqual(report["initial_batch_policy"], "length_heuristic")

    def test_uuid_selection_and_ambiguous_prefix(self):
        output = "2, GPU-abcdef, 81920\n5, GPU-abcxyz, 81920\n"
        for selected in ("GPU-abcdef", "GPU-abcd"):
            with self.subTest(selected=selected):
                self.assertEqual(self.query([selected], output)["devices"][0]["index"], 2)
        self.assertIsNone(self.query(["GPU-abc"], output)["minimum_total_bytes"])

    def test_missing_malformed_or_nonpositive_selected_capacity_is_unknown(self):
        for output in ("2, GPU-two, 81920\n", "2, GPU-two, 81920\n5, GPU-five, N/A\n",
                       "2, GPU-two, 81920\n5, GPU-five, NaN\n", "2, GPU-two, 81920\n5, GPU-five, 0\n",
                       "2, GPU-two, 81920\n5, GPU-five, -1\n", "malformed\n"):
            with self.subTest(output=output):
                report = self.query([2, 5], output)
                self.assertIsNone(report["minimum_total_bytes"])
                self.assertEqual(report["initial_batch_policy"], "length_heuristic")

    def test_unavailable_or_timed_out_query_retains_heuristic(self):
        for error in (FileNotFoundError("nvidia-smi"), subprocess.TimeoutExpired("nvidia-smi", 5),
                      subprocess.CalledProcessError(1, "nvidia-smi")):
            with self.subTest(error=error), patch.object(gpu_memory.subprocess, "run", side_effect=error):
                report = gpu_memory.detect_selected_gpu_memory([0])
                self.assertIsNone(report["minimum_total_bytes"])
                self.assertIn("query_error", report)

    def test_decimal_gb_boundary_and_empty_selection(self):
        report = self.query([0], "0, GPU-zero, 38146.97265625\n")
        self.assertEqual(report["minimum_total_bytes"], THRESHOLD)
        self.assertEqual(report["initial_batch_policy"], "default_100")
        self.assertIsNone(self.query([], "0, GPU-zero, 81920\n")["minimum_total_bytes"])


class InitialBatchTest(unittest.TestCase):
    def test_small_and_unknown_memory_keep_legacy_length_heuristics(self):
        for memory in (None, 24564 * 1024 ** 2, THRESHOLD - 1):
            with self.subTest(memory=memory):
                for length, expected in ((55, 100), (150, 50), (250, 25), (303, 20),
                                         (321, 10), (500, 5), (848, 2), (2000, 1)):
                    self.assertEqual(rfd4.choose_batch_size(length, gpu_memory_bytes=memory), expected)
                for length, expected in ((310, 100), (400, 50), (500, 25), (1000, 5), (2000, 1)):
                    self.assertEqual(bg.choose_batch_size(length, gpu_memory_bytes=memory), expected)

    def test_threshold_and_larger_capacity_use_100_at_long_lengths(self):
        for model in (rfd4, bg):
            for memory in (THRESHOLD, 80_000_000_000):
                with self.subTest(model=model.__name__, memory=memory):
                    self.assertEqual(model.choose_batch_size(2000, gpu_memory_bytes=memory), 100)

    def test_nondefault_budgets_preserve_supported_divisors(self):
        for samples, rfd_batch, bg_batch in ((21, 1, 1), (30, 10, 5), (75, 25, 25),
                                            (150, 50, 50), (200, 100, 100)):
            with self.subTest(samples=samples):
                self.assertEqual(rfd4.choose_batch_size(2000, samples_per_hotspot=samples,
                                                       gpu_memory_bytes=THRESHOLD), rfd_batch)
                self.assertEqual(bg.choose_batch_size(2000, samples_per_hotspot=samples,
                                                     gpu_memory_bytes=THRESHOLD), bg_batch)
        self.assertEqual(rfd4.choose_batch_size(2000, maximum=20, gpu_memory_bytes=THRESHOLD), 20)
        self.assertEqual(rfd4.choose_batch_size(2000, maximum=200, gpu_memory_bytes=THRESHOLD), 100)


class PreparedMemoryTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        native = self.root / "native"
        base = native / "src/boltzgen/resources/config/design.yaml"
        base.parent.mkdir(parents=True)
        base.write_text(yaml.safe_dump({"data": {"cfg": {}}, "trainer": {}, "writer": {}}))
        self.settings = {
            "output_dir": str(self.root), "final_dir": str(self.root / "final"),
            "analysis_python": sys.executable, "seed": 73, "peptide_length": 5,
            "samples_per_hotspot": 100, "gpus": [2],
            "rfd4": {"root": str(native), "script": "native-wrapper", "checkpoint_bundle": "checkpoint",
                     "compile_lengths": "auto"},
            "boltzgen": {"root": str(native), "python": sys.executable,
                         "checkpoint": str(native / "model.ckpt"), "moldir": str(native / "mols")},
        }
        self.row = {"complex_id": "target", "hotspot_id": "A1", "internal_residue": 1,
                    "hotspot_atoms": "ALL", "receptor_length": 303, "run_root": str(self.root),
                    "receptor_cif": str(self.root / "receptor.cif")}

    def test_rfd4_preparation_uses_detected_minimum_and_keeps_compile_padding(self):
        # Native length 308 rounds to 320, crossing the legacy batch20 boundary.
        for memory, expected in ((None, 10), (THRESHOLD, 100)):
            self.settings["runtime_gpu_memory"] = {"minimum_total_bytes": memory}
            task = rfd4.prepare_protein(self.settings, "target", [self.row])
            self.assertEqual(task["batch_size"], expected)
            path = self.root / "_work/rfd4/target/A1.task.yaml"
            command = yaml.safe_load(path.read_text())["command"]
            self.assertIn("compile_lengths=[320]", command)
            self.assertIn("seed=73", command)
            self.assertIn("num_replicates=100", command)
            self.assertIn(f"batch_size={expected}", command)

    def test_bg_preparation_records_large_card_batch_and_preserves_budget(self):
        self.row["receptor_length"] = 1000
        mapping = self.root / "mapping.csv"
        common.write_csv(mapping, [self.row])
        for memory, expected in ((None, 5), (THRESHOLD, 100)):
            self.settings["runtime_gpu_memory"] = {"minimum_total_bytes": memory}
            bg.prepare_tasks(mapping, settings=self.settings)
            work = self.root / "_work/boltzgen/target"
            payload = yaml.safe_load((work / "input.yaml").read_text())
            native = payload["native_config"]
            self.assertEqual(native["diffusion_samples"], expected)
            self.assertEqual(native["data"]["cfg"]["diffusion_samples"], expected)
            self.assertEqual(native["data"]["cfg"]["multiplicity"], 100 // expected)
            self.assertEqual(payload["seed"], 73)
            task = yaml.safe_load((work / "A1.task.yaml").read_text())
            self.assertEqual(task["batch_size"] * task["num_of_batch"], 100)


if __name__ == "__main__":
    unittest.main()
