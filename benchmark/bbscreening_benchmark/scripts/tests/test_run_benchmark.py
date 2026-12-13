"""Exercise current-config preparation through the public controller without inference."""

from copy import deepcopy
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import run_benchmark as runner


class ConfigurationFlowTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.path = self.directory / "config.yaml"
        self.model_root = self.directory / "native"
        base = self.model_root / "src/boltzgen/resources/config/design.yaml"
        base.parent.mkdir(parents=True)
        base.write_text(yaml.safe_dump({"data": {"cfg": {}}, "trainer": {}, "writer": {}}))
        (self.model_root / "weights.ckpt").touch()
        (self.model_root / "mols").mkdir()
        (self.directory / "pdb_paths.txt").write_text("native.pdb\n")
        self.config = {
            "model": "rfd4", "seed": 42, "peptide_length": 3,
            "samples_per_hotspot": 100, "gpu_count": 2,
            "output_dir": "run", "inputs_dir": "inputs", "pdb_list": "pdb_paths.txt",
            "analysis_python": sys.executable, "prefixes": [10, 100], "recall_thresholds_A": [2.5],
            "crop": {}, "hotspot_distance_max_A": 5.0, "require_positive_receptor_sasa": True,
            "rfd4": {"root": str(self.model_root), "script": str(self.model_root / "run.sh"),
                     "checkpoint_bundle": str(self.model_root), "recycle_strategy": "medium/front_loaded",
                     "compile_lengths": "auto", "batch_size": 100},
            "boltzgen": {"root": str(self.model_root), "python": sys.executable,
                         "checkpoint": str(self.model_root / "weights.ckpt"), "moldir": str(self.model_root / "mols")},
            "rfd": {"root": str(self.model_root), "python": sys.executable,
                    "checkpoint": str(self.model_root / "weights.ckpt"), "diffusion_steps": 50},
        }
        detector = patch.object(runner, "detect_selected_gpu_memory", return_value={
            "devices": [], "minimum_total_bytes": None,
            "threshold_bytes": 40_000_000_000, "initial_batch_policy": "length_heuristic",
        })
        self.detect_memory = detector.start()
        self.addCleanup(detector.stop)
        self.save()
        self.root = self.directory / "run"
        inputs = self.directory / "inputs"
        inputs.mkdir()
        row = dict(complex_id="target", receptor_length=400, receptor_sequence="A" * 400,
                   retained_ranges="1-400", receptor_cif=str(inputs / "target.cif"),
                   receptor_pdb=str(inputs / "target.pdb"), hotspot_atoms="CB")
        rows = [{**row, "hotspot_id": f"A{i}", "internal_residue": i} for i in (1, 2)]
        runner.common.write_csv(inputs / "hotspots_mapping.csv", rows)
        for name in ("residue_mapping.csv", "native_windows.csv"):
            (inputs / name).write_text("complex_id\n")
        self.record_inputs()

    def save(self):
        self.path.write_text(yaml.safe_dump({"benchmark": self.config}))

    def record_inputs(self):
        resolved = runner.read_config(self.path)
        definition = {name: resolved.get(name) for name in runner.INPUT_FIELDS}
        definition["pdb_paths"] = (self.directory / "pdb_paths.txt").read_text().splitlines()
        runner.common.write_yaml(self.directory / "inputs/preparation.yaml", definition)

    def prepare(self):
        with patch.object(runner.scheduler, "run", side_effect=AssertionError("Generation must not start")):
            self.assertEqual(runner.run(self.path, prepare_only=True), 0)

    def tasks(self, model):
        return [yaml.safe_load(path.read_text()) for path in (self.root / "_work" / model).glob("*/*.task.yaml")]

    def output(self, model):
        path = self.root / "results/target/design.cif"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("existing scientific output\n")

    def test_current_configuration_rebuilds_prepared_but_empty_tasks(self):
        self.prepare()
        self.config.update(seed=73, peptide_length=7, samples_per_hotspot=21, gpu_count=3)
        self.config["rfd4"]["recycle_strategy"] = "changed_strategy"
        self.save()
        self.prepare()
        for task in self.tasks("rfd4"):
            self.assertIn("seed=73", task["command"])
            self.assertIn("num_replicates=21", task["command"])
            self.assertIn("recycle_strategy=changed_strategy", task["command"])
        specs = yaml.safe_load((self.root / "_work/rfd4/target/input.yaml").read_text())
        self.assertTrue(all(spec["contig"].startswith("PEP:7-7,") for spec in specs.values()))
        saved = runner.common.read_run_settings(self.root)
        self.assertEqual(saved["gpus"], [0, 1, 2])
        self.assertEqual(saved["seed"], 73)
        self.assertFalse(list((self.root / "_work").rglob("*.sh")))
        self.assertFalse((self.root / "_work/inputs").exists())

    def test_detected_capacity_controls_prepared_batches_and_saved_policy(self):
        for model, small_batch in (("rfd4", 10), ("boltzgen", 50)):
            self.config["model"] = model
            self.save()
            for memory, batch, policy in ((24_000_000_000, small_batch, "length_heuristic"),
                                          (40_000_000_000, 100, "default_100")):
                with self.subTest(model=model, memory=memory):
                    report = {"devices": [{"requested": str(index), "index": index,
                                            "uuid": f"GPU-test-{index}", "total_bytes": memory}
                                           for index in (0, 1)],
                              "minimum_total_bytes": memory, "threshold_bytes": 40_000_000_000,
                              "initial_batch_policy": policy}
                    self.detect_memory.return_value = report
                    self.detect_memory.reset_mock()
                    self.prepare()
                    self.detect_memory.assert_called_once_with([0, 1])
                    tasks = self.tasks(model)
                    self.assertEqual(len(tasks), 2)
                    self.assertEqual({task["batch_size"] for task in tasks}, {batch})
                    self.assertTrue(all(task["num_of_batch"] * batch == 100 for task in tasks))
                    saved = runner.common.read_run_settings(self.root)
                    self.assertEqual(saved["runtime_gpu_memory"], report)
                    if model == "rfd4":
                        self.assertTrue(all(f"batch_size={batch}" in task["command"] for task in tasks))
                    else:
                        payload = yaml.safe_load((self.root / "_work/boltzgen/target/input.yaml").read_text())
                        self.assertEqual(payload["native_config"]["diffusion_samples"], batch)
                        self.assertEqual(payload["native_config"]["data"]["cfg"]["multiplicity"], 100 // batch)

    def test_hardware_change_preserves_generated_definitions_and_reduced_batch_evidence(self):
        self.detect_memory.return_value["minimum_total_bytes"] = 40_000_000_000
        self.detect_memory.return_value["initial_batch_policy"] = "default_100"
        for model in ("rfd4", "boltzgen"):
            with self.subTest(model=model):
                self.root = self.directory / model
                self.config["output_dir"] = str(self.root)
                self.config["model"] = model
                self.save()
                self.prepare()
                self.output(model)
                work = self.root / "_work" / model / "target"
                if model == "rfd4":
                    for path in work.glob("*.task.yaml"):
                        task = yaml.safe_load(path.read_text())
                        task.update(batch_size=5, num_of_batch=20)
                        task["command"] = ["batch_size=5" if arg.startswith("batch_size=") else arg
                                           for arg in task["command"]]
                        path.write_text(yaml.safe_dump(task))
                    history = work / "generation_attempts.yaml"
                    history.write_text(yaml.safe_dump([{"batch_size": 5, "cuda_oom": False}]))
                else:
                    history = work / "group00.batch_attempts.yaml"
                    history.write_text(yaml.safe_dump({"attempts": [{"batch_size": 5, "oom": False}],
                                                       "status": "running", "seed": 42}))
                before = {path: path.read_bytes() for path in work.rglob("*.yaml")}
                self.detect_memory.return_value = {"devices": [], "minimum_total_bytes": 24_000_000_000,
                                                   "threshold_bytes": 40_000_000_000,
                                                   "initial_batch_policy": "length_heuristic"}
                self.prepare()
                self.assertEqual({path: path.read_bytes() for path in work.rglob("*.yaml")}, before)
                self.assertEqual(runner.common.read_run_settings(self.root)["runtime_gpu_memory"],
                                 self.detect_memory.return_value)
                if model == "rfd4":
                    self.assertEqual({task["batch_size"] for task in self.tasks(model)}, {5})
                self.detect_memory.return_value["minimum_total_bytes"] = 40_000_000_000
                self.detect_memory.return_value["initial_batch_policy"] = "default_100"
                self.prepare()
                self.assertEqual({path: path.read_bytes() for path in work.rglob("*.yaml")}, before)

    def test_single_model_is_required_for_the_target_result_tree(self):
        self.config.pop("model")
        self.save()
        with self.assertRaisesRegex(ValueError, "model must be"):
            runner.read_config(self.path)

    def test_nested_paths_resolve_from_config_and_preserve_bare_interpreters(self):
        self.config["analysis_python"] = "python3"
        self.config["rfd4"].update(root="native/rfd4", script="./native/run.sh",
                                   checkpoint_bundle="~/benchmark-test/rfd4-weights")
        self.config["boltzgen"].update(root="native/bg", python="python",
                                       checkpoint="weights/bg.ckpt", moldir="~/benchmark-test/mols")
        self.config["rfd"].update(root="~/benchmark-test/rfd", python="./env/bin/python",
                                  checkpoint="weights/rfd.ckpt")
        self.save()
        resolved = runner.read_config(self.path)
        self.assertEqual(resolved["analysis_python"], "python3")
        for model, field, relative in (("rfd4", "root", "native/rfd4"),
                                       ("rfd4", "script", "native/run.sh"),
                                       ("boltzgen", "root", "native/bg"),
                                       ("boltzgen", "checkpoint", "weights/bg.ckpt"),
                                       ("rfd", "python", "env/bin/python"),
                                       ("rfd", "checkpoint", "weights/rfd.ckpt")):
            with self.subTest(model=model, field=field):
                self.assertEqual(resolved[model][field], str(self.directory / relative))
        for model, field, suffix in (("rfd4", "checkpoint_bundle", "rfd4-weights"),
                                     ("boltzgen", "moldir", "mols"), ("rfd", "root", "rfd")):
            self.assertEqual(resolved[model][field], str(Path.home() / "benchmark-test" / suffix))
        self.assertEqual(resolved["boltzgen"]["python"], "python")
        self.config["analysis_python"] = "./env/bin/analysis-python"
        self.save()
        self.assertEqual(runner.read_config(self.path)["analysis_python"],
                         str(self.directory / "env/bin/analysis-python"))

    def test_rfd4_backbone_temperature_changes_only_requested_sampler_setting(self):
        self.prepare()
        original = {task["row"]["hotspot_id"]: task["command"] for task in self.tasks("rfd4")}
        self.config["rfd4"]["bb_ca_tsr_k"] = 1.0
        self.save()
        self.prepare()
        override = "generation.model.bb_ca.simulation_step_params.tsr_k=1.0"
        for task in self.tasks("rfd4"):
            self.assertIn(override, task["command"])
            self.assertEqual([argument for argument in task["command"] if argument != override],
                             original[task["row"]["hotspot_id"]])
        self.assertEqual(runner.common.read_run_settings(self.root)["rfd4"]["bb_ca_tsr_k"], 1.0)

    def test_boltzgen_group_seed_refreshes_with_configuration(self):
        self.config["model"] = "boltzgen"
        self.save()
        self.prepare()
        self.config.update(seed=73, samples_per_hotspot=75, peptide_length=7)
        self.save()
        self.prepare()
        work = self.root / "_work/boltzgen/target"
        payload = yaml.safe_load((work / "input.yaml").read_text())
        groups = yaml.safe_load((work / "hotspot_groups.yaml").read_text())["groups"]
        self.assertEqual({group["seed"] for group in groups}, {73})
        self.assertEqual(payload["seed"], 73)
        self.assertEqual(payload["samples_per_hotspot"], 75)
        self.assertTrue(all(spec["entities"][1]["protein"]["sequence"] == 7 for spec in payload["designs"].values()))

    def test_missing_pdb_list_preserves_settings_and_retry_uses_current_seed(self):
        self.config["model"] = "boltzgen"
        self.save()
        self.prepare()
        before = (self.root / "settings.yaml").read_bytes()
        self.config["seed"] = 73
        self.save()
        pdb_list = self.directory / "pdb_paths.txt"
        pdb_list.unlink()
        with self.assertRaises(FileNotFoundError):
            runner.run(self.path, prepare_only=True)
        self.assertEqual((self.root / "settings.yaml").read_bytes(), before)
        pdb_list.write_text("native.pdb\n")
        self.prepare()
        groups = yaml.safe_load((self.root / "_work/boltzgen/target/hotspot_groups.yaml").read_text())["groups"]
        self.assertEqual({group["seed"] for group in groups}, {73})
        self.assertEqual(runner.common.read_run_settings(self.root)["seed"], 73)

    def test_failed_validation_then_reverted_seed_rebuilds_empty_groups(self):
        self.config["model"] = "boltzgen"
        self.save()
        self.prepare()
        before = (self.root / "settings.yaml").read_bytes()
        work = self.root / "_work/boltzgen/target"
        evidence = {work / "model.log": b"preparation diagnostic before validation\n",
                    work / "generation_attempts.yaml": b"[]\n"}
        for path, content in evidence.items():
            path.write_bytes(content)
        self.config["seed"] = 73
        self.save()
        with patch.object(runner, "validate_task_inputs", side_effect=ValueError("validation failed")):
            with self.assertRaisesRegex(ValueError, "validation failed"):
                runner.run(self.path, prepare_only=True)
        self.assertEqual((self.root / "settings.yaml").read_bytes(), before)
        groups_path = work / "hotspot_groups.yaml"
        self.assertEqual({group["seed"] for group in yaml.safe_load(groups_path.read_text())["groups"]}, {73})
        self.config["seed"] = 42
        self.save()
        self.prepare()
        self.assertEqual({group["seed"] for group in yaml.safe_load(groups_path.read_text())["groups"]}, {42})
        self.assertEqual({path: path.read_bytes() for path in evidence}, evidence)

    def test_first_failed_preparation_does_not_create_settings(self):
        (self.directory / "pdb_paths.txt").unlink()
        with self.assertRaises(FileNotFoundError):
            runner.run(self.path, prepare_only=True)
        self.assertFalse((self.root / "settings.yaml").exists())

    def test_new_output_and_explicit_final_paths_work_before_settings_exist(self):
        self.config.update(output_dir="independent/output", final_dir="delivery")
        self.save()
        self.root = self.directory / "independent/output"
        self.assertFalse((self.root / "settings.yaml").exists())
        self.prepare()
        tasks = self.tasks("rfd4")
        self.assertEqual(len(tasks), 2)
        for task in tasks:
            self.assertEqual(task["row"]["run_root"], str(self.root))
            self.assertEqual(task["results_dir"], str(self.directory / "independent/output/results/analysis/target"))
            self.assertTrue(Path(task["generated_glob"]).is_relative_to(self.root / "results"))
        self.assertFalse((self.directory / "run").exists())
        self.assertFalse((self.root / "final").exists())

    def test_rfd_uses_current_overrides_without_full_native_config_copies(self):
        self.config.update(model="rfd", seed=9, samples_per_hotspot=7, peptide_length=4)
        self.save()
        self.prepare()
        for task in self.tasks("rfd"):
            self.assertIn("+inference.seed=9", task["command"])
            self.assertIn("inference.num_designs=7", task["command"])
            self.assertFalse(any(arg in ("--config-path", "--config-name") for arg in task["command"]))
        self.assertFalse(list((self.root / "_work/rfd/target").glob("A[0-9].yaml")))

    def test_resource_update_preserves_generated_native_inputs(self):
        self.prepare()
        self.output("rfd4")
        work = self.root / "_work/rfd4/target"
        before = {path: path.read_bytes() for path in work.glob("*.yaml")}
        self.config.update(gpu_count=1, cpu_threads=2, disk_reserve_GiB=75)
        self.save()
        self.prepare()
        self.assertEqual({path: path.read_bytes() for path in before}, before)
        saved = runner.common.read_run_settings(self.root)
        self.assertEqual((saved["gpus"], saved["cpu_threads"], saved["disk_reserve_GiB"]), ([0], 2, 75))

    def test_scientific_change_rejects_mixing_existing_outputs_before_writes(self):
        self.prepare()
        self.output("rfd4")
        before = (self.root / "settings.yaml").read_bytes()
        original = deepcopy(self.config)
        for name, value in (("seed", 73), ("peptide_length", 7), ("samples_per_hotspot", 21)):
            with self.subTest(name=name):
                self.config = {**original, name: value}
                self.save()
                with self.assertRaisesRegex(ValueError, name):
                    runner.run(self.path, prepare_only=True)
                self.assertEqual((self.root / "settings.yaml").read_bytes(), before)
        self.config = original
        self.config["rfd4"]["recycle_strategy"] = "changed_strategy"
        self.save()
        with self.assertRaisesRegex(ValueError, "model settings"):
            runner.run(self.path, prepare_only=True)
        self.assertEqual((self.root / "settings.yaml").read_bytes(), before)

    def test_crop_change_cannot_silently_reuse_other_shared_inputs(self):
        self.config["crop"] = {"deletions": {"target": ["A200-"]}}
        self.save()
        with self.assertRaisesRegex(ValueError, "new inputs_dir"):
            runner.run(self.path, prepare_only=True)

    def test_explicit_linear_reference_preserves_existing_scientific_conditions(self):
        self.prepare()
        self.output("rfd4")
        self.config["reference_type"] = "linear"
        self.save()
        self.prepare()

    def test_cyclic_configuration_resolves_dataset_paths_from_its_directory(self):
        document = {"benchmark": {**self.config, "reference_type": "cyclic"},
                    "dataset": {"source_dir": "sources", "representatives_dir": "sources/representatives"},
                    "selection": {"representatives": ["3WNF"]}}
        self.path.write_text(yaml.safe_dump(document))
        settings = runner.read_config(self.path)
        self.assertEqual(settings["dataset"]["source_dir"], str(self.directory / "sources"))
        self.assertEqual(settings["selection"], document["selection"])
        self.assertEqual(settings["reference_type"], "cyclic")

    def test_copied_directory_runs_with_configuration_and_pdb_cif_paths(self):
        from Bio.PDB import MMCIFIO, PDBParser

        mapping = Path(runner.read_config(HERE.parent / "rfd/20261116_linear_5mer/config.yaml")["inputs_dir"]) / "hotspots_mapping.csv"
        row = next(row for row in runner.common.read_csv(mapping)
                   if row["complex_id"] == "1v1t")
        structure = PDBParser(QUIET=True).get_structure("native", row["pdb_path"])
        cif = self.directory / "native_cif.cif"
        writer = MMCIFIO()
        writer.set_structure(structure)
        writer.save(str(cif))
        (self.directory / "pdb_paths.txt").write_text(row["pdb_path"] + "\nnative_cif.cif\n")
        shutil.rmtree(self.directory / "inputs")
        self.config.update(sasa_probe_radius_A=1.4, sasa_sphere_points=100, workers=2)
        self.save()
        copied = self.directory / "benchmark_model"
        shutil.copytree(runner.HERE, copied, ignore=shutil.ignore_patterns("__pycache__"))
        result = subprocess.run(
            [sys.executable, "-I", "-B", str(copied / "run_benchmark.py"),
             "--config", str(self.path), "--prepare-only"],
            cwd=self.directory, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        inputs = self.directory / "inputs"
        rows = runner.common.read_csv(inputs / "hotspots_mapping.csv")
        self.assertEqual({row["complex_id"] for row in rows}, {"1v1t", "native_cif"})
        self.assertEqual(len(self.tasks("rfd4")), len(rows))
        self.assertTrue((inputs / "preparation.yaml").is_file())
        self.assertTrue(all(str(copied / "1_run_rfd4.py") in task["command"]
                            for task in self.tasks("rfd4")))


if __name__ == "__main__":
    unittest.main()
