"""Check persistent BoltzGen owners and native slot indexing without loading models."""

import importlib.util
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import yaml


HERE = Path(__file__).resolve().parents[1]
SCRIPTS = HERE / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import benchmark_common as common

spec = importlib.util.spec_from_file_location("boltzgen_groups", SCRIPTS / "2_run_bg.py")
bg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bg)


class BoltzGenGroupsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        native = self.root / "native"
        base = native / "src/boltzgen/resources/config/design.yaml"
        base.parent.mkdir(parents=True)
        base.write_text(yaml.safe_dump({
            "data": {"cfg": {}}, "trainer": {}, "writer": {"output_dir": "${output}"},
        }))
        settings = {
            "output_dir": str(self.root), "final_dir": str(self.root / "final"),
            "analysis_python": sys.executable, "seed": 42, "peptide_length": 5, "samples_per_hotspot": 100,
            "boltzgen": {"root": str(native), "python": sys.executable,
                         "checkpoint": str(native / "model.ckpt"), "moldir": str(native / "mols")},
        }
        (self.root / "settings.yaml").write_text(yaml.safe_dump(settings))
        self.mapping = self.root / "_work/inputs/hotspots_mapping.csv"
        self.mapping.parent.mkdir(parents=True)
        self.rows = [
            {"complex_id": cid, "hotspot_id": f"A{index}", "internal_residue": index,
             "receptor_length": length, "run_root": str(self.root),
             "receptor_cif": str(self.root / "_work/inputs" / f"{cid}.cif")}
            for cid, length, count in (("small", 294, 3), ("boundary", 295, 2), ("large", 310, 17))
            for index in range(1, count + 1)
        ]
        common.write_csv(self.mapping, self.rows)

    def prepare(self):
        settings = yaml.safe_load((self.root / "settings.yaml").read_text())
        return common.read_csv(bg.prepare_tasks(self.mapping, settings=settings))

    def work(self, cid="large"):
        return self.root / "_work/boltzgen" / cid

    def configure(self, **values):
        path = self.root / "settings.yaml"
        settings = yaml.safe_load(path.read_text())
        settings.update(values)
        path.write_text(yaml.safe_dump(settings))

    def test_sample_budget_uses_calibrated_divisors(self):
        for samples, batch in ((1, 1), (7, 1), (30, 5), (75, 25), (100, 100), (150, 50), (200, 100)):
            with self.subTest(samples=samples):
                self.configure(samples_per_hotspot=samples)
                jobs = self.prepare()
                self.assertEqual(bg.choose_batch_size(310, samples_per_hotspot=samples), batch)
                payload = yaml.safe_load((self.work() / "input.yaml").read_text())
                self.assertEqual(payload["samples_per_hotspot"], samples)
                self.assertEqual(payload["native_config"]["data"]["cfg"]["multiplicity"], samples // batch)
                self.assertEqual(payload["native_config"]["diffusion_samples"], batch)
                for job in jobs:
                    self.assertEqual(int(job["batch_size"]) * int(job["num_of_batch"]), samples)
                    for path in job["analysis_tasks"].split(";"):
                        task = yaml.safe_load(Path(path).read_text())
                        self.assertEqual(task["batch_size"] * task["num_of_batch"], samples)

    def test_gpu_count_controls_new_groups_and_preserves_saved_owners(self):
        self.configure(gpus=[2, 5, 7])
        jobs = self.prepare()
        self.assertEqual(sum(row["complex_id"] == "large" for row in jobs), 3)
        self.assertEqual(sum(row["complex_id"] == "boundary" for row in jobs), 2)
        plan = self.work() / "hotspot_groups.yaml"
        saved = plan.read_bytes()
        self.configure(gpus=[2])
        self.assertEqual(self.prepare(), jobs)
        self.assertEqual(plan.read_bytes(), saved)

    def test_one_gpu_prepares_one_owner_per_protein(self):
        self.configure(gpus=[5])
        jobs = self.prepare()
        self.assertEqual(len(jobs), 3)
        self.assertFalse((self.work() / "hotspot_groups.yaml").exists())

    def test_group_count_can_exceed_historical_eight_gpu_limit(self):
        self.configure(gpus=list(range(10)))
        jobs = self.prepare()
        self.assertEqual(sum(row["complex_id"] == "large" for row in jobs), 10)

    def test_nondefault_budget_missing_indices_and_completion(self):
        self.configure(samples_per_hotspot=30, gpus=[0])
        self.prepare()
        source = self.work("small") / "input.yaml"
        payload, history = bg.load_run_input(source)
        raw = Path(payload["native_config"]["output"])
        raw.mkdir(parents=True, exist_ok=True)
        keys = list(payload["designs"])
        for index in range(5):
            (raw / f"{keys[0]}_{index:02d}.cif").touch()
        self.assertEqual(bg.missing_batches(keys, raw, 5, 30), (list(range(1, 18)), 5, False))
        (raw / f"{keys[0]}_05.cif").touch()
        indices, completed, mixed = bg.missing_batches(keys, raw, 5, 30)
        self.assertEqual((completed, mixed), (6, True))
        self.assertNotIn(3, indices)
        for key in keys:
            for index in range(30):
                (raw / f"{key}_{index:02d}.cif").touch()
        bg.run_input(source)
        summary = yaml.safe_load(history.read_text())
        self.assertEqual(summary["status"], "complete")
        self.assertEqual(summary["expected_files"], 90)
        self.assertEqual(summary["completed_files"], 90)

    def test_retry_budget_and_seed_remain_per_invocation(self):
        self.configure(samples_per_hotspot=75, seed=123, gpus=[0])
        self.prepare()
        source = self.work("small") / "input.yaml"
        payload, history = bg.load_run_input(source)
        raw = Path(payload["native_config"]["output"])
        raw.mkdir(parents=True, exist_ok=True)
        keys = list(payload["designs"])

        def namespace(value):
            return SimpleNamespace(**{key: namespace(item) for key, item in value.items()}) if isinstance(value, dict) else value

        config = namespace(payload["native_config"])
        dataset = SimpleNamespace(dataset=SimpleNamespace(multiplicity=3))
        task = SimpleNamespace(data=SimpleNamespace(cfg=config.data.cfg, predict_set=dataset),
                               predict_args={}, model_module=SimpleNamespace(predict_args={}), run=Mock())
        calls = []

        def predict(*args, **kwargs):
            batch = task.data.cfg.diffusion_samples
            calls.append((batch, task.data.cfg.multiplicity, dataset.dataset.multiplicity))
            if batch == 25:
                (raw / f"{keys[0]}_00.cif").touch()
                raise RuntimeError("out of memory")
            for index in task.data.predict_set.indices:
                key = keys[index % len(keys)]
                start = index // len(keys) * batch
                for slot in range(start, start + batch):
                    output = raw / f"{key}_{slot:02d}.cif"
                    self.assertFalse(output.exists())
                    output.touch()

        task.lightning_trainer = SimpleNamespace(predict=predict)
        seed_everything = Mock()
        modules = {
            "hydra": SimpleNamespace(utils=SimpleNamespace(instantiate=Mock(return_value=task))),
            "torch": SimpleNamespace(cuda=SimpleNamespace(empty_cache=Mock())),
            "omegaconf": SimpleNamespace(OmegaConf=SimpleNamespace(create=Mock(return_value=config))),
            "pytorch_lightning": SimpleNamespace(seed_everything=seed_everything),
            "torch.utils.data": SimpleNamespace(Subset=lambda dataset, indices: SimpleNamespace(indices=indices)),
        }
        with patch.dict(sys.modules, modules), patch.object(sys, "path", list(sys.path)):
            bg.run_input(source)
        seed_everything.assert_called_once_with(123, workers=True)
        self.assertEqual(calls, [(25, 3, 3), (5, 15, 15), (1, 75, 75)])
        summary = yaml.safe_load(history.read_text())
        self.assertEqual(summary["status"], "complete")
        self.assertEqual(summary["expected_files"], 225)
        self.assertEqual(summary["completed_files"], 225)
        self.assertEqual([attempt["num_of_batch"] for attempt in summary["attempts"]], [3, 15, 75])

    def test_threshold_partition_commands_and_native_selection(self):
        jobs = self.prepare()
        self.assertEqual(len(jobs), 11)
        self.assertEqual(sum(row["complex_id"] == "boundary" for row in jobs), 2)
        self.assertEqual(sum(row["complex_id"] == "large" for row in jobs), 8)
        self.assertFalse((self.work("small") / "hotspot_groups.yaml").exists())
        shared_input = self.work() / "input.yaml"
        self.assertEqual(len(yaml.safe_load(shared_input.read_text())["designs"]), 17)
        seen, seeds, outputs, histories = [], [], set(), set()
        for row in jobs:
            cid = row["complex_id"]
            group_id = row["task_id"].split("__", 1)[1] if "__" in row["task_id"] else None
            payload, history = bg.load_run_input(self.work(cid) / "input.yaml", group_id)
            paths = [Path(path) for path in row["analysis_tasks"].split(";")]
            self.assertEqual(len(paths), int(row["hotspot_count"]))
            selected = []
            for path in paths:
                task = yaml.safe_load(path.read_text())
                key = f"{cid}_{task['row']['hotspot_id']}"
                selected.append(key)
                self.assertEqual(task["generated_glob"], str(Path(payload["native_config"]["output"]) / f"{key}_*.cif*"))
                if group_id:
                    self.assertEqual(task["command"][-2:], ["--group", group_id])
            self.assertEqual(selected, list(payload["designs"]))
            if cid == "large":
                seen.extend(selected)
                seeds.append(payload["seed"])
                outputs.add(payload["native_config"]["output"])
                histories.add(history)
                self.assertEqual(payload["native_config"]["output"], payload["native_config"]["writer"]["output_dir"])
                self.assertEqual(payload["native_config"]["output"], payload["native_config"]["data"]["cfg"]["output_dir"])
                self.assertEqual(Path(row["work_dir"]), self.work(cid))
                self.assertEqual(Path(row["log_path"]).name, f"{group_id}.log")
                self.assertEqual(Path(row["attempts_path"]).name, f"{group_id}.generation_attempts.yaml")
            else:
                self.assertEqual(payload["seed"], int(row["seed"]))
        self.assertEqual(seen, [f"large_A{index}" for index in range(1, 18)])
        self.assertEqual(seeds, [42] * 8)
        self.assertEqual(len(outputs), 8)
        self.assertEqual(len(histories), 8)
        self.assertFalse(list(self.root.rglob("*.sh")))
        self.assertTrue(all("script_path" not in row for row in jobs))

    def test_length_controls_designs_and_group_threshold(self):
        path = self.root / "settings.yaml"
        settings = yaml.safe_load(path.read_text())
        settings["peptide_length"] = 2
        path.write_text(yaml.safe_dump(settings))
        jobs = self.prepare()
        self.assertEqual(sum(row["complex_id"] == "boundary" for row in jobs), 1)
        for cid in ("small", "boundary", "large"):
            payload = yaml.safe_load((self.work(cid) / "input.yaml").read_text())
            self.assertTrue(all(design["entities"][1]["protein"]["sequence"] == 2
                                for design in payload["designs"].values()))
        self.assertEqual(bg.choose_batch_size(323, peptide_length=2), 100)
        self.assertEqual(bg.choose_batch_size(323, peptide_length=9), 50)

    def test_regeneration_preserves_owners_seeds_and_existing_outputs(self):
        self.prepare()
        plan = self.work() / "hotspot_groups.yaml"
        historical = yaml.safe_load(plan.read_text())
        for index, group in enumerate(historical["groups"]):
            group["seed"] = 42 + index
        plan.write_text(yaml.safe_dump(historical))
        before = self.prepare()
        saved = plan.read_bytes()
        payload, _ = bg.load_run_input(self.work() / "input.yaml", "group00")
        output = Path(payload["native_config"]["output"]) / "large_A1_00.cif"
        output.parent.mkdir(parents=True)
        output.write_text("existing native output\n")
        self.assertEqual(self.prepare(), before)
        self.assertEqual(plan.read_bytes(), saved)
        self.assertEqual(output.read_text(), "existing native output\n")
        again, _ = bg.load_run_input(self.work() / "input.yaml", "group00")
        self.assertEqual(again, payload)
        shifted, _ = bg.load_run_input(self.work() / "input.yaml", "group07")
        self.assertEqual(shifted["seed"], 49)

    def test_invalid_owner_membership_is_rejected_before_loading_a_model(self):
        self.prepare()
        source = self.work() / "input.yaml"
        for group in (None, "group99"):
            with self.assertRaises(ValueError):
                bg.run_input(source, group)
        plan_path = self.work() / "hotspot_groups.yaml"
        original = yaml.safe_load(plan_path.read_text())
        for field in ("design_ids", "id", "task_id", "raw_dir"):
            plan = yaml.safe_load(yaml.safe_dump(original))
            plan["groups"][1][field] = plan["groups"][0][field]
            plan_path.write_text(yaml.safe_dump(plan))
            with self.assertRaises(ValueError):
                bg.run_input(source, "group00")
            with self.assertRaises(ValueError):
                self.prepare()

    def test_existing_ungrouped_structures_are_not_redirected(self):
        output = self.root / "results/large/large_A1_00.cif"
        output.parent.mkdir(parents=True)
        output.write_text("existing native output\n")
        with self.assertRaises(ValueError):
            self.prepare()
        self.assertFalse((self.work() / "hotspot_groups.yaml").exists())
        self.assertEqual(output.read_text(), "existing native output\n")

    def test_resume_counts_only_owner_outputs_and_preserves_native_slot_indices(self):
        self.prepare()
        source = self.work() / "input.yaml"
        legacy = yaml.safe_load(source.read_text())
        legacy.pop("samples_per_hotspot")
        source.write_text(yaml.safe_dump(legacy, sort_keys=False))
        first, first_history = bg.load_run_input(source, "group00")
        second, second_history = bg.load_run_input(source, "group01")
        raw = Path(first["native_config"]["output"])
        raw.mkdir(parents=True, exist_ok=True)
        for key in first["designs"]:
            for index in range(100):
                (raw / f"{key}_{index:02d}.cif").write_text("native output\n")
        first_history.write_text(yaml.safe_dump({"attempts": [{"batch_size": 25, "oom": True}]}))
        bg.run_input(source, "group00")
        summary = yaml.safe_load(first_history.read_text())
        self.assertEqual(summary["status"], "complete")
        self.assertEqual(summary["completed_files"], len(first["designs"]) * 100)
        self.assertEqual(summary["seed"], 42)
        self.assertEqual(summary["attempts"], [{"batch_size": 25, "oom": True}])
        self.assertFalse(second_history.exists())
        other_raw = Path(second["native_config"]["output"])
        keys = list(second["designs"])
        indices, completed, mixed = bg.missing_batches(keys, other_raw, 25)
        self.assertEqual(indices, list(range(4 * len(keys))))
        self.assertEqual((completed, mixed), (0, False))
        other_raw.mkdir(parents=True, exist_ok=True)
        for index in range(25):
            (other_raw / f"{keys[0]}_{index:02d}.cif").write_text("native output\n")
        indices, completed, mixed = bg.missing_batches(keys, other_raw, 25)
        self.assertEqual(indices, list(range(1, 4 * len(keys))))
        self.assertEqual((completed, mixed), (25, False))
        (other_raw / f"{keys[0]}_25.cif").write_text("native output\n")
        _, completed, mixed = bg.missing_batches(keys, other_raw, 25)
        self.assertEqual((completed, mixed), (26, True))


if __name__ == "__main__":
    unittest.main()
