"""Exercise shared dataset references without model execution."""

from pathlib import Path
import sys
import tempfile
import unittest

import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "benchmark_model"))
import gen_hot
import benchmark_common as common
from run_benchmark import read_config


class SharedInputsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.inputs = self.root / "shared/inputs"
        self.inputs.mkdir(parents=True)
        self.mapping = self.inputs / "hotspots_mapping.csv"
        common.write_csv(self.mapping, [{"complex_id": "example", "hotspot_id": "A1",
                                        "receptor_pdb": str(self.inputs / "example.pdb")}])

    def settings(self, name, length):
        root = self.root / name
        root.mkdir()
        settings = {"output_dir": str(root), "inputs_dir": str(self.inputs),
                    "final_dir": str(root / "final"), "peptide_length": length,
                    "analysis_python": sys.executable, "seed": 42, "samples_per_hotspot": 100}
        common.write_yaml(root / "settings.yaml", settings)
        return root, settings

    def test_two_runs_share_assets_and_keep_task_ownership(self):
        original = self.mapping.read_bytes()
        for name, length in (("three", 3), ("five", 5)):
            root, settings = self.settings(name, length)
            local_inputs = root / "_work/inputs"
            local_inputs.mkdir(parents=True)
            self.assertEqual(common.inputs_root(root), self.inputs)
            self.assertEqual(common.read_run_settings(root), settings)
            row = common.group_hotspots(self.mapping, run_root=root)["example"][0]
            task = common.write_task(row, "rfd4", ["true"], root,
                                      str(root / "results/raw/*.cif"), r"design_(\d+)\.cif", settings=settings)
            manifest = common.write_task_manifest("rfd4", [task], run_root=root)
            self.assertEqual(manifest, root / "_work/rfd4/tasks.csv")
            saved = yaml.safe_load(Path(task["task_path"]).read_text())
            self.assertEqual(saved["row"]["run_root"], str(root))
            self.assertEqual(saved["results_dir"], str(root / "results/analysis/example"))
            self.assertEqual(saved["row"]["receptor_pdb"], str(self.inputs / "example.pdb"))
            self.assertFalse(list(local_inputs.iterdir()))
        self.assertEqual(self.mapping.read_bytes(), original)
        self.assertNotIn("run_root", common.read_hotspots(self.mapping)[0])
        self.assertFalse((self.inputs / "_work").exists())

    def test_historical_mapping_keeps_its_layout_and_owner(self):
        root, settings = self.settings("legacy", 3)
        settings.pop("inputs_dir")
        common.write_yaml(root / "settings.yaml", settings)
        inputs = root / "_work/inputs"
        inputs.mkdir(parents=True)
        mapping = inputs / "hotspots_mapping.csv"
        common.write_csv(mapping, common.read_csv(self.mapping))
        self.assertEqual(common.inputs_root(root), inputs)
        self.assertEqual(common.read_run_settings(root), settings)
        self.assertNotIn("run_root", common.group_hotspots(mapping)["example"][0])
        rows = common.read_csv(mapping)
        rows[0]["run_root"] = str(root)
        common.write_csv(mapping, rows)
        self.assertEqual(common.read_hotspots(mapping)[0]["run_root"], str(root))

    def manual_config(self):
        return {"benchmark": {"model": "rfd4", "seed": 42, "samples_per_hotspot": 100,
                              "peptide_length": 3, "gpu_count": 8, "output_dir": "run",
                              "inputs_dir": "shared/inputs", "pdb_list": "pdb_paths.txt",
                              "sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}}

    def test_manual_config_resolves_paths_and_execution_settings(self):
        config = self.root / "config.yaml"
        common.write_yaml(config, self.manual_config())
        settings = read_config(config)
        self.assertEqual(settings["gpus"], list(range(8)))
        self.assertEqual(settings["models"], ["rfd4"])
        self.assertEqual(settings["inputs_dir"], str(self.inputs))
        self.assertEqual(settings["pdb_list"], str(self.root / "pdb_paths.txt"))
        self.assertEqual(settings["final_dir"], str(self.root / "run/final"))
        self.assertEqual(settings["sasa_sphere_points"], 100)

    def test_shared_preparation_omits_run_ownership_from_dataset(self):
        native = Path("/home/junjiechen/work/Dpep_benchmark/dataset/00_compressed/PepSet_dimer/1v1t.pdb")
        if not native.exists():
            self.skipTest("Existing PepSet fixture is unavailable")
        root, settings = self.settings("prepared", 3)
        settings.update(hotspot_distance_max_A=5.0, sasa_probe_radius_A=1.4,
                        sasa_sphere_points=100, workers=1)
        listing = self.root / "pdb_paths.txt"
        listing.write_text(str(native) + "\n")
        saved = (root / "settings.yaml").read_bytes()
        summary = gen_hot.prepare_hotspots(listing, root, settings=settings)
        self.assertEqual((root / "settings.yaml").read_bytes(), saved)
        self.assertEqual(summary["complexes"], 1)
        self.assertEqual(yaml.safe_load((self.inputs / "preparation_summary.yaml").read_text()), summary)
        self.assertEqual(len(common.read_csv(self.inputs / "crop_summary.csv")), 1)
        self.assertFalse(Path(settings["final_dir"]).exists())
        for filename in ("hotspots_mapping.csv", "residue_mapping.csv"):
            rows = common.read_csv(self.inputs / filename)
            self.assertTrue(rows)
            self.assertTrue(all("run_root" not in row for row in rows))
            self.assertTrue(all(Path(row["receptor_pdb"]).parent == self.inputs for row in rows))
        self.assertTrue((self.inputs / "native_windows.csv").is_file())
        self.assertFalse((root / "_work/inputs").exists())
        self.assertEqual(common.read_run_settings(root)["inputs_dir"], str(self.inputs))

    def test_manual_config_rejects_invalid_execution_values(self):
        config = self.root / "config.yaml"
        for name, value in (("peptide_length", 0), ("samples_per_hotspot", True),
                            ("gpu_count", 0), ("seed", -1), ("model", "unknown")):
            with self.subTest(name=name, value=value):
                data = self.manual_config()
                data["benchmark"][name] = value
                common.write_yaml(config, data)
                with self.assertRaises(ValueError):
                    read_config(config)


if __name__ == "__main__":
    unittest.main()
