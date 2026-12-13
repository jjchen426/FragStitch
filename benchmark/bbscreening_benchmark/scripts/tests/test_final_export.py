"""Compact export keeps final writes explicit and cached measurements lossless."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import benchmark_common as common
import export_final


class FinalExportTest(unittest.TestCase):
    def add_run(self, base):
        root = base / "run"
        root.mkdir()
        common.write_yaml(root / "settings.yaml", {
            "final_dir": str(base / "final"), "peptide_length": 3,
            "samples_per_hotspot": 100, "reference_type": "cyclic", "models": ["rfd4"]})
        common.write_csv(root / "hotspots_mapping.csv", [
            {"complex_id": "case", "hotspot_id": "A1"},
            {"complex_id": "missing", "hotspot_id": "A2"}])
        return root

    def add_cache(self, root):
        case = common.analysis_root(root) / "case"
        case.mkdir(parents=True)
        records = [{"native_index": i + 1, "chain": "D", "source_residue": i + 2,
                    "source_insertion_code": "A" if i == 0 else "", "resname": "MSE",
                    "amino_acid": "M", "is_interface": i < 2} for i in range(3)]
        bundle = dict(
            metadata_json=np.asarray(json.dumps({"complex_id": "case", "model": "rfd4", "native_records": records,
                                                "complete_budget": True})),
            hotspot_id=np.asarray(["A1"]),
            residue_min_rmsd=np.asarray([0.12345678901234567, 1.5, np.inf]),
            window_min_rmsd=np.asarray([0.12345678901234567, 1.5, np.inf, 1.0, 2.5, 0.5]),
            window_length=np.asarray([1, 1, 1, 2, 2, 2]),
            native_indices=np.asarray([[0, -1], [1, -1], [2, -1], [0, 1], [2, 0], [2, 2]]),
            interface_count=np.asarray([1, 1, 0, 2, 1, 0]),
            status=np.asarray([["ok", "invalid"]]), rmsd_A=np.asarray([[[0.25]]]))
        np.savez_compressed(case / "complete_rmsd.npz", **bundle)
        return case / "complete_rmsd.npz"

    def test_no_cache_is_noop_and_does_not_write_final(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            root = self.add_run(base)
            destination = export_final.export_final(root)
            self.assertEqual(destination, root / "results/review")
            self.assertFalse(destination.exists())
            self.assertFalse((base / "final").exists())

    def test_explicit_export_preserves_ids_thresholds_and_three_files(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            root = self.add_run(base)
            cache = self.add_cache(root)
            review = export_final.export_final(root)
            self.assertTrue((review / "case/complete_rmsd.npz").exists())
            self.assertFalse((base / "final").exists())
            destination = export_final.export_final(root, base / "final")
            case = destination / "case"
            self.assertEqual(sorted(p.name for p in case.iterdir()),
                             ["complete_rmsd.npz", "residue_min_rmsd.csv", "window_min_rmsd.csv"])
            rows = common.read_csv(case / "residue_min_rmsd.csv")
            self.assertEqual(list(rows[0]), export_final.RESIDUE)
            self.assertEqual(rows[0]["Residue"], "D:2A:MSE")
            self.assertEqual(float(rows[0]["Min_RMSD_A"]), 0.12345678901234567)
            self.assertEqual(rows[2]["Min_RMSD_A"], "")
            windows = common.read_csv(case / "window_min_rmsd.csv")
            self.assertEqual(len(windows), 3)
            self.assertEqual((windows[1]["Start"], windows[1]["End"]), ("3", "1"))
            coverage = common.read_csv(destination / "coverage.csv")[0]
            self.assertEqual([float(coverage[k]) for k in export_final.COVERAGE[2:]], [50, 50, 100])
            recall = common.read_csv(destination / "recall.csv")[0]
            self.assertEqual([float(recall[k]) for k in export_final.RECALL[2:]], [0, 50, 50, 50])
            self.assertEqual(cache.read_bytes(), (case / "complete_rmsd.npz").read_bytes())
            before = {p.name: p.read_bytes() for p in case.iterdir()}
            export_final.export_final(root, destination)
            self.assertEqual(before, {p.name: p.read_bytes() for p in case.iterdir()})
            self.assertIn("missing", (destination / "README.md").read_text())

    def test_changed_hotspot_membership_cannot_reuse_cache(self):
        with tempfile.TemporaryDirectory() as folder:
            root = self.add_run(Path(folder))
            self.add_cache(root)
            common.write_csv(root / "hotspots_mapping.csv", [{"complex_id": "case", "hotspot_id": "A9"}])
            with self.assertRaisesRegex(ValueError, "membership"):
                export_final.export_final(root)

    def test_missing_measurement_keeps_existing_cache(self):
        with tempfile.TemporaryDirectory() as folder:
            root = self.add_run(Path(folder))
            cache = self.add_cache(root)
            previous = cache.read_bytes()
            with patch("compact_rmsd.measure_target", return_value={"status": np.asarray([["missing"]])}):
                result = export_final._measure_target(root, "rfd4", "case", [], {})
            self.assertIn("Skipped", result)
            self.assertEqual(cache.read_bytes(), previous)

    def test_recompute_writes_only_complete_expected_target(self):
        with tempfile.TemporaryDirectory() as folder:
            root = self.add_run(Path(folder))
            cache = self.add_cache(root)
            with np.load(cache, allow_pickle=False) as saved:
                bundle = {key: saved[key] for key in saved.files}
            work = root / "_work/rfd4/case"
            work.mkdir(parents=True)
            summary = work / "A1.summary.yaml"
            common.write_yaml(summary, {"status": "complete_budget"})
            task = work / "A1.task.yaml"
            common.write_yaml(task, {"row": {"complex_id": "case", "hotspot_id": "A1"},
                                    "results_dir": str(work), "summary_path": str(summary)})
            with patch("compact_rmsd.measure_target", return_value=bundle) as measure:
                export_final.recompute(root)
            self.assertEqual(measure.call_count, 1)
            self.assertEqual(measure.call_args.args[0], [task])
            with np.load(cache, allow_pickle=False) as saved:
                self.assertTrue(json.loads(str(saved["metadata_json"]))["complete_budget"])
            self.assertFalse((common.analysis_root(root) / "missing/complete_rmsd.npz").exists())

    def test_job_discovery_uses_prepared_models_and_configured_budget(self):
        with tempfile.TemporaryDirectory() as folder:
            root = self.add_run(Path(folder))
            settings = common.read_run_settings(root)
            settings.pop("models")
            settings.update(model="rfd4", samples_per_hotspot=20)
            common.write_yaml(root / "settings.yaml", settings)
            self.assertEqual(export_final.expected_targets(root, "rfd4"), {})
            for model in export_final.MODELS:
                work = root / "_work" / model / "case"
                work.mkdir(parents=True)
                summary = work / "A1.summary.yaml"
                common.write_yaml(summary, {"status": "complete_budget"})
                common.write_yaml(work / "A1.task.yaml", {
                    "row": {"complex_id": "case", "hotspot_id": "A1"},
                    "results_dir": str(work), "summary_path": str(summary)})
            jobs = export_final.complete_target_jobs(root)
            self.assertEqual({job[1] for job in jobs}, {"rfd4"})
            self.assertTrue(all(job[-1]["samples_per_hotspot"] == 20 for job in jobs))
            self.assertFalse(common.analysis_root(root).exists())
            with patch.object(export_final, "_measure_target", return_value="cached") as measure:
                export_final.recompute(root)
            self.assertEqual(measure.call_count, 1)

    def test_migrated_task_uses_existing_summary_beside_task(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "A10.task.yaml"
            common.write_yaml(path, {"results_dir": str(Path(folder) / "old_final")})
            common.write_yaml(path.with_name("A10.summary.yaml"), {"status": "complete_budget"})
            self.assertTrue(export_final._complete_task(path)[1])

    def test_effective_receptor_selection_and_model_hotspot_inputs(self):
        row = {"receptor_length": "3", "receptor_sequence": "AAA", "internal_residue": 108, "hotspot_rule": "TIP", "hotspot_atoms": "CB"}
        reference = {**row, "retained_ranges": "1-3", "internal_residue": "108"}
        export_final._validate_hotspot(row, reference, "rfd4", "task.yaml")
        with self.assertRaisesRegex(ValueError, "receptor selection"):
            export_final._validate_hotspot(row, {**reference, "retained_ranges": "2-4"}, "rfd4", "task.yaml")
        with self.assertRaisesRegex(ValueError, "receptor_sequence"):
            export_final._validate_hotspot(row, {**reference, "receptor_sequence": "ABA"}, "rfd4", "task.yaml")
        changed = {**reference, "hotspot_rule": "BB", "hotspot_atoms": "N,CA,C,O"}
        for model in ("rfd", "boltzgen"):
            export_final._validate_hotspot(row, changed, model, "task.yaml")
        with self.assertRaisesRegex(ValueError, "hotspot_rule"):
            export_final._validate_hotspot(row, changed, "rfd4", "task.yaml")
        with self.assertRaisesRegex(ValueError, "receptor segments"):
            export_final._validate_hotspot(row, {**reference, "segments_json": '[{"source_chain":"B"}]'},
                                           "rfd", "task.yaml")

    def test_supplement_requires_same_scientific_condition(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            root = self.add_run(base)
            supplement = base / "supplement"
            supplement.mkdir()
            settings = common.read_run_settings(root)
            settings["peptide_length"] = 4
            common.write_yaml(supplement / "settings.yaml", settings)
            with self.assertRaisesRegex(ValueError, "peptide_length"):
                export_final.recompute(root, supplement_runs=[supplement])


if __name__ == "__main__":
    unittest.main()
