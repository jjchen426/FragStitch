"""Check complete whole-window measurements and retained sample identities."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import analysis
import benchmark_common as common
import compact_rmsd as compact
from test_reference_analysis import ReferenceAnalysisTest


def windows(length, generated, edges=None):
    records = [{"complex_id": "target", "is_interface": i == 0} for i in range(length)]
    return compact.reference_windows(length, edges or [True] * (length - 1) + [False], generated, records)


class CompactRMSDTest(unittest.TestCase):
    def test_whole_window_is_root_mean_square_and_preserves_start(self):
        native = np.zeros((2, 4, 3))
        native[1, :, 0] = 10
        generated = native.copy()
        generated[1, :, 1] = 3
        measured, starts = compact.whole_window_rmsds(native, generated, windows(2, 2))
        self.assertAlmostEqual(measured[-1], 3 / np.sqrt(2))
        self.assertEqual(starts[-1], 0)
        self.assertNotEqual(measured[-1], 3)
        extended = np.concatenate([np.full((1, 4, 3), 99.), native])
        measured, starts = compact.whole_window_rmsds(native, extended, windows(2, 3))
        self.assertEqual(measured[-1], 0)
        self.assertEqual(starts[-1], 1)

    def test_forward_order_and_length_nine(self):
        native = np.zeros((9, 4, 3))
        native[:, :, 0] = np.arange(9)[:, None] ** 2
        schema = windows(9, 9)
        forward, _ = compact.whole_window_rmsds(native, native, schema)
        reverse, _ = compact.whole_window_rmsds(native, native[::-1], schema)
        self.assertEqual(schema["window_length"][-1], 9)
        self.assertEqual(forward[-1], 0)
        self.assertGreater(reverse[-1], 20)
        self.assertEqual(len(schema["window_length"]), 45)

    def test_cyclic_wrap_and_interface_annotations(self):
        schema = windows(4, 2, [True] * 4)
        np.testing.assert_array_equal(schema["native_indices"][-1], [3, 0])
        self.assertEqual(schema["interface_count"][-1], 1)
        self.assertIn(0, schema["interface_count"])
        open_chain = windows(4, 2)
        self.assertEqual(len(open_chain["window_length"]), 7)
        broken = windows(4, 2, [True, False, True, False])
        np.testing.assert_array_equal(broken["native_indices"][-2:], [[0, 1], [2, 3]])
        native = np.arange(48, dtype=float).reshape(4, 4, 3)
        measured, starts = compact.whole_window_rmsds(native, native[[3, 0]], schema)
        self.assertEqual(measured[-1], 0)
        self.assertEqual(starts[-1], 0)

    def test_measurement_keeps_missing_invalid_slots_and_pickle_free_metadata(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            task_path, row, receptor, peptide, indices, _ = ReferenceAnalysisTest().fixture(root, 9, [True] * 12)
            task = yaml.safe_load(task_path.read_text())
            task["generated_glob"] = str(root / "sample_*.cif")
            common.write_yaml(task_path, task)
            (root / "sample_1.cif").write_text("invalid structure\n")
            settings = {"peptide_length": 9, "samples_per_hotspot": 3}
            bundle = compact.measure_target([task_path], settings)
            np.testing.assert_array_equal(bundle["status"], [["ok", "invalid", "missing"]])
            self.assertTrue(np.isinf(bundle["rmsd_A"][0, 1:]).all())
            self.assertTrue((bundle["best_generated_start"][0, 1:] == -1).all())
            self.assertTrue(bundle["error"][0, 1])
            self.assertEqual(bundle["error"][0, 2], "")
            self.assertEqual(len(bundle["residue_min_rmsd"]), 12)
            position = np.flatnonzero((bundle["window_length"] == 9)
                                      & (bundle["native_indices"][:, 0] == 10))[0]
            self.assertLess(bundle["window_min_rmsd"][position], 1e-10)
            self.assertEqual(bundle["best_generated_start"][0, 0, position], 0)
            path = root / "complete.npz"
            np.savez_compressed(path, **bundle)
            with np.load(path, allow_pickle=False) as saved:
                metadata = json.loads(str(saved["metadata_json"]))
                self.assertEqual(metadata["native_records"][11]["is_interface"], False)
                self.assertEqual(metadata["settings"], settings)
                for name, value in bundle.items():
                    np.testing.assert_array_equal(saved[name], value)

    def test_cached_mapping_preserves_values_and_validation(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            _, row, receptor, _, _, _ = ReferenceAnalysisTest().fixture(root, 2, [True] * 12)
            mapping = common.read_csv(row["model_residue_mapping"])
            expected = analysis.sample_backbone(root / "sample_0.cif", row, receptor, peptide_length=2)
            with patch.object(analysis, "read_csv", side_effect=AssertionError("Mapping was reread")):
                actual = analysis.sample_backbone(root / "sample_0.cif", row, receptor,
                                                  peptide_length=2, mapping=mapping)
                np.testing.assert_array_equal(actual[0], expected[0])
                self.assertEqual(actual[1:], expected[1:])
                with self.assertRaisesRegex(ValueError, "length"):
                    analysis.sample_backbone(root / "sample_0.cif", row, receptor,
                                             peptide_length=3, mapping=mapping)
                with self.assertRaises(KeyError):
                    analysis.sample_backbone(root / "sample_0.cif", row, receptor, peptide_length=2,
                                             mapping=[{**mapping[0], "output_residue": "999"}, *mapping[1:]])

    def test_target_tree_scanned_once_without_raw_and_glob_offset_and_duplicates(self):
        with tempfile.TemporaryDirectory() as folder:
            raw = Path(folder) / "results/target"
            (raw / "nested").mkdir(parents=True)
            for name in ("a_1.cif", "b_1.cif"):
                (raw / name).touch()
            (raw / "nested/a_2.cif").touch()
            source = Path(folder) / "old_results"
            source.mkdir()
            (source / "a_1.cif").touch()
            navigation = Path(folder) / "_work/sources"
            navigation.mkdir(parents=True)
            (navigation / "target").symlink_to(source, target_is_directory=True)
            tasks = [{"generated_glob": str(raw / f"**/{name}_*.cif"),
                      "sample_regex": rf"{name}_(\d+)\.cif", "sample_offset": 1}
                     for name in ("a", "b")]
            original = Path.rglob
            scanned = []
            def tracked(path, pattern):
                scanned.append(path)
                return original(path, pattern)
            with patch.object(Path, "rglob", tracked):
                slots = compact.sample_paths(tasks, 2)
            self.assertEqual(scanned, [raw])
            self.assertEqual(set(slots[0]), {0, 1})
            self.assertEqual(set(slots[1]), {0})
            (raw / "nested/a_1.cif").touch()
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                compact.sample_paths(tasks, 2)


if __name__ == "__main__":
    unittest.main()
