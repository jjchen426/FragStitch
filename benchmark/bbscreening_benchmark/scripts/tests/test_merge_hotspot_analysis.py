"""Verify full-cache replacement and final export without runtime task changes."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "final_analysis"))
sys.path.insert(0, str(HERE / "benchmark_model"))
import merge_hotspot_analysis as merge
from compact_rmsd import reference_windows
from geometric_filter import THRESHOLDS


def fixture(hotspots, value=3., filtered=False, cyclic=False, prefix="old"):
    records = [{"complex_id": "target", "native_index": i + 1, "is_interface": True, "chain": "P", "source_residue": i + 1,
                "amino_acid": "A"} for i in range(3)]
    bundle = reference_windows(3, [True, True, cyclic], 2, records)
    shape = (len(hotspots), 2)
    bundle.update(hotspot_id=np.asarray(hotspots), sample_index=np.arange(2),
                  rmsd_A=np.full((*shape, len(bundle["window_length"])), value),
                  best_generated_start=np.zeros((*shape, len(bundle["window_length"])), dtype=int),
                  receptor_rmsd_A=np.full(shape, value), status=np.full(shape, "ok"),
                  error=np.full(shape, ""), generated_path=np.full(shape, prefix + "/sample.pdb"),
                  sequence=np.full(shape, "AA"))
    metadata = dict(complex_id="target", model="rfd4", generated_length=2, index_base=0,
                    atoms=["N", "CA", "C", "O"], native_records=records, peptide_edges=[True, True, cyclic],
                    settings={"seed": 42, "samples_per_hotspot": 2, "peptide_length": 2, "rfd4": {}},
                    task_paths=[prefix + "/" + h + ".yaml" for h in hotspots],
                    task_rows=[{"hotspot_id": h, "receptor_length": "3", "hotspot_atoms": prefix} for h in hotspots],
                    complete_budget=True)
    if filtered:
        bundle["geometry_status"] = np.full(shape, "passed")
        bundle["filter_rows"] = np.asarray([(h, s, "passed", "", "", "") for h in hotspots for s in range(2)], dtype=str)
        metadata["geometry_filter"] = {"thresholds": THRESHOLDS}
    bundle["window_min_rmsd"] = bundle["rmsd_A"].min(axis=(0, 1))
    bundle["residue_min_rmsd"] = bundle["window_min_rmsd"][bundle["window_length"] == 1]
    bundle["metadata_json"] = np.asarray(json.dumps(metadata))
    return bundle


class MergeHotspotAnalysisTest(unittest.TestCase):
    def test_all_arrays_metadata_and_order_replace_for_linear_and_cyclic(self):
        for filtered in (False, True):
            for cyclic in (False, True):
                with self.subTest(filtered=filtered, cyclic=cyclic):
                    original = fixture(["B", "A"], filtered=filtered, cyclic=cyclic)
                    revised = fixture(["A"], 0.5, filtered, cyclic, "new_source_with_longer_paths")
                    result = merge.merge_bundles(original, revised, ["A"], original_source="old.npz", revised_source="new.npz")
                    np.testing.assert_array_equal(result["hotspot_id"], ["B", "A"])
                    for key in merge.SAMPLE_KEYS + (("geometry_status",) if filtered else ()):
                        np.testing.assert_array_equal(result[key][0], original[key][0])
                        np.testing.assert_array_equal(result[key][1], revised[key][0])
                    np.testing.assert_array_equal(result["window_min_rmsd"], 0.5)
                    np.testing.assert_array_equal(original["rmsd_A"], 3.)
                    meta = json.loads(str(result["metadata_json"]))
                    self.assertEqual(meta["task_paths"], ["old/B.yaml", "new_source_with_longer_paths/A.yaml"])
                    self.assertEqual(meta["task_rows"][1]["hotspot_atoms"], "new_source_with_longer_paths")
                    self.assertEqual(meta["merge_sources"][0]["hotspots"], ["B"])
                    if filtered:
                        np.testing.assert_array_equal(result["filter_rows"][:, 0], ["B", "B", "A", "A"])

    def test_missing_and_invalid_slots_do_not_reuse_old_values(self):
        original = fixture(["A", "B"], 0.1, True)
        revised = fixture(["A"], 0.5, True)
        revised["status"] = np.asarray([["missing", "invalid"]])
        revised["geometry_status"] = np.asarray([["missing", "filtered"]])
        revised["error"] = np.asarray([["", "Geometry filter: bond"]])
        revised["generated_path"] = np.asarray([["", "new/sample_1.pdb"]])
        revised["filter_rows"] = np.asarray([["A", "1", "filtered", "bond", "2", "1"]])
        result = merge.merge_bundles(original, revised, ["A"])
        self.assertTrue(np.isinf(result["rmsd_A"][0]).all())
        self.assertTrue((result["best_generated_start"][0] == -1).all())
        self.assertEqual(result["generated_path"][0, 0], "")
        self.assertEqual(result["error"][0, 1], "Geometry filter: bond")
        self.assertFalse(json.loads(str(result["metadata_json"]))["complete_budget"])
        np.testing.assert_array_equal(result["filter_rows"][:, 0], ["A", "B", "B"])
        with self.assertRaisesRegex(ValueError, "Revised cache is missing"):
            merge.merge_bundles(original, None, ["A"])
        with self.assertRaisesRegex(ValueError, "membership"):
            merge.merge_bundles(original, revised, ["A", "B"])

    def test_unchanged_target_requires_no_revised_cache(self):
        original = fixture(["B", "A"])
        result = merge.merge_bundles(original, None, [], original_source="old.npz", revised_source="unused.npz")
        for key in merge.SAMPLE_KEYS:
            np.testing.assert_array_equal(result[key], original[key])
        sources = json.loads(str(result["metadata_json"]))["merge_sources"]
        self.assertEqual([source["cache"] for source in sources], ["old.npz"])
        with self.assertRaisesRegex(ValueError, "membership"):
            merge.merge_bundles(original, fixture(["A"]), [])

    def test_incompatible_definitions_fail(self):
        original = fixture(["A", "B"], filtered=True)
        for change in ("geometry", "reference", "seed", "model"):
            revised = fixture(["A"], filtered=True)
            meta = json.loads(str(revised["metadata_json"]))
            if change == "geometry":
                meta["geometry_filter"] = {}
            elif change == "reference":
                meta["native_records"][0]["is_interface"] = False
            elif change == "seed":
                meta["settings"]["seed"] = 43
            else:
                meta["settings"]["rfd4"] = {"other": 1}
            revised["metadata_json"] = np.asarray(json.dumps(meta))
            with self.subTest(change=change), self.assertRaises(ValueError):
                merge.merge_bundles(original, revised, ["A"])

    def test_directory_merge_export_and_incomplete_omission(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for name, data in (("original", fixture(["A", "B"], filtered=True)),
                               ("revised", fixture(["A"], 0.5, filtered=True))):
                target = root / name / "target"
                target.mkdir(parents=True)
                np.savez_compressed(target / "complete_rmsd.npz", **data)
            mapping = root / "mapping.csv"
            mapping.write_text("complex_id,hotspot_id\ntarget,A\n")
            with self.assertRaisesRegex(ValueError, "destination must differ"):
                merge.merge_caches(root / "original", root / "revised", mapping, root / "revised")
            self.assertEqual(merge.merge_caches(root / "original", root / "revised", mapping, root / "merged"), 1)
            self.assertEqual(merge.export_caches(root / "merged", root / "final"), 1)
            output = root / "final"
            self.assertEqual(set(p.name for p in (output / "target").iterdir()),
                             {"complete_rmsd.npz", "residue_min_rmsd.csv", "window_min_rmsd.csv", "filter.csv"})
            self.assertIn("target,3,100.0,100.0,100.0", (output / "coverage.csv").read_text())
            self.assertTrue((output / "recall.csv").exists())
            self.assertTrue((output / "window_coverage.csv").exists())
            self.assertTrue((output / "filter_summary.csv").exists())
            path = root / "merged/target/complete_rmsd.npz"
            bundle = merge.read_bundle(path)
            meta = json.loads(str(bundle["metadata_json"]))
            meta["complete_budget"] = False
            bundle["metadata_json"] = np.asarray(json.dumps(meta))
            path.unlink()
            np.savez_compressed(path, **bundle)
            self.assertEqual(merge.export_caches(root / "merged", output), 0)
            self.assertFalse((output / "target/complete_rmsd.npz").exists())
            self.assertEqual(len((output / "coverage.csv").read_text().splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
