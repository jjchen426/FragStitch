"""Independent checks for native-window coverage and full-cohort replacement."""

import copy
import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[5]
SOURCE = ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/final_analysis/plot_final_coverage.py"
SPEC = importlib.util.spec_from_file_location("plot_final_coverage", SOURCE)
plot = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(plot)


def bundle(hotspots=("A1", "A2")):
    indices = np.asarray([[0, -1], [1, -1], [2, -1], [3, -1], [0, 1], [1, 2], [2, 3], [3, 0]])
    lengths = np.asarray([1, 1, 1, 1, 2, 2, 2, 2])
    records = [{"is_interface": True} for _ in range(4)]
    rows = [{"hotspot_id": h, "receptor_length": 4, "internal_residue": i + 1,
             "hotspot_atoms": "TIP"} for i, h in enumerate(hotspots)]
    return {"window_id": np.asarray([f"w{i}" for i in range(8)]),
            "window_length": lengths, "native_indices": indices, "interface_count": lengths.copy(),
            "sample_index": np.arange(100), "rmsd_A": np.full((len(hotspots), 100, 8), np.inf),
            "hotspot_id": np.asarray(hotspots), "status": np.full((len(hotspots), 100), "ok", dtype="<U7"),
            "interface": np.ones(4, dtype=bool),
            "metadata": {"complex_id": "test", "model": "rfd4", "generated_length": 2,
                         "index_base": 0, "atoms": ["N", "CA", "C", "O"], "native_records": records,
                         "peptide_edges": [True] * 4, "task_rows": rows,
                         "settings": {"seed": 42, "samples_per_hotspot": 100, "peptide_length": 2, "reference_type": "cyclic"}}}


def save_bundle(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, **{k: v for k, v in data.items() if k not in ("metadata", "interface")},
             metadata_json=np.asarray(json.dumps(data["metadata"])))


class FinalCoverageTests(unittest.TestCase):
    def test_whole_window_rmsd_covers_union_not_individual_thresholds(self):
        data = bundle()
        best = np.full(8, np.inf)
        best[0], best[1] = 2.1, .1
        best[4] = np.sqrt((2.1 ** 2 + .1 ** 2) / 2)
        self.assertEqual(plot.covered_count(best, data, 1, 2), 1)
        self.assertEqual(plot.covered_count(best, data, 2, 2), 2)
        best[5] = 1.0
        self.assertEqual(plot.covered_count(best, data, 2, 2), 3)

    def test_cyclic_wrap_and_padding_are_handled_by_native_indices(self):
        data = bundle()
        best = np.full(8, np.inf)
        best[7] = 1.0
        self.assertEqual(plot.covered_count(best, data, 2, 2), 2)
        best[0] = 1.0
        self.assertEqual(plot.covered_count(best, data, 1, 2), 1)
        data["interface"][0] = False
        self.assertEqual(plot.covered_count(best, data, 2, 2), 1)
        self.assertEqual(plot.covered_count(best, data, 1, 2), 0)
        self.assertEqual(plot.covered_count(best, data, 2, 1), 0)

    def test_overlay_replaces_pool_and_preserves_original_membership(self):
        old = bundle()
        old["rmsd_A"][0] = 1.0
        changed = bundle(("A2",))
        changed["rmsd_A"][:] = .5
        changed["metadata"]["task_rows"][0].update(internal_residue="2", receptor_length="4", retained_ranges="1-4")
        result = plot.overlay_bundle(old, changed)
        self.assertEqual(result["hotspot_id"].tolist(), ["A1", "A2"])
        np.testing.assert_array_equal(result["rmsd_A"][0], np.ones((100, 8)))
        np.testing.assert_array_equal(result["rmsd_A"][1], np.full((100, 8), .5))
        changed["native_indices"][7] = [0, 3]
        with self.assertRaisesRegex(ValueError, "schema differs"):
            plot.overlay_bundle(old, changed)

    def test_overlay_rejects_foreign_hotspots_and_receptor_changes(self):
        with self.assertRaisesRegex(ValueError, "outside original membership"):
            plot.overlay_bundle(bundle(), bundle(("A3",)))
        changed = bundle(("A1",))
        changed["metadata"]["task_rows"][0]["internal_residue"] = 99
        with self.assertRaisesRegex(ValueError, "receptor identity differs"):
            plot.overlay_bundle(bundle(), changed)

    def test_invalid_slots_keep_budget_and_contribute_no_matches(self):
        data = bundle(("A1",))
        data["rmsd_A"][:] = 0
        data["status"][:] = "invalid"
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "complete_rmsd.npz"
            save_bundle(path, data)
            loaded = plot.load_bundle(path)
        counts, output, valid = plot.target_resamples(loaded, [np.random.default_rng(s) for s in plot.SEEDS], (1, 2))
        self.assertFalse(counts.any())
        self.assertFalse(valid.any())
        np.testing.assert_array_equal(output, np.tile(plot.PREFIXES, (5, 1)))

    def test_nested_sampling_matches_independent_set_union_and_endpoint_sd_zero(self):
        data = bundle()
        data["rmsd_A"][0, 3, 4] = .5
        data["rmsd_A"][1, 17, 7] = 1.25
        data["rmsd_A"][0, 48, 5] = 1.8
        counts, _, _ = plot.target_resamples(data, [np.random.default_rng(s) for s in plot.SEEDS], (1, 2))
        for repeat, seed in enumerate(plot.SEEDS):
            generator = np.random.default_rng(seed)
            orders = [generator.permutation(100) for _ in range(2)]
            for pi, prefix in enumerate(plot.PREFIXES):
                for ti, threshold in enumerate(plot.THRESHOLDS):
                    found = set()
                    for hi, order in enumerate(orders):
                        for slot in order[:prefix]:
                            for wi in range(4, 8):
                                if data["rmsd_A"][hi, slot, wi] < threshold:
                                    found.update(data["native_indices"][wi].tolist())
                    self.assertEqual(counts[repeat, 1, pi, ti], len(found))
        self.assertTrue(np.all(np.diff(counts, axis=2) >= 0))
        self.assertTrue(np.all(np.diff(counts, axis=3) <= 0))
        np.testing.assert_array_equal(counts[:, :, -1].std(axis=0, ddof=1), np.zeros((2, 4)))
        other = copy.deepcopy(data)
        other["rmsd_A"][:] = data["rmsd_A"]
        paired, _, _ = plot.target_resamples(other, [np.random.default_rng(s) for s in plot.SEEDS], (1, 2))
        np.testing.assert_array_equal(counts, paired)

    def test_full_cohort_overlay_retains_target_without_replacement(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            baseline, changed = root / "baseline", root / "changed"
            for cid in ("test", "unchanged"):
                data = bundle()
                data["metadata"]["complex_id"] = cid
                data["rmsd_A"][0, :, 0] = .5
                save_bundle(baseline / cid / "complete_rmsd.npz", data)
            plot.write_csv(baseline / "coverage.csv", [
                {"Target": cid, "Interface_residues": 4, "Coverage_1p0A_pct": 25,
                 "Coverage_1p5A_pct": 25, "Coverage_2p0A_pct": 25} for cid in ("test", "unchanged")])
            updated = bundle(("A1",))
            updated["rmsd_A"][:, :, 1] = .5
            save_bundle(changed / "test/complete_rmsd.npz", updated)
            mean, sd, rows, metadata = plot.analyze_model(changed, "rfd4", baseline)
            self.assertEqual((metadata["targets"], metadata["hotspots"], metadata["replaced_hotspots"]), (2, 4, 1))
            self.assertEqual(metadata["interface_residues"], 8)
            np.testing.assert_array_equal(mean[0], np.full((6, 4), 25))
            np.testing.assert_array_equal(sd[:, -1], np.zeros((2, 4)))
            self.assertEqual(len(rows), 5 * 2 * 6 * 4)

    def test_two_seed_pool_keeps_200_slots_and_unions_native_positions(self):
        data = bundle(("A1",))
        data["rmsd_A"] = np.full((1, 200, 8), np.inf)
        data["status"] = np.full((1, 200), "invalid", dtype="<U7")
        data["rmsd_A"][0, 3, 4] = .5
        data["rmsd_A"][0, 117, 5] = .5
        data["status"][0, [3, 117]] = "ok"
        prefixes = (10, 100, 150, 200)
        counts, outputs, valid = plot.target_resamples(
            data, [np.random.default_rng(s) for s in plot.SEEDS], (2,), prefixes=prefixes)
        for ri, seed in enumerate(plot.SEEDS):
            order = np.random.default_rng(seed).permutation(200)
            for pi, prefix in enumerate(prefixes):
                found = set()
                if 3 in order[:prefix]:
                    found.update((0, 1))
                if 117 in order[:prefix]:
                    found.update((1, 2))
                np.testing.assert_array_equal(counts[ri, 0, pi], np.full(4, len(found)))
        np.testing.assert_array_equal(outputs, np.tile(prefixes, (5, 1)))
        np.testing.assert_array_equal(valid[:, -1], np.full(5, 2))
        np.testing.assert_array_equal(counts[:, 0, -1], np.full((5, 4), 3))

    def test_existing_linear_5mer_endpoint_matches_exported_coverage(self):
        directory = ROOT / "final/rfdscreening/bbscreening_benchmark/rfd4/20261116-20161117_old/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16"
        path = directory / "1czy/complete_rmsd.npz"
        if not path.exists():
            self.skipTest("The local scientific result fixture is unavailable")
        data = plot.load_bundle(path)
        with (directory / "coverage.csv").open(newline="") as handle:
            row = next(r for r in csv.DictReader(handle) if r["Target"] == "1czy")
        plot.check_endpoint(data, row)

    def test_shared_target_filter_controls_the_macro_average(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            rows = []
            for cid, value in (("shared", .5), ("unpaired", np.inf)):
                data = bundle()
                data["metadata"]["complex_id"] = cid
                data["rmsd_A"][:] = value
                save_bundle(root / cid / "complete_rmsd.npz", data)
                rows.append({"Target": cid, "Interface_residues": 4,
                             **{f"Coverage_{t}A_pct": 100 if cid == "shared" else 0
                                for t in ("1p0", "1p5", "2p0")}})
            plot.write_csv(root / "coverage.csv", rows)
            full = plot.analyze_model(root, "rfd4")
            paired = plot.analyze_model(root, "rfd4", targets=["shared"])
            np.testing.assert_array_equal(full[0], np.full((2, 6, 4), 50))
            np.testing.assert_array_equal(paired[0], np.full((2, 6, 4), 100))
            self.assertEqual(paired[3]["targets"], 1)
            for invalid in ([], ["missing"]):
                with self.assertRaisesRegex(ValueError, "nonempty subset"):
                    plot.analyze_model(root, "rfd4", targets=invalid)

    def test_graphpad_tables_include_the_plotted_mean_and_sd(self):
        mean = np.arange(5 * 6 * 4).reshape(5, 6, 4)
        sd = mean / 10
        backbone = plot.figure_rows(mean, sd, (1,))
        windows = plot.figure_rows(mean, sd, (2, 3, 4, 5))
        self.assertEqual(list(backbone[0]), ["Samples", "RMSD_A", "Mean_pct", "SD_pct"])
        self.assertEqual(list(windows[0]), ["Length", "Samples", "RMSD_A", "Mean_pct", "SD_pct"])
        self.assertEqual((len(backbone), len(windows)), (24, 96))
        selected = [r for r in windows if r["Length"] == 3 and r["RMSD_A"] == 1.5]
        self.assertEqual([r["Samples"] for r in selected], list(plot.PREFIXES))
        self.assertEqual([r["Mean_pct"] for r in selected], mean[2, :, 2].tolist())
        self.assertEqual([r["SD_pct"] for r in selected], sd[2, :, 2].tolist())


if __name__ == "__main__":
    unittest.main()
