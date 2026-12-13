"""Check filtered cohorts, merged source selection and cross-length pairing."""

import copy
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tests"))
from test_plot_final_coverage import bundle, save_bundle

SPEC = importlib.util.spec_from_file_location("filtered_comparison_entry", HERE / "plot_benchmark_comparisons.py")
entry = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(entry)
from compact_rmsd import reference_windows


def filtered_data(length=5, hotspots=("A1", "A2")):
    data = bundle(hotspots)
    meta = data["metadata"]
    records = [{"complex_id": "test", "is_interface": True} for _ in range(6)]
    meta.update(generated_length=length, native_records=records, peptide_edges=[True] * 6,
                complete_budget=True, geometry_filter={"thresholds": copy.deepcopy(entry.GEOMETRY_THRESHOLDS)})
    meta["settings"].update(peptide_length=length, rfd4={"bb_ca_tsr_k": 16})
    for row in meta["task_rows"]:
        row["receptor_sequence"] = "AAAA"
    data.update(reference_windows(6, meta["peptide_edges"], length, records))
    data["rmsd_A"] = np.full((len(hotspots), 100, len(data["window_length"])), .5)
    data["interface"] = np.ones(6, dtype=bool)
    return data


class FilteredComparisonTest(unittest.TestCase):
    def test_cross_length_padding_is_allowed_but_membership_must_match(self):
        short, long = filtered_data(3), filtered_data(5)
        self.assertEqual((short["native_indices"].shape[1], long["native_indices"].shape[1]), (3, 5))
        entry.validate_pair(short, long)
        for key in ("hotspot_id", "sample_index"):
            changed = copy.deepcopy(long)
            changed[key][0] = "A9" if key == "hotspot_id" else 99
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, f"membership differs: {key}"):
                entry.validate_pair(short, changed)
        changed = copy.deepcopy(long)
        changed["native_indices"][0, 0] = 1
        with self.assertRaisesRegex(ValueError, "native windows differ"):
            entry.validate_pair(short, changed)

    def test_filtered_reader_rejects_raw_stale_and_incomplete_data(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "test/complete_rmsd.npz"
            valid = filtered_data()
            save_bundle(path, valid)
            self.assertTrue(entry.filtered_bundle(path)["metadata"]["complete_budget"])
            for case in ("raw", "stale", "incomplete", "missing"):
                data = copy.deepcopy(valid)
                if case == "raw":
                    data["metadata"].pop("geometry_filter")
                elif case == "stale":
                    data["metadata"]["geometry_filter"]["thresholds"]["C_N_A"][0] = 1.0
                elif case == "incomplete":
                    data["metadata"]["complete_budget"] = False
                else:
                    data["status"][0, 0] = "missing"
                save_bundle(path, data)
                with self.subTest(case=case), self.assertRaisesRegex(ValueError, "current geometry filter"):
                    entry.filtered_bundle(path)

    def test_merged_rows_and_samples_drive_the_pair_check(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            arm = dict(model="rfd4", length=5, k=16, input=root / "merged")
            merged = filtered_data()
            merged["metadata"]["task_rows"][1]["hotspot_atoms"] = "CB"
            merged["rmsd_A"][1] = 0
            path = arm["input"] / "test/complete_rmsd.npz"
            save_bundle(path, merged)
            loaded = entry.load_arm(arm, path)
            self.assertEqual(loaded["rmsd_A"].shape[1], 100)
            np.testing.assert_array_equal(loaded["rmsd_A"], merged["rmsd_A"])
            entry.validate_pair(loaded, merged)
            with self.assertRaisesRegex(ValueError, "hotspot atoms differ"):
                entry.validate_pair(loaded, filtered_data())

    def test_complete_paths_uses_only_the_merged_condition(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            arm = dict(model="rfd4", input=root / "merged")
            for folder, target in (("base", "old"), ("merged", "current")):
                path = root / folder / target / "complete_rmsd.npz"
                path.parent.mkdir(parents=True)
                path.touch()
            self.assertEqual(set(entry.complete_paths(arm)), {"current"})

    def test_generation_seed_is_explicit_without_changing_draw_slots(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path = root / "test/complete_rmsd.npz"
            data = filtered_data()
            data["metadata"]["settings"]["seed"] = 142
            save_bundle(path, data)
            arm = dict(model="rfd4", length=5, k=16, seed=142)
            loaded = entry.load_arm(arm, path)
            self.assertEqual(loaded["rmsd_A"].shape[1], 100)
            with self.assertRaisesRegex(ValueError, "Generation seed differs"):
                entry.load_arm(dict(arm, seed=42), path)
            entry.write_csv(root / "coverage.csv", [{"Target": "test", "Interface_residues": 6,
                "Coverage_1p0A_pct": 100, "Coverage_1p5A_pct": 100, "Coverage_2p0A_pct": 100}])
            result = entry.analyze_model(root, "rfd4")
            self.assertEqual(result[3]["generation_seed"], 142)
            self.assertEqual(result[3]["seeds"], (42, 43, 44, 45, 46))
            for seed in (True, 142.0, "142", None):
                data["metadata"]["settings"]["seed"] = seed
                save_bundle(path, data)
                with self.subTest(seed=seed), self.assertRaisesRegex(ValueError, "integer generation seed"):
                    entry.filtered_bundle(path)

    def test_independent_seed_labels_preserve_existing_five_panel_style(self):
        from matplotlib.figure import Figure
        arms = entry.sources("linear")["seed"]
        self.assertEqual([arm["seed"] for arm in arms], [42, 142])
        self.assertEqual([arm["k"] for arm in entry.sources("linear")["tsr_k"]], [1, 8, 16])
        self.assertEqual([arm["k"] for arm in entry.sources("cyclic")["tsr_k"]], [1, 4, 8, 16])
        labels = tuple(arm["label"] for arm in arms)
        self.assertEqual(labels, ("RFD4_k16_seed42", "RFD4_k16_seed142"))
        mean = np.full((5, 6, 4), 25.)
        result = (mean, np.zeros_like(mean), [], {"reference": "linear", "lengths": (1, 2, 3, 4, 5)})
        with tempfile.TemporaryDirectory() as temporary, patch.object(Figure, "savefig", autospec=True) as save:
            root = Path(temporary)
            entry.draw([result, result], root, root, labels=labels, colors=entry.COLORS["seed"],
                       title="RFD4 k16 generation seed: linear 5mer", stem="linear")
            figure = save.call_args_list[0].args[0]
            np.testing.assert_array_equal(figure.get_size_inches(), [15.5, 6.5])
            self.assertEqual([len(ax.lines) for ax in figure.axes], [2] * 5)
            self.assertEqual([text.get_text() for text in figure.legends[0].texts], list(labels))
            self.assertEqual([line.get_color() for line in figure.axes[0].lines], list(entry.COLORS["seed"]))

    def test_config_resolves_exact_condition_paths_and_keeps_dataset_groups(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config = root / "config.yaml"
            config.write_text(entry.yaml.safe_dump({
                "group": "seed", "output_dir": "final", "work_dir": "run",
                "datasets": {"linear": [{"label": "seed142", "model": "rfd4", "length": 5,
                                           "k": 16, "seed": 142, "input": "condition"}]}}))
            (root / "final").mkdir()
            with patch.object(entry, "compare", return_value={"targets": 2, "hotspots": 4}) as compare:
                entry.main(config)
            args, kwargs = compare.call_args
            self.assertEqual(args[:2], ("seed", "linear"))
            self.assertEqual(args[2][0]["input"], root / "condition")
            self.assertEqual(args[2][0]["seed"], 142)
            self.assertEqual(kwargs, {"destination": root / "final", "work": root / "run/linear"})
            self.assertTrue((root / "final/README.md").is_file())

    def test_pooled_seed_config_resolves_both_original_sources(self):
        import plot_combined_seed_coverage as pooled
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config = root / "config.yaml"
            config.write_text(entry.yaml.safe_dump({
                "reference": "cyclic", "output_dir": "final", "work_dir": "run",
                "sources": {42: "original42", 142: "original142"}}))
            with patch.object(pooled, "complete_paths", return_value={}) as discover:
                with self.assertRaisesRegex(ValueError, "same complete target set"):
                    pooled.main(config_path=config)
            arms = [call.args[0] for call in discover.call_args_list]
            self.assertEqual([(arm["seed"], arm["input"]) for arm in arms],
                             [(42, root / "original42"), (142, root / "original142")])
            self.assertFalse((root / "final").exists())

    def test_current_sources_have_one_complete_input_per_condition(self):
        for dataset in ("linear", "cyclic"):
            sources = entry.sources(dataset)
            for group in sources.values():
                for arm in group:
                    self.assertNotIn("baseline", arm)
            ks = (1, 4, 8, 16) if dataset == "cyclic" else (1, 8, 16)
            for k, arm in zip(ks, sources["tsr_k"]):
                self.assertEqual(arm["input"], entry.FINAL /
                                 f"rfd4/{'20261122' if k == 16 else '20261124' if k == 4 else '20261123'}_{dataset}_5mer_bb_ca_tsr_k{k}_filtered")
            self.assertEqual(sources["models"][1]["input"], sources["tsr_k"][-1]["input"])
            self.assertEqual([a["length"] for a in sources["fragment_length"]], list(range(3, 11)))
            for length, arm in zip(range(3, 11), sources["fragment_length"]):
                expected = (sources["tsr_k"][-1]["input"] if length == 5 else entry.FINAL /
                            f"rfd4/{'20261122' if length <= 8 else '20261126'}_{dataset}_{length}mer_bb_ca_tsr_k16_filtered")
                self.assertEqual(arm["input"], expected)


if __name__ == "__main__":
    unittest.main()
