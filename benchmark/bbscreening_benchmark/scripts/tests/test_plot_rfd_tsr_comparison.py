"""Check that the three-condition comparison uses replacement hotspot definitions."""

import copy
import csv
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from test_plot_final_coverage import bundle

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "final_analysis"))
import plot_rfd_tsr_comparison as comparison


class ComparisonTest(unittest.TestCase):
    def test_combined_seed_data_starts_at_10_with_axis_from_zero(self):
        from matplotlib.figure import Figure

        points = (10, 20, 50, 100, 150, 200)
        mean = np.full((5, len(points), 4), 75.)
        result = (mean, np.zeros_like(mean), [], {"reference": "linear", "lengths": (1, 2, 3, 4, 5)})
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(Figure, "savefig", autospec=True) as save:
                comparison.draw([result], root, root, labels=("Combined",), colors=("#236192",),
                                sample_points=points, markers=("s",))
            fig = save.call_args_list[0].args[0]
            for ax in fig.axes:
                self.assertEqual(ax.get_xlim(), (0., 214.))
                np.testing.assert_array_equal(ax.get_xticks(), points)
                self.assertEqual(ax.lines[0].get_marker(), "s")
                np.testing.assert_array_equal(ax.lines[0].get_xdata(), points)
            with (root / "rfd_vs_rfd4_tsr_k1.csv").open() as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual({int(row["Samples"]) for row in rows}, set(points))

    def test_eight_length_arms_omit_unsupported_panels_and_csv_rows(self):
        from matplotlib.figure import Figure

        labels = tuple(f"{length}mer" for length in range(3, 11))
        colors = (*comparison.COLORS, "#8B5C96", "#B5514A", "#687B42", "#3F8398", "#B45D84")
        results = []
        for generated_length in range(3, 11):
            lengths = (3, 1, 2) if generated_length == 3 else tuple(range(1, min(generated_length, 5) + 1))
            mean = np.broadcast_to(np.asarray(lengths)[:, None, None] * 10.,
                                   (len(lengths), len(comparison.PREFIXES), len(comparison.THRESHOLDS))).copy()
            results.append((mean, np.zeros_like(mean), [], {"reference": "linear", "lengths": lengths}))
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(Figure, "savefig", autospec=True) as save:
                comparison.draw(results, root, root, labels=labels, colors=colors,
                                title="RFD4 length comparison", stem="lengths")
            fig = save.call_args_list[0].args[0]
            self.assertEqual([len(ax.lines) for ax in fig.axes], [8, 8, 8, 7, 6])
            self.assertEqual([line.get_marker() for line in fig.axes[0].lines], ["o", "^", "s", "D", "v", "P", "X", "*"])
            self.assertEqual([text.get_text() for text in fig.legends[0].texts], list(labels))
            self.assertEqual(fig._suptitle.get_text(), "RFD4 length comparison")
            np.testing.assert_array_equal(fig.get_size_inches(), [15.5, 6.5])
            np.testing.assert_array_equal(fig.axes[0].lines[0].get_ydata(), np.full(6, 10.))
            self.assertEqual([call.args[1].name for call in save.call_args_list], ["lengths.png", "lengths.pdf"])
            with (root / "lengths.csv").open() as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 222)
            for label, generated_length in zip(labels, range(3, 11)):
                selected = [row for row in rows if row["Model"] == label]
                self.assertEqual({int(row["Length"]) for row in selected}, set(range(1, min(generated_length, 5) + 1)))
                self.assertEqual(len(selected), min(generated_length, 5) * 6)
                self.assertTrue(all(float(row["Mean_pct"]) == 10 * int(row["Length"]) for row in selected))

    def test_default_draw_preserves_three_arm_output_and_rejects_style_mismatches(self):
        from matplotlib.figure import Figure

        mean = np.full((5, 6, 4), 25.)
        result = (mean, np.zeros_like(mean), [], {"reference": "cyclic", "lengths": (1, 2, 3, 4, 5)})
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(Figure, "savefig", autospec=True) as save:
                comparison.draw([result] * 3, root, root)
            fig = save.call_args_list[0].args[0]
            self.assertEqual([len(ax.lines) for ax in fig.axes], [3] * 5)
            self.assertEqual([line.get_marker() for line in fig.axes[0].lines], ["o", "^", "s"])
            self.assertEqual([line.get_color() for line in fig.axes[0].lines], list(comparison.COLORS))
            self.assertEqual([text.get_text() for text in fig.legends[0].texts], list(comparison.LABELS))
            self.assertEqual(fig._suptitle.get_text(), "RFD vs RFD4 (bb_ca TSR k16/k1): cyclic 5mer")
            self.assertEqual([call.args[1].name for call in save.call_args_list],
                             ["rfd_vs_rfd4_tsr_k1.png", "rfd_vs_rfd4_tsr_k1.pdf"])
            with (root / "rfd_vs_rfd4_tsr_k1.csv").open() as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 90)
            for results, options in (([result] * 2, {}), ([result] * 3, {"colors": comparison.COLORS[:2]}),
                                     ([], {"labels": (), "colors": ()}),
                                     ([result] * 9, {"labels": ("arm",) * 9, "colors": ("black",) * 9})):
                with self.subTest(count=len(results), options=options), self.assertRaisesRegex(ValueError, "matching labels and colors"):
                    comparison.draw(results, root, root, **options)

    def test_replacement_atoms_are_used_for_the_paired_condition_check(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            folders = [root / name for name in ("rfd", "k1", "k16", "updates")]
            fixtures = {}
            for folder in folders:
                path = folder / "test/complete_rmsd.npz"
                path.parent.mkdir(parents=True)
                path.touch()
                data = bundle(("A1",) if folder.name == "updates" else ("A1", "A2"))
                meta = data["metadata"]
                meta["model"] = "rfd" if folder.name == "rfd" else "rfd4"
                meta["generated_length"] = meta["settings"]["peptide_length"] = 5
                meta["settings"]["rfd4"] = {"bb_ca_tsr_k": 1 if folder.name == "k1" else 16}
                for row in meta["task_rows"]:
                    row["receptor_sequence"] = "AAAA"
                    if folder.name in ("k1", "updates") and row["hotspot_id"] == "A1":
                        row["hotspot_atoms"] = "CB"
                fixtures[path] = data
            with patch.object(comparison, "load_bundle", side_effect=lambda path: copy.deepcopy(fixtures[path])):
                shared, excluded = comparison.paired_targets(*folders)
                self.assertEqual(shared, ["test"])
                self.assertEqual(excluded, {label: [] for label in comparison.LABELS})
                fixtures[folders[3] / "test/complete_rmsd.npz"]["metadata"]["task_rows"][0]["hotspot_atoms"] = "CA"
                with self.assertRaisesRegex(ValueError, "hotspot atoms differ"):
                    comparison.paired_targets(*folders)


if __name__ == "__main__":
    unittest.main()
