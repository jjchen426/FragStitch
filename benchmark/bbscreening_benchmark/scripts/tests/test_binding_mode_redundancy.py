"""Check conservative peptide correspondence and representative selection."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "final_analysis"))
import analyze_binding_mode_redundancy as review


class BindingModeTest(unittest.TestCase):
    def test_contained_peptide_preserves_the_longer_interface(self):
        errors = np.full((11, 9), 20.0)
        errors[np.arange(2, 11), np.arange(9)] = 0.9
        pairs, stats = review.choose_offset(errors, np.ones(11, bool), np.ones(9, bool))
        self.assertEqual(pairs, list(zip(range(2, 11), range(9))))
        self.assertTrue(review.pose_pass(stats, 2.5))
        self.assertFalse(review.complete_interface(stats))
        row = {"target_a": "long", "target_b": "short", "similar_pose_80pct": True, **stats}
        meta = {"long": {"resolution_A": 2, "peptide_length": 11},
                "short": {"resolution_A": 2, "peptide_length": 9}}
        selected = review.select_representatives(meta, [row], meta)
        self.assertEqual([(r["target"], r["keep"], r["representative"]) for r in selected],
                         [("long", True, "long"), ("short", False, "long")])
        meta["short"]["resolution_A"] = 1
        self.assertTrue(all(r["keep"] for r in review.select_representatives(meta, [row], meta)))

    def test_reversed_direction_cannot_become_a_full_match(self):
        errors = np.full((8, 8), 15.0)
        errors[np.arange(8), np.arange(7, -1, -1)] = 0.2
        _, stats = review.choose_offset(errors, np.ones(8, bool), np.ones(8, bool))
        self.assertFalse(review.pose_pass(stats, 2.5))
        self.assertEqual(len(review.ordered_matches(errors, 2.5)), 1)

    def test_internal_gap_is_only_a_diagnostic_match(self):
        errors = np.full((10, 9), 12.0)
        left = [0, 1, 2, 3, 5, 6, 7, 8, 9]
        errors[left, np.arange(9)] = 0.5
        _, stats = review.choose_offset(errors, np.ones(10, bool), np.ones(9, bool))
        self.assertFalse(review.pose_pass(stats, 2.5))
        self.assertEqual(review.ordered_matches(errors, 2.5), list(zip(left, range(9))))

    def test_receptor_fit_preserves_a_displaced_peptide(self):
        receptor = np.arange(72, dtype=float).reshape(6, 4, 3)
        receptor[:, :, 1] += np.arange(6)[:, None] ** 2
        fixed = receptor[:4].copy()
        moved, rmsd = review.align_peptide(receptor, receptor, fixed + [10, 0, 0])
        self.assertLess(rmsd, 1e-10)
        distances = review.peptide_errors(moved, fixed)
        np.testing.assert_allclose(np.diag(distances), 10)


if __name__ == "__main__":
    unittest.main()
