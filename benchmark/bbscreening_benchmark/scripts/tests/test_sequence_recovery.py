"""Check exact sequence-space counts against explicit small enumerations."""

from collections import Counter
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "final_analysis"))

import analyze_sequence_recovery as a


def brute(rectangle, native, interface, excluded=()):
    counts = Counter()
    sequences = []
    for letters in product(*rectangle):
        if any(all(letter in allowed for letter, allowed in zip(letters, other)) for other in excluded):
            continue
        i = sum(x == y and contact for x, y, contact in zip(letters, native, interface))
        n = sum(x == y and not contact for x, y, contact in zip(letters, native, interface))
        counts[i, n] += 1
        sequences.append("".join(letters))
    return dict(counts), sequences


class SequenceRecoveryTest(unittest.TestCase):
    def test_joint_counts_include_noncontact_sequence_variants(self):
        rectangle = ("AG", "AP", "GP", "AG")
        native, mask = "AAGA", (True, False, True, True)
        expected, _ = brute(rectangle, native, mask)
        self.assertEqual(a.joint_counts(rectangle, native, mask), expected)

    def test_overlapping_intervals_count_each_sequence_once(self):
        rectangles = [("AG", "AP", "GP"), ("AP", "AG", "GP"), ("AG", "AG", "GP")]
        native, mask = "AGP", (True, False, True)
        union = set()
        counted = 0
        for index, rectangle in enumerate(rectangles):
            terms = a.exclusive_terms(rectangle, rectangles[:index])
            expected, sequences = brute(rectangle, native, mask, rectangles[:index])
            observed = a.exclusive_counts(terms, native, mask)
            self.assertEqual(observed, expected)
            counted += sum(observed.values())
            union.update(sequences)
            if observed:
                goal = max(observed, key=lambda k: (k[0], sum(k)))
                sources = [{letter: {"rmsd_A": 1.0} for letter in allowed} for allowed in rectangle]
                representative = a.representative(terms, native, mask, goal, sources)
                self.assertIn(representative, sequences)
                self.assertEqual(sum(x == y and z for x, y, z in zip(representative, native, mask)), goal[0])
        self.assertEqual(counted, len(union))
        all_sequences = {"".join(letters) for rectangle in rectangles for letters in product(*rectangle)}
        self.assertEqual(union, all_sequences)

    def test_missing_noncontact_residue_breaks_continuity(self):
        vocabs = ["A", "", "D", "E", "F", "G"]
        mask = [True, False, True, True, True, True]
        self.assertEqual(a.intervals(vocabs, mask, "full_interface"), [])
        self.assertEqual(a.intervals(vocabs, mask, "continuous_80pct"), [(2, 6)])

    def test_complete_distribution_has_unit_mass(self):
        histogram = {a.Fraction(0): 1, a.Fraction(1, 2): 2, a.Fraction(1): 1}
        stats = a.statistics(histogram)
        self.assertEqual(stats["mean_pct"], 50)
        self.assertEqual(stats["median_pct"], 50)
        self.assertEqual(stats["ge80_pct"], 25)
        self.assertEqual(stats["exact_pct"], 25)


if __name__ == "__main__":
    unittest.main()
