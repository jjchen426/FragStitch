"""Check conservative missing-residue geometry and export preservation."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))

from supplement_dataset import RUN, copy_identical, inspect_gaps, missing_distance_lower_bound
import select_dataset as selection


class SupplementTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = {r["complex_id"]: r for r in selection.read_csv(RUN / "results/dataset_cases.csv")}
        cls.metadata = {r["complex_id"]: r for r in selection.read_csv(
            RUN / "results/dataset_supplement_metadata.csv")}
        cls.config = {"max_covalent_bond_A": 2.0, "internal_missing_exclusion_radius_A": 8.0}

    def test_single_missing_residue_boundary(self):
        self.assertEqual(missing_distance_lower_bound("G", 17, 17), 9)
        self.assertEqual(missing_distance_lower_bound("G", 16, 16), 8)

    def test_longer_sidechain_changes_reachability(self):
        self.assertEqual(missing_distance_lower_bound("GGG", 23, 23), 9)
        self.assertEqual(missing_distance_lower_bound("GRG", 23, 23), 1)

    def test_two_anchor_bound_uses_the_stronger_constraint(self):
        self.assertEqual(missing_distance_lower_bound("G", 10, 20), 12)

    def test_real_missing_lengths_use_entity_positions(self):
        for cid, expected_length in [("4ep2", 5), ("4gq6", 11)]:
            with self.subTest(cid=cid):
                gaps = inspect_gaps(self.cases[cid], self.metadata[cid], self.config)
                lengths = [g["missing_count"] for g in gaps]
                self.assertIn(expected_length, lengths)
                self.assertNotIn(88, lengths)

    def test_all_gaps_must_be_remote(self):
        gaps = inspect_gaps(self.cases["2r7g"], self.metadata["2r7g"], self.config)
        self.assertTrue(any(g["status"] == "outside_8A_by_covalent_bound" for g in gaps))
        self.assertTrue(any(g["status"].startswith("pending_") for g in gaps))

    def test_export_preserves_existing_different_file(self):
        with tempfile.TemporaryDirectory() as directory:
            source, destination = Path(directory) / "source", Path(directory) / "destination"
            source.write_bytes(b"native coordinates\n")
            copy_identical(source, destination)
            self.assertEqual(source.read_bytes(), destination.read_bytes())
            destination.write_bytes(b"user content\n")
            with self.assertRaises(FileExistsError):
                copy_identical(source, destination)
            self.assertEqual(destination.read_bytes(), b"user content\n")


if __name__ == "__main__":
    unittest.main()
