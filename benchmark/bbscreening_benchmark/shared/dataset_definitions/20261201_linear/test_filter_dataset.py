"""Check inclusion boundaries and the adapter for cached experimental metadata."""

import json
from pathlib import Path
import unittest

import filter_dataset as selection


class SelectionTests(unittest.TestCase):
    def setUp(self):
        self.rules = json.loads((Path(__file__).parent / "config.json").read_text())["selection"]
        self.row = {"experimental_method": "X-RAY DIFFRACTION", "resolution_A": 3.999,
                    "peptide_length": 20, "peptide_sequence": "A" * 20,
                    "peptide_entity_sequence": "A" * 20, "af3_any_pass": False,
                    "receptor_backbone_continuous": False, "peptide_backbone_continuous": False}

    def test_length_boundary_and_relaxed_labels(self):
        self.assertEqual(selection.exclusion_reasons(self.row, self.rules), [])
        self.row["peptide_length"] = 21
        self.assertEqual(selection.exclusion_reasons(self.row, self.rules), ["peptide_too_long"])

    def test_resolution_is_strict(self):
        for resolution in (4.0, 4.1, None):
            with self.subTest(resolution=resolution):
                self.row["resolution_A"] = resolution
                self.assertEqual(selection.exclusion_reasons(self.row, self.rules),
                                 ["resolution_not_better_than_limit"])

    def test_non_xray_is_excluded_even_at_high_resolution(self):
        self.row.update(experimental_method="ELECTRON MICROSCOPY", resolution_A=2.0)
        self.assertEqual(selection.exclusion_reasons(self.row, self.rules), ["not_xray"])

    def test_unobserved_peptide_cys_is_excluded(self):
        self.row["peptide_entity_sequence"] += "C"
        self.assertEqual(selection.exclusion_reasons(self.row, self.rules), ["peptide_contains_cys"])

    def test_observed_cys_is_excluded(self):
        self.row["peptide_sequence"] = "C" + "A" * 19
        self.assertEqual(selection.exclusion_reasons(self.row, self.rules), ["peptide_contains_cys"])

    def test_original_cif_adapter(self):
        path = selection.ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/_work/dataset_supplement/rcsb_cif/1j2x.cif"
        metadata = selection.cif_metadata(path, "1j2x")
        self.assertEqual(metadata["experimental_method"], "X-RAY DIFFRACTION")
        self.assertEqual(metadata["resolution_A"], 2.0)
        self.assertTrue(metadata["entities"])
        self.assertTrue(all(entity["rcsb_id"].startswith("1J2X_") for entity in metadata["entities"]))
        self.assertTrue(any(entity["rcsb_polymer_entity_container_identifiers"]["uniprot_ids"]
                            for entity in metadata["entities"]))


if __name__ == "__main__":
    unittest.main()
