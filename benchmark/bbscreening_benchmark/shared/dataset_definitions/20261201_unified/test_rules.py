"""Test threshold boundaries, truncated identities and transitive receiver groups."""

import json
from pathlib import Path
import unittest

from rules import annotate_groups, components, contact_summary, filter_flags, same_uniprot


class RuleTests(unittest.TestCase):
    def setUp(self):
        self.criteria = json.loads((Path(__file__).parent / "config.json").read_text())["criteria"]
        self.row = {"record_id": "a", "peptide_length": 20, "experimental_method": "X-RAY DIFFRACTION",
                    "resolution_A": 2.499, "peptide_type": "linear", "full_peptide_entity_contains_cys": False,
                    "contact_80pct_lt5A": False, "receptor_backbone_completeness": 1.0,
                    "receptor_coordinate_coverage": 1.0}

    def test_strict_contact_distance_inclusive_fraction(self):
        self.assertEqual(contact_summary([4.9, 4.9, 4.9, 4.9, 5.0], 5.0, 0.8), (4, 0.8, True))
        self.assertEqual(contact_summary([4.9, 4.9, 4.9, 5.0, 5.0], 5.0, 0.8), (3, 0.6, False))

    def test_length_and_resolution_boundaries(self):
        self.assertTrue(all(filter_flags(self.row, self.criteria).values()))
        self.assertFalse(filter_flags({**self.row, "peptide_length": 21}, self.criteria)["pass_length"])
        self.assertTrue(filter_flags({**self.row, "resolution_A": 2.5}, self.criteria)["pass_resolution"])
        self.assertFalse(filter_flags({**self.row, "resolution_A": 2.5001}, self.criteria)["pass_resolution"])

    def test_contact_applies_only_to_cyclic_and_cys_only_to_linear(self):
        self.assertTrue(filter_flags(self.row, self.criteria)["pass_contact"])
        cyclic = {**self.row, "peptide_type": "cyclic", "full_peptide_entity_contains_cys": True}
        self.assertFalse(filter_flags(cyclic, self.criteria)["pass_contact"])
        self.assertTrue(filter_flags(cyclic, self.criteria)["pass_cys"])
        self.assertFalse(filter_flags({**self.row, "full_peptide_entity_contains_cys": True}, self.criteria)["pass_cys"])

    def test_same_uniprot_ignores_truncation_but_preserves_composition(self):
        first = {"chains": [{"uniprot_ids": ["P1"], "sequence": "A" * 100}]}
        truncated = {"chains": [{"uniprot_ids": ["P1"], "sequence": "G" * 10}]}
        self.assertTrue(same_uniprot(first, truncated))
        extra = {"chains": truncated["chains"] + [{"uniprot_ids": ["P2"]}]}
        self.assertFalse(same_uniprot(first, extra))
        self.assertFalse(same_uniprot(first, {"chains": [{"uniprot_ids": []}]}))

    def test_transitivity_and_representative_after_filters(self):
        rows = [self.row, {**self.row, "record_id": "b", "resolution_A": 2.5001},
                {**self.row, "record_id": "c", "resolution_A": 1.5}]
        edges = [{"record_a": "a", "record_b": "b", "basis": "same_uniprot"},
                 {"record_a": "b", "record_b": "c", "basis": "structure_tm_gt0.5", "tm_score": 0.6}]
        self.assertEqual(components(["a", "b", "c"], edges), [["a", "b", "c"]])
        result = annotate_groups(rows, edges, self.criteria)
        self.assertEqual([row["record_id"] for row in result if row["selected"]], ["c"])
        self.assertEqual(result[0]["selection_status"], "nonrepresentative")
        self.assertEqual(result[1]["selection_status"], "excluded_by_criteria")
        self.assertEqual(result[0]["group_parent_id"], "b")

    def test_other_peptide_type_cannot_bridge_two_groups(self):
        rows = [self.row, {**self.row, "record_id": "b", "peptide_type": "cyclic", "contact_80pct_lt5A": True},
                {**self.row, "record_id": "c"}]
        edges = [{"record_a": "a", "record_b": "b", "basis": "same_uniprot"},
                 {"record_a": "b", "record_b": "c", "basis": "structure_tm_gt0.5", "tm_score": 0.6}]
        result = annotate_groups(rows, edges, self.criteria)
        self.assertTrue(all(row["selected"] for row in result))
        self.assertEqual(len({row["group_id"] for row in result}), 3)
        self.assertTrue(all(row["group_parent_id"] == "" for row in result))

    def test_each_type_selects_its_own_representative(self):
        cyclic = {**self.row, "peptide_type": "cyclic", "contact_80pct_lt5A": True}
        rows = [self.row, {**self.row, "record_id": "b", "resolution_A": 1.5},
                {**cyclic, "record_id": "c"}, {**cyclic, "record_id": "d", "resolution_A": 1.8}]
        edges = [{"record_a": "a", "record_b": "b", "basis": "same_uniprot"},
                 {"record_a": "a", "record_b": "c", "basis": "same_uniprot"},
                 {"record_a": "c", "record_b": "d", "basis": "same_uniprot"}]
        result = annotate_groups(rows, edges, self.criteria)
        self.assertEqual([row["record_id"] for row in result if row["selected"]], ["b", "d"])
        self.assertEqual([row["group_id"] for row in result],
                         ["linear_G001", "linear_G001", "cyclic_G001", "cyclic_G001"])

    def test_best_eligible_resolution_precedes_completeness(self):
        rows = [self.row, {**self.row, "record_id": "b", "resolution_A": 1.5,
                          "receptor_backbone_completeness": 0.8, "receptor_coordinate_coverage": 0.7},
                {**self.row, "record_id": "c", "resolution_A": 1.0, "peptide_length": 21}]
        edges = [{"record_a": "a", "record_b": "b", "basis": "same_uniprot"},
                 {"record_a": "b", "record_b": "c", "basis": "same_uniprot"}]
        result = annotate_groups(rows, edges, self.criteria)
        self.assertEqual([row["record_id"] for row in result if row["selected"]], ["b"])


if __name__ == "__main__":
    unittest.main()
