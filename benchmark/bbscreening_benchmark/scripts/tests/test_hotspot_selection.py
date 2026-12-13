"""Exercise confirmed atom groups and geometry selection without model inference."""

from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import gemmi
import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import benchmark_common as common
import gen_hot

BACKBONE = ("N", "CA", "C", "O")
GROUPS = {"TYR": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
          "ILE": ("CB", "CG1", "CG2", "CD1"), "THR": ("CB", "OG1", "CG2")}


def residue(name, backbone=8, sidechain=8, *, missing=(), number=1):
    item = gemmi.Residue()
    item.name, item.seqid = name, gemmi.SeqId(number, " ")
    side = GROUPS.get(name, ("CB",))
    for atom_name in (*BACKBONE, *side):
        if atom_name in missing:
            continue
        atom = gemmi.Atom()
        atom.name, atom.element = atom_name, gemmi.Element(atom_name[0])
        atom.pos = gemmi.Position(backbone if atom_name in BACKBONE else sidechain, 0, 0)
        item.add_atom(atom)
    return item


class HotspotSelectionTest(unittest.TestCase):
    def choose(self, name="ILE", bb=8, side=8, missing=(), cutoff=5):
        return common.choose_hotspot_atoms(residue(name, bb, side, missing=missing),
                                          np.zeros((1, 3)), cutoff)

    def test_explicit_tyr_ile_thr_groups_include_every_confirmed_atom(self):
        for name, expected in GROUPS.items():
            with self.subTest(name=name):
                self.assertEqual(self.choose(name, 8, 4), ("TIP", ",".join(expected)))

    def test_contact_priority_inclusive_cutoff_and_backbone_only(self):
        for bb, side in ((2, 5), (5, 5), (8, 5)):
            self.assertEqual(self.choose(bb=bb, side=side)[0], "TIP")
        self.assertEqual(self.choose(bb=5, side=6), ("BB", "N,CA,C,O"))
        self.assertEqual(self.choose(bb=2, side=3, cutoff=2), ("BB", "N,CA,C,O"))

    def test_neither_group_contacts_selects_nearest_and_backbone_on_tie(self):
        for bb, side, expected in ((6, 7, "BB"), (7, 6, "TIP"), (6, 6, "BB")):
            self.assertEqual(self.choose(bb=bb, side=side)[0], expected)

    def test_missing_tip_falls_back_only_without_observed_contact(self):
        self.assertEqual(self.choose(bb=9, side=6, missing=("CD1",)), ("BB", "N,CA,C,O"))
        self.assertEqual(self.choose(bb=2, side=5, missing=("CD1",)),
                         ("TIP", "CB,CG1,CG2,CD1"))
        self.assertEqual(self.choose(bb=9, missing=GROUPS["ILE"]), ("BB", "N,CA,C,O"))

    def test_alanine_prefers_cb_when_both_contact(self):
        self.assertEqual(self.choose("ALA", 2, 5), ("CB", "CB"))
        self.assertEqual(self.choose("ALA", 5, 8), ("BB", "N,CA,C,O"))
        self.assertEqual(self.choose("ALA", 8, 4), ("CB", "CB"))
        self.assertEqual(self.choose("ALA", 6, 6), ("BB", "N,CA,C,O"))

    def test_proline_and_glycine_keep_all_observed_atoms(self):
        for name in ("PRO", "GLY"):
            item = residue(name, 9, 9)
            atom = gemmi.Atom()
            atom.name, atom.element, atom.pos = "OXT", gemmi.Element("O"), gemmi.Position(1, 0, 0)
            item.add_atom(atom)
            self.assertEqual(common.choose_hotspot_atoms(item, np.zeros((1, 3)), 5), ("ALL", "ALL"))

    def test_distances_use_every_native_peptide_heavy_atom(self):
        peptide = np.asarray([[20, 0, 0], [0, 0, 0]])
        self.assertEqual(common.choose_hotspot_atoms(residue("ILE", 8, 4), peptide, 5)[0], "TIP")

    def test_linear_preparation_writes_updated_rules_and_preserves_eligibility(self):
        structure, model = gemmi.Structure(), gemmi.Model("1")
        receptor = gemmi.Chain("A")
        for number, name in enumerate(GROUPS, 1):
            receptor.add_residue(residue(name, 8, 3, number=number))
        receptor.add_residue(residue("ALA", 3, 8, number=4))
        peptide = gemmi.Chain("L")
        peptide.add_residue(residue("ALA", 0, 0))
        model.add_chain(receptor)
        model.add_chain(peptide)
        structure.add_model(model)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "example.pdb"
            structure.write_pdb(str(source))
            inputs = root / "inputs"
            inputs.mkdir()
            settings = {"inputs_dir": str(inputs), "hotspot_distance_max_A": 5,
                        "require_positive_receptor_sasa": True, "native_interface_cutoff_A": 5, "crop": {}}
            sasa = {("A", number, ""): 1.0 for number in range(1, 5)}
            with patch.object(gen_hot, "receptor_sasa", return_value=sasa):
                sites, mapping, _, _ = gen_hot.prepare_complex((source, root, settings))
            self.assertEqual([row["hotspot_id"] for row in sites], ["A1", "A2", "A3", "A4"])
            for row, expected in zip(sites[:3], GROUPS.values()):
                self.assertEqual((row["hotspot_rule"], row["hotspot_atoms"]), ("TIP", ",".join(expected)))
            self.assertEqual((sites[3]["hotspot_rule"], sites[3]["hotspot_atoms"]), ("BB", "N,CA,C,O"))
            self.assertEqual(len(mapping), 4)
            self.assertTrue(all(row["distance_A"] == 3 and row["sasa_A2"] == 1 for row in sites))


if __name__ == "__main__":
    unittest.main()
