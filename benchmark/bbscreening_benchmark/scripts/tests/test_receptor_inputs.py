"""Check shared full-receptor SASA, source crops and saved linear-input equivalence."""

from collections import defaultdict
import copy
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
from run_benchmark import read_config
from receptor_inputs import crop_receptor, receptor_sasa


def residue(number, insertion=" "):
    item = gemmi.Residue()
    item.name, item.seqid = "ALA", gemmi.SeqId(number, insertion)
    return item


class CropInputTest(unittest.TestCase):
    def setUp(self):
        self.full = [(chain, residue(number)) for chain in ("A", "B") for number in range(1, 11)]
        self.distances = np.full(20, 12.0)
        self.distances[[4, 14]] = 4.0
        self.settings = {"hotspot_distance_max_A": 5.0, "crop": {
            "retained_regions": {"example": [["A", "A2", "A8"], ["B", "A2", "A8"]]},
            "spatial_buffer_A": 8.0, "min_sequence_buffer": 3,
            "allowed_spatial_exceptions": {}}}

    def test_chain_specific_inclusive_markers_and_numeric_legacy_endpoints(self):
        keep, diagnostics = crop_receptor("example", self.full, self.distances, self.settings)
        self.assertEqual(np.flatnonzero(keep).tolist(), [*range(1, 8), *range(11, 18)])
        self.assertEqual(diagnostics["minimum_sequence_buffer"], 3)
        self.settings["crop"]["retained_regions"]["example"] = [["A", 2, 8], ["B", 2, 8]]
        np.testing.assert_array_equal(crop_receptor("example", self.full, self.distances, self.settings)[0], keep)
        self.settings["crop"]["retained_regions"]["example"][0][1] = "G2"
        with self.assertRaisesRegex(ValueError, "does not match the native residue"):
            crop_receptor("example", self.full, self.distances, self.settings)

    def test_contact_spatial_and_sequence_checks_share_one_policy(self):
        self.distances[0] = 7.0
        with self.assertRaisesRegex(ValueError, "spatial buffer: A:1"):
            crop_receptor("example", self.full, self.distances, self.settings)
        self.settings["crop"]["allowed_spatial_exceptions"] = {"example": ["A:1"]}
        crop_receptor("example", self.full, self.distances, self.settings)
        self.distances[10] = 7.0
        with self.assertRaisesRegex(ValueError, "spatial buffer: B:1"):
            crop_receptor("example", self.full, self.distances, self.settings)
        self.distances[10] = 4.0
        self.settings["crop"]["allowed_spatial_exceptions"]["example"].append("B:1")
        with self.assertRaisesRegex(ValueError, "generation hotspot radius"):
            crop_receptor("example", self.full, self.distances, self.settings)
        self.distances[[0, 10]] = 12.0
        self.distances[[4, 14]] = 5.5
        self.settings["hotspot_distance_max_A"] = 6.0
        self.settings["crop"]["retained_regions"]["example"] = [["A", "A3", "A7"], ["B", "A2", "A8"]]
        with self.assertRaisesRegex(ValueError, "sequence buffer is only 2"):
            crop_receptor("example", self.full, self.distances, self.settings)

    def test_insertion_codes_and_full_chain_boundaries(self):
        full = [("A", residue(1)), ("A", residue(2)), ("A", residue(2, "A")), ("A", residue(3))]
        config = {"hotspot_distance_max_A": 5.0, "crop": {
            "retained_regions": {"example": [["A", "A2A", "A3"]]}, "min_sequence_buffer": 0}}
        keep, _ = crop_receptor("example", full, np.full(4, 12.0), config)
        self.assertEqual(keep.tolist(), [False, False, True, True])
        self.settings["crop"]["retained_regions"]["example"] = []
        keep, diagnostics = crop_receptor("example", self.full, self.distances, self.settings)
        self.assertTrue(keep.all())
        self.assertIsNone(diagnostics["minimum_sequence_buffer"])


class SasaInputTest(unittest.TestCase):
    def test_full_receptor_chains_occlude_each_other_without_peptide_or_hydrogens(self):
        def write(path, include_other):
            structure = gemmi.Structure()
            model = gemmi.Model("1")
            chains = [("A", 0.0), ("B", 3.0)]
            if include_other:
                chains.append(("L", 1.5))
            for name, offset in chains:
                chain = gemmi.Chain(name)
                item = residue(1)
                atoms = [("N", "N", (0, 0, 0)), ("CA", "C", (1.4, 0, 0)),
                         ("C", "C", (2.2, 1.2, 0)), ("O", "O", (2, 2.4, 0)),
                         ("CB", "C", (1.5, -1.3, 0))]
                if include_other:
                    atoms.append(("H", "H", (-.7, 0, 0)))
                for atom_name, element, xyz in atoms:
                    atom = gemmi.Atom()
                    atom.name, atom.element = atom_name, gemmi.Element(element)
                    atom.pos = gemmi.Position(xyz[0], xyz[1], xyz[2] + offset)
                    item.add_atom(atom)
                chain.add_residue(item)
                model.add_chain(chain)
            structure.add_model(model)
            structure.write_pdb(str(path))

        with tempfile.TemporaryDirectory() as directory:
            source, receptor = Path(directory) / "complex.pdb", Path(directory) / "receptor.pdb"
            write(source, True)
            write(receptor, False)
            config = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}
            joint = receptor_sasa(source, ["A", "B"], config)
            self.assertEqual(joint, receptor_sasa(receptor, ["A", "B"], config))
            separate = sum(receptor_sasa(source, [chain], config)[(chain, 1, "")] for chain in ("A", "B"))
            self.assertLess(sum(joint.values()), separate)
            self.assertEqual(set(joint), {("A", 1, ""), ("B", 1, "")})

    def test_sasa_switch_and_native_window_cutoff_are_effective(self):
        native = Path("/home/junjiechen/work/Dpep_benchmark/dataset/00_compressed/PepSet_dimer/2vzg.pdb")
        if not native.exists():
            self.skipTest("Existing native structure is unavailable")
        config = {"hotspot_distance_max_A": 5.0, "require_positive_receptor_sasa": True,
                  "native_interface_cutoff_A": 5.0, "crop": {}}
        model = common.read_structure(native)[0]
        chain = next(chain for chain in model if chain.name != "L")
        receptor = common.backbone_residues(chain)
        zeros = {(chain.name, r.seqid.num, str(r.seqid.icode).strip()): 0.0 for r in receptor}
        with tempfile.TemporaryDirectory() as directory, patch.object(gen_hot, "receptor_sasa", return_value=zeros):
            config["inputs_dir"] = directory
            positive = gen_hot.prepare_complex((native, directory, config))
            self.assertFalse(positive[0])
            self.assertTrue(positive[2])
            config["require_positive_receptor_sasa"] = False
            config["native_interface_cutoff_A"] = 0.0
            unrestricted = gen_hot.prepare_complex((native, directory, config))
            self.assertTrue(unrestricted[0])
            self.assertFalse(unrestricted[2])


class SavedLinearInputsTest(unittest.TestCase):
    def test_new_schema_preserves_every_saved_linear_mask_and_sasa(self):
        definition = HERE.parent / "rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/config.yaml"
        settings = read_config(definition)
        source = Path(settings["inputs_dir"]) / "residue_mapping.csv"
        if not source.exists():
            self.skipTest("Existing linear reference inputs are unavailable")
        groups = defaultdict(list)
        for row in common.read_csv(source):
            groups[row["complex_id"]].append(row)
        for cid, rows in groups.items():
            with self.subTest(complex_id=cid):
                chain = rows[0]["receptor_chain"]
                full = [(chain, r) for r in common.backbone_residues(common.read_structure(rows[0]["pdb_path"])[0][chain])]
                expected = np.array([row["retained"] == "True" for row in rows])
                positions = np.flatnonzero(expected)
                segments = np.split(positions, np.flatnonzero(np.diff(positions) > 1) + 1)
                def marker(index):
                    item = full[index][1]
                    return f"{common.STANDARD_AA3_TO_AA1[item.name]}{item.seqid.num}{str(item.seqid.icode).strip()}"
                config = copy.deepcopy(settings)
                config["crop"] = {"spatial_buffer_A": 8.0, "min_sequence_buffer": 5,
                                  "retained_regions": {cid: [[chain, marker(segment[0]), marker(segment[-1])]
                                                            for segment in segments]},
                                  "allowed_spatial_exceptions": {cid: [f"{chain}:{row['source_residue']}{row['source_insertion_code']}"
                                       for row in rows if row["retained"] != "True" and float(row["distance_A"]) < 8.0]}}
                distances = np.array([float(row["distance_A"]) for row in rows])
                actual, _ = crop_receptor(cid, full, distances, config)
                np.testing.assert_array_equal(actual, expected)
                sasa = receptor_sasa(rows[0]["pdb_path"], [chain], config)
                self.assertEqual([sasa[(chain, int(row["source_residue"]), row["source_insertion_code"])] for row in rows],
                                 [float(row["sasa_A2"]) for row in rows])


if __name__ == "__main__":
    unittest.main()
