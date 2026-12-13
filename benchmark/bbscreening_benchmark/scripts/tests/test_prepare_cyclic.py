"""Compare cyclic source preparation with the existing scientific reference inputs."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "benchmark_model"))
import benchmark_common as common
import prepare_cyclic
import run_benchmark as runner


class CyclicPreparationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        definition = HERE.parent / "rfd4/archive/20261117_cyclic_5mer_old_hotspot_bb_ca_tsr_k16/config.yaml"
        cls.previous_inputs = Path(runner.read_config(definition)["inputs_dir"])
        dataset = HERE.parents[3] / "dataset/cyclic_targets"
        if not (cls.previous_inputs / "hotspots_mapping.csv").is_file() or not dataset.is_dir():
            raise unittest.SkipTest("Existing cyclic reference cohort is unavailable")
        temporary = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temporary.cleanup)
        cls.root = Path(temporary.name)
        cls.inputs = cls.root / "shared/inputs"
        cls.final = cls.root / "final"
        cls.settings = runner.read_config(HERE.parent / "rfd/20261117_cyclic_5mer/config.yaml")
        cls.settings.update(inputs_dir=str(cls.inputs), final_dir=str(cls.final),
                            output_dir=str(cls.root / "run"), peptide_length=3,
                            samples_per_hotspot=7, models=["rfd4", "boltzgen"], workers=2,
                            dataset={"source_dir": str(dataset),
                                     "representatives_dir": str(dataset / "homology/nonredundant")})
        exported = Path(cls.settings["dataset"]["representatives_dir"])
        cls.listing = cls.root / "sources.txt"
        cls.listing.write_text("# Representative source proteins; paired peptides use dataset metadata.\n" +
                               "".join(str(exported / pdb / f"{pdb}_protein.pdb") + "\n"
                                       for pdb in cls.settings["selection"]["representatives"]))
        cls.listing_before = cls.listing.read_bytes()
        with patch.object(prepare_cyclic, "ProcessPoolExecutor", wraps=prepare_cyclic.ProcessPoolExecutor) as pool:
            prepare_cyclic.prepare_hotspots(cls.listing, cls.settings["output_dir"], settings=cls.settings)
            pool.assert_called_once_with(max_workers=2)

    def test_hotspots_use_only_current_representative_distance_and_full_receptor_sasa(self):
        path_fields = {"run_root", "pdb_path", "reference_json", "reference_npz",
                       "receptor_pdb", "receptor_cif", "residue_mapping"}
        old = common.read_csv(self.previous_inputs / "hotspots_mapping.csv")
        current = common.read_csv(self.inputs / "hotspots_mapping.csv")
        self.assertEqual(len(current), 588)
        self.assertEqual(len({row["complex_id"] for row in current}), 24)
        self.assertTrue(all("run_root" not in row for row in current))
        keys = lambda records: {(row["complex_id"], row["hotspot_id"]) for row in records}
        self.assertTrue(all(float(row["distance_A"]) <= 5 and float(row["sasa_A2"]) > 0 for row in current))
        mappings = common.read_csv(self.inputs / "residue_mapping.csv")
        distance_eligible = [row for row in mappings if float(row["distance_A"]) <= 5]
        self.assertEqual(len(distance_eligible), 596)
        self.assertEqual(keys(current), {
            (row["complex_id"], row["source_chain"] + (row["source_residue"] + row["source_insertion_code"]).replace("-", "m"))
            for row in distance_eligible if float(row["sasa_A2"]) > 0})
        zero_sasa = [row for row in mappings if float(row["distance_A"]) <= 5 and float(row["sasa_A2"]) == 0]
        self.assertEqual(len(zero_sasa), 8)
        atom_fields = {"hotspot_rule", "hotspot_atoms", "missing_hotspot_atoms"}
        corrected = common.read_csv(HERE.parents[3] / "runs/rfdscreening/bbscreening_benchmark/shared" /
                                    "20261123_rfd4_sidechain_fixed_cyclic/inputs/hotspots_mapping.csv")
        corrected_by_key = {(row["complex_id"], row["hotspot_id"]): row for row in corrected}
        old_by_key = {(row["complex_id"], row["hotspot_id"]): row for row in old}
        for row in current:
            before = old_by_key[(row["complex_id"], row["hotspot_id"])]
            self.assertEqual({key: value for key, value in row.items() if key not in path_fields | atom_fields | {"sasa_A2"}},
                             {key: value for key, value in before.items() if key not in path_fields | atom_fields | {"supporting_pdbs", "sasa_A2"}})
            expected = corrected_by_key[(row["complex_id"], row["hotspot_id"])]
            self.assertEqual({key: row[key] for key in atom_fields},
                             {key: expected[key] for key in atom_fields})
        self.assertEqual(common.read_csv(self.inputs / "native_windows.csv"),
                         common.read_csv(self.previous_inputs / "native_windows.csv"))
        for before, after in zip(common.read_csv(self.previous_inputs / "selection.csv"),
                                 common.read_csv(self.inputs / "selection.csv")):
            for key in before.keys() & after.keys() - {"hotspots"}:
                self.assertEqual(after[key], before[key], (before["pdb_id"], key))
        self.assertFalse((self.inputs / "reference_eligibility.csv").exists())
        self.assertFalse((self.inputs / "hotspot_sources.csv").exists())
        self.assertEqual(common.read_csv(self.inputs / "crop_near_residues.csv"),
                         common.read_csv(self.previous_inputs / "crop_near_residues.csv"))

    def test_preserves_structures_topology_and_all_residue_mappings(self):
        mapping = common.read_csv(self.inputs / "residue_mapping.csv")
        combined = []
        for pdb in self.settings["selection"]["representatives"]:
            cid = pdb.lower()
            old, current = self.previous_inputs / cid, self.inputs / cid
            for name in ("receptor.pdb", "receptor.cif", "reference.pdb", "reference.cif"):
                self.assertEqual((current / name).read_bytes(), (old / name).read_bytes(), f"{cid}/{name}")
            current_reference = json.loads((current / "reference.json").read_text())
            old_reference = json.loads((old / "reference.json").read_text())
            for field in ("source_protein", "source_peptide"):
                # A second checkout may refer to the same archived file under a different mount point.
                self.assertTrue(Path(current_reference.pop(field)).samefile(old_reference.pop(field)), (cid, field))
            self.assertEqual(current_reference, old_reference)
            with np.load(current / "reference.npz") as new_arrays, np.load(old / "reference.npz") as old_arrays:
                for name in ("receptor", "peptide"):
                    np.testing.assert_array_equal(new_arrays[name], old_arrays[name])
            original_mapping = common.read_csv(old / "residue_mapping.csv")
            new_mapping = common.read_csv(current / "residue_mapping.csv")
            self.assertEqual([{key: value for key, value in row.items() if key not in {"distance_A", "sasa_A2"}}
                              for row in new_mapping],
                             [{key: value for key, value in row.items() if key not in {"distance_A", "sasa_A2"}}
                              for row in original_mapping])
            combined.extend({"complex_id": cid, **row} for row in new_mapping)
        self.assertEqual(mapping, combined)

    def test_uses_requested_budget_and_preserves_source_list(self):
        summary = yaml.safe_load((self.inputs / "summary.yaml").read_text())
        self.assertEqual((summary["targets"], summary["hotspots"], summary["native_interface_residues"],
                          summary["native_windows"]), (24, 588, 238, 188))
        self.assertEqual(summary["samples_per_model"], 588 * 7)
        self.assertEqual(summary["samples_selected_models"], 588 * 7 * 2)
        self.assertEqual(summary["selected_models"], ["rfd4", "boltzgen"])
        self.assertEqual(self.listing.read_bytes(), self.listing_before)
        self.assertFalse((self.root / "run").exists())
        self.assertFalse(self.final.exists())
        for name in ("hotspots_mapping.csv", "native_windows.csv", "selection.csv",
                     "crop_near_residues.csv", "summary.yaml"):
            self.assertTrue((self.inputs / name).is_file())

    def test_sasa_switch_and_native_interface_cutoff_control_distinct_filters(self):
        source = Path(self.settings["dataset"]["representatives_dir"]) / "1JK4/1JK4_protein.pdb"
        current = [row for row in common.read_csv(self.inputs / "hotspots_mapping.csv") if row["complex_id"] == "1jk4"]
        for name, options in (("include_zero_sasa", {"require_positive_receptor_sasa": False}),
                              ("interface_three", {"native_interface_cutoff_A": 3.0})):
            with self.subTest(name=name):
                root = self.root / name
                root.mkdir()
                listing = root / "sources.txt"
                listing.write_text(str(source) + "\n")
                settings = {**self.settings, **options, "workers": 1, "inputs_dir": str(root / "inputs"),
                            "final_dir": str(root / "final"), "output_dir": str(root / "run"),
                            "selection": {**self.settings["selection"], "representatives": ["1JK4"]}}
                prepare_cyclic.prepare_hotspots(listing, settings["output_dir"], settings=settings)
                self.assertFalse(Path(settings["final_dir"]).exists())
                self.assertTrue((root / "inputs/summary.yaml").is_file())
                self.assertTrue((root / "inputs/crop_near_residues.csv").is_file())
                rows = common.read_csv(root / "inputs/hotspots_mapping.csv")
                records = json.loads((root / "inputs/1jk4/reference.json").read_text())["peptide_records"]
                if name == "include_zero_sasa":
                    self.assertEqual(len(rows), len(current) + 1)
                    self.assertEqual([row["hotspot_id"] for row in rows if float(row["sasa_A2"]) == 0], ["A38"])
                    self.assertTrue(all(float(row["distance_A"]) <= 5 for row in rows))
                else:
                    self.assertEqual([row["hotspot_id"] for row in rows], [row["hotspot_id"] for row in current])
                    self.assertEqual(sum(record["is_interface"] for record in records), 2)
                    self.assertTrue(all(record["is_interface"] == (record["distance_A"] <= 3) for record in records))

    def test_rejects_changed_selected_membership_or_order(self):
        listing = self.root / "reordered.txt"
        paths = self.listing.read_text().splitlines()[1:]
        listing.write_text("\n".join(reversed(paths)) + "\n")
        with self.assertRaisesRegex(ValueError, "representative protein paths in order"):
            prepare_cyclic.prepare_hotspots(listing, self.settings["output_dir"], settings=self.settings)


if __name__ == "__main__":
    unittest.main()
