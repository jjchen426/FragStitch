"""Validate real prepared inputs and coverage without model inference."""

import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

import gemmi
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent
sys.path.insert(0, str(SHARED))
sys.path.insert(0, str(SHARED / "benchmark_model"))
import benchmark_common as common
import analysis
import reference
import run_benchmark as runner


class CyclicBenchmarkTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.settings = runner.read_config(HERE.parents[1] / "rfd/20261117_cyclic_5mer/config.yaml")
        temporary = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temporary.cleanup)
        directory = Path(temporary.name)
        cls.root = directory / "run"
        cls.root.mkdir()
        cls.settings.update(output_dir=str(cls.root), inputs_dir=str(directory / "inputs"),
                            final_dir=str(directory / "final"), models=list(runner.MODELS), workers=2)
        common.write_yaml(cls.root / "settings.yaml", cls.settings)
        scripts = SHARED / "benchmark_model"
        cls.mapping = runner.prepare_inputs(cls.settings, scripts)
        runner.prepare_models(cls.settings, scripts, cls.mapping)
        cls.rows = common.read_csv(cls.mapping)

    def test_current_representative_hotspots_have_positive_full_receptor_sasa(self):
        self.assertEqual(len(self.rows), 588)
        self.assertEqual(len({row["complex_id"] for row in self.rows}), 24)
        self.assertTrue(all(float(row["distance_A"]) <= 5 and float(row["sasa_A2"]) > 0
                            for row in self.rows))
        self.assertTrue(all("supporting_pdbs" not in row for row in self.rows))

    def test_real_target_lengths_and_multichain_mapping(self):
        expected = {"3wnf": 138, "3g5y": 221, "3p72": 220, "4ou3": 341,
                    "4z0d": 149, "5grd": 181, "5jzu": 343, "5tu6": 253, "7ucx": 228}
        groups = common.group_hotspots(self.mapping)
        self.assertEqual(len(groups), 24)
        for cid, rows in groups.items():
            row = rows[0]
            model = gemmi.read_structure(row["receptor_pdb"])[0]
            mapping = common.read_csv(row["residue_mapping"])
            observed = {(c.name, r.seqid.num): r for c in model for r in c}
            self.assertEqual(len(observed), int(row["receptor_length"]))
            self.assertEqual(len(mapping), len(observed))
            if cid in expected:
                self.assertEqual(len(mapping), expected[cid])
            for item in mapping:
                self.assertEqual(observed[(item["input_chain"], int(item["input_residue"]))].name, item["resname"])
        self.assertEqual(len(json.loads(groups["3wnf"][0]["segments_json"])), 3)
        self.assertEqual({r["source_chain"] for r in common.read_csv(groups["5grd"][0]["residue_mapping"])}, {"A"})

    def test_cyclic_and_disulfide_windows_follow_actual_bonds(self):
        closed = [True] * 7
        opened = [True] * 6 + [False]
        self.assertEqual(len(reference.native_runs(7, closed, 5)), 7)
        self.assertEqual(len(reference.native_runs(7, opened, 5)), 3)
        self.assertIn([5, 6, 0, 1, 2], reference.native_runs(7, closed, 5))
        broken = [True, False, True, True, True, True, False]
        self.assertNotIn([0, 1, 2], reference.native_runs(7, broken, 3))
        errors = np.full((5, 7), 9.0)
        for generated, position in enumerate([5, 6, 0, 1, 2]):
            errors[generated, position] = 0.0
        result = analysis.subsegment_errors(errors, closed)
        np.testing.assert_array_equal(result[4, [5, 6, 0, 1, 2]], 0)
        self.assertTrue(np.all(analysis.subsegment_errors(errors, opened)[4] > 0))

    def test_exact_five_angstrom_contact_and_eighty_percent_boundary(self):
        distances = np.array([2.0, 3.0, 4.0, 5.0, 5.001])
        self.assertEqual(np.mean(distances <= 5.0), 0.8)
        self.assertLess(11 / 14, 0.8)

    def test_three_model_hotspots_match_and_rfd_native_contigs(self):
        runner.validate_task_inputs(self.root)
        path = Path(self.settings["rfd"]["root"]) / "rfdiffusion/contigs.py"
        spec = importlib.util.spec_from_file_location("cyclic_test_contigs", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for cid, rows in common.group_hotspots(self.mapping).items():
            row = rows[0]
            task = yaml.safe_load((self.root / "_work/rfd" / cid / f"{row['hotspot_id']}.task.yaml").read_text())
            contigs = json.loads(next(arg.split("=", 1)[1] for arg in task["command"]
                                     if arg.startswith("contigmap.contigs=")))
            mapping = common.read_csv(row["residue_mapping"])
            keys = [(r["input_chain"], int(r["input_residue"])) for r in mapping]
            contig = module.ContigMap({"pdb_idx": keys}, contigs=contigs)
            self.assertEqual(contig.receptor, keys)
            self.assertEqual(len(contig.inpaint), 5)
            self.assertEqual(len(contig.sampled_mask_length_bound), len(json.loads(row["segments_json"])) + 1)

    def test_native_multichain_and_wrapped_fragment_have_zero_rmsd(self):
        for cid, wrapped in (("3wnf", False), ("7k2m", True)):
            task_path = next((self.root / "_work/rfd4" / cid).glob("*.task.yaml"))
            source_task = yaml.safe_load(task_path.read_text())
            row = source_task["row"]
            structure = gemmi.read_structure(row["receptor_pdb"])
            reference = gemmi.read_structure(row["pdb_path"])[0]["Z"]
            indices = ([len(reference) - 2, len(reference) - 1, 0, 1, 2] if wrapped else list(range(5)))
            chain = gemmi.Chain("Z")
            for number, index in enumerate(indices, 1):
                residue = gemmi.Residue()
                residue.name, residue.seqid = "ALA", gemmi.SeqId(number, " ")
                for name in common.BACKBONE:
                    residue.add_atom(common.heavy_atoms(reference[index])[name].clone())
                chain.add_residue(residue)
            structure[0].add_chain(chain)
            for chain in structure[0]:
                for residue in chain:
                    for atom in residue:
                        atom.pos = gemmi.Position(atom.pos.x + 30, atom.pos.y - 15, atom.pos.z + 22)
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                inputs = root / "_work/inputs"
                inputs.mkdir(parents=True)
                common.write_csv(inputs / "native_windows.csv", [w for w in common.read_csv(self.mapping.parent / "native_windows.csv") if w["complex_id"] == cid])
                settings = dict(self.settings)
                settings.update(output_dir=str(root), final_dir=str(root / "final"), inputs_dir=str(inputs))
                common.write_yaml(root / "settings.yaml", settings)
                generated = root / "sample_0.pdb"
                structure.write_pdb(str(generated))
                with np.load(row["reference_npz"]) as data:
                    xyz, rmsd, _ = analysis.sample_backbone(generated, row, data["receptor"], peptide_length=5)
                    self.assertLess(rmsd, 0.002)
                    np.testing.assert_allclose(xyz, data["peptide"][indices], atol=0.002)
                task = dict(source_task, row={**row, "run_root": str(root)},
                            results_dir=str(root / "results/analysis" / cid), summary_path=str(root / "summary.yaml"),
                            generated_glob=str(root / "sample_*.pdb"), sample_regex=r"sample_(\d+)\.pdb")
                Path(task["results_dir"]).mkdir(parents=True)
                common.write_yaml(root / "task.yaml", task)
                counts = analysis.analyze_task(root / "task.yaml", summarize=False)
                self.assertEqual(counts, {"ok": 1, "missing": 99})
                samples = common.read_csv(Path(task["results_dir"]) / "samples.csv")
                self.assertLess(float(samples[0]["best_rmsd_A"]), 0.002)


if __name__ == "__main__":
    unittest.main()
