"""Check shared native topology, multichain alignment and saved-result compatibility."""

import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import gemmi
import numpy as np
import yaml

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import analysis
import benchmark_common as common
import reference


class ReferenceAnalysisTest(unittest.TestCase):
    def fixture(self, root, length, edges):
        inputs = root / "inputs"
        inputs.mkdir(parents=True)
        receptor = np.arange(60, dtype=float).reshape(5, 4, 3)
        receptor[:, :, 1] += np.arange(5)[:, None] ** 2
        peptide = np.arange(144, dtype=float).reshape(12, 4, 3)
        peptide[:, :, 2] += np.arange(12)[:, None] ** 2
        np.savez(inputs / "reference.npz", receptor=receptor, peptide=peptide)
        records = [{"complex_id": "target", "native_index": index + 1, "chain": "Z",
                    "source_residue": index + 1, "source_insertion_code": "", "resname": "UNK",
                    "amino_acid": "X", "distance_A": 5.0 if index < 11 else 5.001,
                    "is_interface": index < 11} for index in range(12)]
        (inputs / "reference.json").write_text(json.dumps({
            "peptide_records": records, "peptide_edges": edges, "backbone_cyclic": edges[-1]}))
        mapping = [{"source_index": source, "output_chain": chain, "output_residue": residue,
                    "output_insertion_code": ""}
                   for source, chain, residue in ((1, "A", 1), (2, "A", 2), (9, "B", 1),
                                                   (10, "B", 2), (12, "B", 3))]
        common.write_csv(inputs / "model_mapping.csv", mapping)
        row = {"run_root": str(root), "complex_id": "target", "hotspot_id": "A1",
               "reference_json": str(inputs / "reference.json"),
               "reference_npz": str(inputs / "reference.npz"),
               "model_residue_mapping": str(inputs / "model_mapping.csv"),
               "receptor_sequence": "AAAAA", "receptor_length": 5,
               "pdb_path": str(inputs / "unused_nonstandard_reference.pdb")}
        common.write_csv(inputs / "hotspots_mapping.csv", [row])
        windows = [{"complex_id": "target", "window_id": f"w{indices[0]}",
                    "indices": ";".join(map(str, indices))}
                   for indices in reference.native_runs(12, edges, 5)]
        common.write_csv(inputs / "native_windows.csv", windows)
        common.write_yaml(root / "settings.yaml", {
            "output_dir": str(root), "inputs_dir": str(inputs), "final_dir": str(root / "final"),
            "peptide_length": length, "samples_per_hotspot": 1, "prefixes": [1],
            "recall_thresholds_A": [1.0, 2.5], "native_interface_cutoff_A": 5.0})
        indices = [(10 + offset) % 12 for offset in range(length)]
        structure, model = gemmi.Structure(), gemmi.Model("1")
        for name, coordinates in (("A", receptor[:2]), ("B", receptor[2:]), ("P", peptide[indices])):
            chain = gemmi.Chain(name)
            for number, atoms in enumerate(coordinates, 1):
                residue = gemmi.Residue()
                residue.name, residue.seqid = "ALA", gemmi.SeqId(number, " ")
                for name_atom, xyz in zip(common.BACKBONE, atoms):
                    atom = gemmi.Atom()
                    atom.name, atom.element = name_atom, gemmi.Element(name_atom[0])
                    atom.pos = gemmi.Position(*(xyz + [30, -15, 22]))
                    residue.add_atom(atom)
                chain.add_residue(residue)
            model.add_chain(chain)
        structure.add_model(model)
        generated = root / "sample_0.cif"
        structure.make_mmcif_document().write_file(str(generated))
        destination = root / "results/analysis/target"
        destination.mkdir(parents=True)
        work = root / "_work/rfd4/target"
        work.mkdir(parents=True)
        task = {"model": "rfd4", "row": row, "results_dir": str(destination),
                "summary_path": str(work / "A1.summary.yaml"),
                "generated_glob": str(generated), "sample_regex": r"sample_(\d+)\.cif"}
        common.write_yaml(work / "A1.task.yaml", task)
        return work / "A1.task.yaml", row, receptor, peptide, indices, destination

    def test_lengths_three_five_nine_preserve_wrapped_open_and_gapped_topology(self):
        for length in (3, 5, 9):
            for topology in ("closed", "open", "gapped"):
                with self.subTest(length=length, topology=topology), tempfile.TemporaryDirectory() as folder:
                    root = Path(folder)
                    edges = [True] * 12
                    if topology == "open":
                        edges[-1] = False
                    elif topology == "gapped":
                        edges[10] = False
                    task, row, receptor, peptide, indices, destination = self.fixture(root, length, edges)
                    with contextlib.redirect_stdout(io.StringIO()):
                        analysis.analyze_tasks([task])
                    samples = common.read_csv(destination / "samples.csv")
                    self.assertEqual(samples[0]["status"], "ok")
                    self.assertLess(float(samples[0]["receptor_rmsd_A"]), 1e-10)
                    with self.assertRaisesRegex(ValueError, "length"):
                        analysis.sample_backbone(root / "sample_0.cif", row, receptor, peptide_length=length + 1)
                    local = np.sqrt(np.mean(np.sum(
                        (peptide[indices, None] - peptide[None]) ** 2, axis=-1), axis=-1))
                    runs = analysis.subsegment_errors(local, edges)
                    if topology == "closed":
                        np.testing.assert_array_equal(runs[length - 1, indices], 0)
                    else:
                        self.assertTrue(np.all(runs[length - 1, indices] > 0))
                    if length < 5:
                        self.assertEqual(samples[0]["best_rmsd_A"], "")
                        self.assertTrue(all(row["rmsd_A"] == "" for row in common.read_csv(
                            destination / "sample_window_rmsd.csv.gz")))
                    elif topology == "closed" or length == 9:
                        self.assertLess(float(samples[0]["best_rmsd_A"]), 1e-10)
                    coverage = common.read_csv(destination / "coverage.csv")
                    self.assertEqual({int(row["interface_residues"]) for row in coverage}, {11})
                    records = common.read_csv(destination / "residue_coverage.csv")
                    self.assertEqual({row["amino_acid"] for row in records}, {"X"})

    def test_analysis_stops_after_summaries_even_with_complete_compact_cache(self):
        import compact_rmsd
        import export_final

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            task, _, _, _, _, destination = self.fixture(root, 5, [True] * 12)
            bundle = compact_rmsd.measure_target([task], common.read_run_settings(root))
            metadata = json.loads(str(bundle["metadata_json"]))
            metadata["complete_budget"] = True
            bundle["metadata_json"] = np.asarray(json.dumps(metadata))
            cache = destination / "complete_rmsd.npz"
            np.savez_compressed(cache, **bundle)
            cached_bytes = cache.read_bytes()
            with (contextlib.redirect_stdout(io.StringIO()),
                  patch.object(export_final, "export_final", side_effect=AssertionError("Manual export only")) as export,
                  patch.object(export_final, "recompute", side_effect=AssertionError("Manual recompute only")) as recompute,
                  patch.object(compact_rmsd, "measure_target", side_effect=AssertionError("No automatic compact analysis")) as measure):
                analysis.analyze_tasks([task])
            export.assert_not_called()
            recompute.assert_not_called()
            measure.assert_not_called()
            self.assertEqual(cache.read_bytes(), cached_bytes)
            self.assertEqual(common.read_csv(destination / "samples.csv")[0]["status"], "ok")
            self.assertEqual(yaml.safe_load(task.with_name("A1.summary.yaml").read_text())["status"],
                             "complete_budget")
            for directory in (destination, destination.parent):
                self.assertTrue(common.read_csv(directory / "coverage.csv"))
                self.assertTrue(common.read_csv(directory / "recall.csv"))
            self.assertFalse((root / "final").exists())
            self.assertFalse((root / "results/review").exists())

    def test_complete_backbone_filter_keeps_nonstandard_native_residues(self):
        chain = gemmi.Chain("Z")
        for number, (name, atoms) in enumerate((("UNK", common.BACKBONE), ("MSE", common.BACKBONE),
                                               ("ALA", ("N", "CA")), ("HOH", ("O",))), 1):
            residue = gemmi.Residue()
            residue.name, residue.seqid = name, gemmi.SeqId(number, " ")
            for atom_name in atoms:
                atom = gemmi.Atom()
                atom.name, atom.element = atom_name, gemmi.Element(atom_name[0])
                residue.add_atom(atom)
            chain.add_residue(residue)
        self.assertEqual([residue.name for residue in reference.residues(chain)], ["UNK", "MSE"])

    def test_real_saved_linear_sample_reproduces_its_table_slice(self):
        run = HERE.parents[2] / "runs/bbscreening_benchmark/rfd4/20261122_linear_5mer_bb_ca_tsr_k16"
        source = run / "_work/rfd4/2vzg/A11.task.yaml"
        if not source.exists():
            self.skipTest("Saved linear 2vzg task is unavailable")
        task = yaml.safe_load(source.read_text())
        original = run / "_work/migration/old_hotspot/results/analysis/2vzg"
        saved = next(row for row in common.read_csv(original / "samples.csv")
                     if row["hotspot_id"] == "A11" and row["sample_index"] == "0")
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            old_br = "/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark"
            new_br = str(HERE.parents[2] / "runs/bbscreening_benchmark")
            settings = common.read_run_settings(run)
            if isinstance(settings.get("inputs_dir"), str):
                settings["inputs_dir"] = settings["inputs_dir"].replace(old_br, new_br)
            settings.update(output_dir=str(root), final_dir=str(root / "final"))
            common.write_yaml(root / "settings.yaml", settings)
            destination = root / "results/analysis/2vzg"
            destination.mkdir(parents=True)
            gen_path = saved["generated_path"].replace(old_br, new_br)
            row = {
                k: (v.replace(old_br, new_br) if isinstance(v, str) else v)
                for k, v in task["row"].items()
            }
            row["run_root"] = str(root)
            task.update(row=row, results_dir=str(destination),
                        summary_path=str(root / "summary.yaml"), generated_glob=gen_path)
            common.write_yaml(root / "task.yaml", task)
            with contextlib.redirect_stdout(io.StringIO()):
                analysis.analyze_task(root / "task.yaml", summarize=False)
            actual = common.read_csv(destination / "samples.csv")[0]
            expected_saved = {**saved, "generated_path": gen_path}
            self.assertEqual(actual, expected_saved)
            for name in ("sample_window_rmsd.csv.gz", "sample_residue_rmsd.csv.gz"):
                expected = [row for row in common.read_csv(original / name)
                            if row["hotspot_id"] == "A11" and row["sample_index"] == "0"]
                self.assertEqual(common.read_csv(destination / name), expected)


if __name__ == "__main__":
    unittest.main()
