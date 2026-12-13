"""Check real-input preparation and receptor-frame recall without model execution.

Run with the existing chembio Python:
python -m unittest discover -s method_development/rfdscreening/bbscreening_benchmark/scripts/tests -p test_benchmark_model_5mer.py
"""

import contextlib
import fcntl
import importlib.util
import io
import json
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import gemmi
import numpy as np
import zstandard
import yaml
from Bio.PDB import MMCIFIO, PDBParser

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "benchmark_model"))
import gen_hot
import receptor_inputs
import benchmark_common as common
import analysis

NATIVE = Path("/home/junjiechen/work/Dpep_benchmark/dataset/00_compressed/PepSet_dimer/1v1t.pdb")


def historical_fixture(root):
    """Keep historical saved-run coverage independent of the fresh preparation layout."""
    inputs, results = root / "_work/inputs", root / "results"
    results.mkdir()
    targets = results / "targets"
    targets.mkdir()
    for path in inputs.iterdir():
        path.rename((targets if path.suffix in (".pdb", ".cif") else results) / path.name)
    inputs.rmdir()
    for name in ("hotspots_mapping.csv", "residue_mapping.csv"):
        rows = common.read_csv(results / name)
        for row in rows:
            row.pop("run_root")
            for field in ("receptor_pdb", "receptor_cif"):
                row[field] = str(targets / Path(row[field]).name)
        common.write_csv(results / name, rows)
    settings = yaml.safe_load((root / "settings.yaml").read_text())
    settings.pop("final_dir")
    common.write_yaml(root / "settings.yaml", settings)


class BackboneBenchmarkTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        listing = self.root / "pdb_paths.txt"
        listing.write_text(str(NATIVE) + "\n")
        full = yaml.safe_load((HERE.parent / "rfd/20261116_linear_5mer/config.yaml").read_text())
        config = full["benchmark"]
        config["gpus"] = list(range(config["gpu_count"]))
        config.update(peptide_length=5, samples_per_hotspot=100)
        config.pop("inputs_dir", None)
        config["final_dir"] = str(self.root / "final")
        config.pop("previous_output_dir", None)
        config["workers"] = 1
        config["hotspot_distance_max_A"] = 8.0
        config["crop"] = {"deletions": {}}
        config.update(output_dir=str(self.root), pdb_list=str(listing))
        common.write_yaml(self.root / "settings.yaml", config)
        self.preparation = gen_hot.prepare_hotspots(listing, self.root, settings=config)
        if not getattr(self, "flat", False):
            historical_fixture(self.root)
        inputs = common.inputs_root(self.root)
        self.sites = common.read_csv(inputs / "hotspots_mapping.csv")[:2]
        self.assertEqual(len(self.sites), 2)
        for row in self.sites:
            row.pop("retained_ranges", None)
        common.write_csv(inputs / "hotspots_mapping.csv", self.sites)
        self.all_windows = common.read_csv(inputs / "native_windows.csv")
        self.window = self.all_windows[0]
        # One actual native window makes the cross-hotspot recall denominator explicit.
        common.write_csv(inputs / "native_windows.csv", [self.window])
        self.tasks = []
        self.raws = []
        for site in self.sites:
            work, results = common.task_root(site, "rfd4")
            raw = (self.root / "results" / site["complex_id"] / "raw" / site["hotspot_id"]
                   if getattr(self, "flat", False) else results)
            raw.mkdir(parents=True, exist_ok=True)
            task = common.write_task(
                site, "rfd4", ["true"], self.root,
                str(raw / "design_*_generated.cif*"),
                r"design_(\d+)_generated\.cif(?:\.zst)?$",
                settings=common.read_run_settings(self.root))
            self.tasks.append((Path(task["task_path"]), results))
            self.raws.append(raw)

    def output(self, task_index, sample, shift=0.0, cys=False, compressed=False, length=5):
        native = common.read_structure(NATIVE)[0]
        site = self.sites[task_index]
        receptor = common.backbone_residues(native[site["receptor_chain"]])
        start = int(self.window["start_index"]) - 1
        peptide = common.backbone_residues(native["L"])[start:start + length]
        # Extend only generated fixtures; the native five-mer reference stays fixed.
        while len(peptide) < length:
            extra = peptide[-1].clone()
            for atom in extra:
                atom.pos.x += 20.0
            peptide.append(extra)
        structure, model = gemmi.Structure(), gemmi.Model("1")
        rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
        translation = np.array([31., -17., 11.])
        for chain_name, residues in (("A", receptor), ("B", peptide)):
            chain = gemmi.Chain(chain_name)
            for index, original in enumerate(residues, 1):
                residue = original.clone()
                residue.seqid = gemmi.SeqId(index, " ")
                residue.subchain = chain_name
                if chain_name == "B" and index == 1 and cys:
                    residue.name = "CYS"
                for atom in residue:
                    xyz = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                    if chain_name == "B":
                        xyz += np.array([shift, 0., 0.])
                    xyz = xyz @ rotation + translation
                    atom.pos = gemmi.Position(*xyz)
                chain.add_residue(residue)
            model.add_chain(chain)
        structure.add_model(model)
        structure.setup_entities()
        content = common.make_mmcif_document(structure).as_string().encode()
        suffix = ".cif.zst" if compressed else ".cif"
        path = self.raws[task_index] / f"design_{sample}_generated{suffix}"
        path.write_bytes(zstandard.ZstdCompressor().compress(content) if compressed else content)
        return path

    def analyze(self, index):
        with contextlib.redirect_stdout(io.StringIO()):
            analysis.analyze_task(self.tasks[index][0])

    def test_configured_budget_controls_slots_completion_and_all_prefix_tables(self):
        settings_path = self.root / "settings.yaml"
        settings = yaml.safe_load(settings_path.read_text())
        task_path, destination = self.tasks[0]
        summary_path = Path(yaml.safe_load(task_path.read_text())["summary_path"])
        for budget in (3, 101):
            with self.subTest(budget=budget):
                settings.update(samples_per_hotspot=budget, prefixes=[1, 2, 100, 100, 200])
                common.write_yaml(settings_path, settings)
                for path in self.raws[0].glob("design_*_generated.cif"):
                    path.unlink()
                last = self.output(0, budget - 1)
                self.analyze(0)
                samples = common.read_csv(destination / "samples.csv")
                self.assertEqual(len(samples), budget)
                self.assertEqual(samples[-1]["status"], "ok")
                self.assertEqual(yaml.safe_load(summary_path.read_text())["status"], "partial_budget")
                expected = {1, 2, budget} | ({100} if budget > 100 else set())
                complex_dir = common.analysis_root(self.root) / self.sites[0]["complex_id"]
                for path in (destination / "window_recall.csv", destination / "residue_coverage.csv",
                             complex_dir / "recall.csv", complex_dir / "coverage.csv",
                             complex_dir.parent / "recall.csv", complex_dir.parent / "coverage.csv"):
                    rows = common.read_csv(path)
                    self.assertEqual({int(row["prefix"]) for row in rows}, expected, path)
                if budget == 3:
                    for index in range(budget - 1):
                        (last.parent / f"design_{index}_generated.cif").hardlink_to(last)
                    self.analyze(0)
                    self.assertEqual(yaml.safe_load(summary_path.read_text())["status"], "complete_budget")
                    with contextlib.redirect_stdout(io.StringIO()):
                        counts = analysis.analyze_task(task_path, coverage_only=True)
                    self.assertEqual(counts, {"ok": budget})
                extra = self.output(0, budget)
                with self.assertRaisesRegex(ValueError, "out-of-budget"):
                    self.analyze(0)
                extra.unlink()

    def test_preparation_and_task_metadata_use_configured_budget(self):
        config = yaml.safe_load((self.root / "settings.yaml").read_text())
        output = self.root / "seven_samples"
        config.update(samples_per_hotspot=7, final_dir=str(output / "final"), output_dir=str(output))
        output.mkdir()
        common.write_yaml(output / "settings.yaml", config)
        summary = gen_hot.prepare_hotspots(self.root / "pdb_paths.txt", output, settings=config)
        self.assertEqual(summary["planned_samples_per_model"], summary["hotspots"] * 7)
        row = common.read_csv(common.inputs_root(output) / "hotspots_mapping.csv")[0]
        task = common.write_task(row, "rfd4", ["true"], output, "unused", "unused",
                                 settings=config, batch_size=3)
        self.assertEqual(yaml.safe_load(Path(task["task_path"]).read_text())["num_of_batch"], 3)
        task = common.write_task(row, "rfd", ["true"], output, "unused", "unused", settings=config)
        self.assertEqual(yaml.safe_load(Path(task["task_path"]).read_text())["num_of_batch"], 7)

    def test_real_preparation_preserves_receptor_coordinates(self):
        self.assertEqual(self.preparation["complexes"], 1)
        self.assertGreater(self.preparation["hotspots"], 1)
        self.assertGreater(len(self.all_windows), 0)
        for row in self.sites:
            self.assertLessEqual(float(row["distance_A"]), 8.0)
            self.assertGreater(float(row["sasa_A2"]), 0.0)
        row = self.sites[0]
        self.assertNotIn("retained_ranges", row)
        np.testing.assert_array_equal(common.retained_indices(row),
                                      np.arange(int(row["receptor_length"])))
        original = common.backbone_residues(common.read_structure(NATIVE)[0][row["receptor_chain"]])
        normalized = common.backbone_residues(common.read_structure(row["receptor_cif"])[0]["A"])
        np.testing.assert_allclose(common.backbone(normalized), common.backbone(original), atol=1e-6)

    def test_grouped_rfd4_keeps_hotspots_independent_in_native_input(self):
        path = HERE / "benchmark_model/1_run_rfd4.py"
        spec = importlib.util.spec_from_file_location("grouped_rfd4", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        settings = common.read_run_settings(self.root)
        settings["rfd4"]["batch_size"] = 100
        manifest = module.prepare_tasks(self.root / "results/hotspots_mapping.csv", settings=settings)
        expected_batch = module.choose_batch_size(self.sites[0]["receptor_length"])
        jobs = common.read_csv(manifest)
        self.assertEqual(len(jobs), 1)
        self.assertEqual(int(jobs[0]["hotspot_count"]), 2)
        work = Path(jobs[0]["work_dir"])
        inputs = yaml.safe_load((work / "input.yaml").read_text())
        self.assertEqual(len(inputs), 2)
        self.assertEqual([list(v["conditions"]["C_HOT"]) for v in inputs.values()], [["true"], ["true"]])
        selections = [v["conditions"]["C_HOT"]["true"][0]["select"] for v in inputs.values()]
        self.assertNotEqual(*selections)
        first = yaml.safe_load((work / f"{self.sites[0]['hotspot_id']}.task.yaml").read_text())
        self.assertEqual(first["command"].count("num_replicates=100"), 1)
        self.assertIn(f"batch_size={expected_batch}", first["command"])
        self.assertFalse(list(work.glob("*.sh")))
        self.assertEqual(int(jobs[0]["batch_size"]), expected_batch)
        self.assertEqual(int(jobs[0]["num_of_batch"]), 100 // expected_batch)
        for row in self.sites:
            task = yaml.safe_load((work / f"{row['hotspot_id']}.task.yaml").read_text())
            self.assertEqual(task["batch_size"], expected_batch)
            self.assertEqual(task["num_of_batch"], 100 // expected_batch)
        self.assertEqual(module.choose_batch_size(55), 100)
        self.assertEqual(module.choose_batch_size(150), 50)
        self.assertEqual(module.choose_batch_size(250), 25)
        self.assertEqual(module.choose_batch_size(303), 20)
        self.assertEqual(module.choose_batch_size(321), 10)
        self.assertEqual(module.choose_batch_size(423), 10)
        self.assertEqual(module.choose_batch_size(500), 5)
        self.assertEqual(module.choose_batch_size(848), 2)
        self.assertEqual(module.choose_batch_size(321, maximum=10), 10)
        self.assertEqual(module.choose_batch_size(2000), 1)

    def test_native_rfd_seed_indices_map_to_logical_sample_slots(self):
        task_path, destination = self.tasks[0]
        task = yaml.safe_load(task_path.read_text())
        task["sample_offset"] = 42
        common.write_yaml(task_path, task)
        self.output(0, 42)
        self.output(0, 141)
        self.analyze(0)
        samples = common.read_csv(destination / "samples.csv")
        self.assertEqual(samples[0]["status"], "ok")
        self.assertEqual(samples[99]["status"], "ok")
        self.assertEqual(sum(r["status"] == "ok" for r in samples), 2)

    def test_model_inputs_use_supplied_settings(self):
        settings = common.read_run_settings(self.root)
        settings["seed"] = 97
        mapping = self.root / "results/hotspots_mapping.csv"
        for filename, model in (("1_run_rfd4.py", "rfd4"),
                                ("2_run_bg.py", "boltzgen"), ("3_run_rfd.py", "rfd")):
            with self.subTest(model=model):
                spec = importlib.util.spec_from_file_location(model, HERE / "benchmark_model" / filename)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                jobs = common.read_csv(module.prepare_tasks(mapping, settings=settings))
                work = Path(jobs[0]["work_dir"])
                task = yaml.safe_load((work / f"{self.sites[0]['hotspot_id']}.task.yaml").read_text())
                if model == "rfd":
                    overrides = dict(arg.split("=", 1) for arg in task["command"] if "=" in arg)
                    self.assertEqual(json.loads(overrides["contigmap.contigs"]),
                                     [f"A1-{self.sites[0]['receptor_length']}/0 5-5"])
                    for key, value in (("inference.design_startnum", "97"), ("+inference.seed", "97"),
                                       ("inference.num_designs", "100"), ("inference.deterministic", "false"),
                                       ("inference.cautious", "false")):
                        self.assertEqual(overrides[key], value)
                else:
                    payload = yaml.safe_load((work / "input.yaml").read_text())
                    if model == "rfd4":
                        self.assertEqual(next(iter(payload.values()))["contig"],
                                         f"PEP:5-5,/0,A1-{self.sites[0]['receptor_length']}")
                        self.assertIn("seed=97", task["command"])
                    else:
                        target = next(iter(payload["designs"].values()))["entities"][0]["file"]
                        self.assertEqual(target["include"], [{"chain": {"id": "A"}}])
                        self.assertEqual(payload["seed"], 97)

    def test_alignment_shift_cys_compression_and_cross_hotspot_deduplication(self):
        self.output(0, 0, cys=True, compressed=True)
        self.output(0, 1)
        self.output(0, 2, shift=10.)
        self.output(1, 0)
        self.analyze(0)
        self.analyze(1)
        samples = common.read_csv(self.tasks[0][1] / "samples.csv")
        self.assertEqual(len(samples), 100)
        self.assertEqual(samples[0]["status"], "ok")
        self.assertTrue(samples[0]["sequence"].startswith("C"))
        self.assertLess(float(samples[0]["best_rmsd_A"]), 1e-5)
        self.assertAlmostEqual(float(samples[2]["best_rmsd_A"]), 10., places=5)
        self.assertLess(float(samples[2]["receptor_rmsd_A"]), 1e-5)
        self.assertEqual(samples[3]["status"], "missing")
        summary = yaml.safe_load((self.tasks[0][1] / "summary.yaml").read_text())
        self.assertEqual(summary["sample_counts"], {"ok": 3, "missing": 97})
        self.assertEqual(summary["status"], "partial_budget")
        complex_dir = self.root / "results/1v1t"
        windows = common.read_csv(complex_dir / "window_recall.csv")
        self.assertEqual(len(windows), 16)
        self.assertTrue(all(r["recalled"] == "True" and int(r["hit_count"]) == 3
                            and int(r["hotspot_count"]) == 2 for r in windows))
        recalls = common.read_csv(complex_dir / "recall.csv")
        self.assertTrue(all(int(r["recovered_windows"]) == 1 and float(r["recall"]) == 1.
                            for r in recalls))
        main = lambda r: (int(r["prefix"]) == 100 and float(r["threshold_A"]) == 1.
                          and int(r["min_run_length"]) == 1)
        residues = [r for r in common.read_csv(complex_dir / "residue_coverage.csv") if main(r)]
        self.assertEqual(len(residues), 5)
        self.assertEqual(len({r["native_index"] for r in residues}), 5)
        self.assertTrue(all(r["covered"] == "True" and int(r["hit_count"]) == 3
                            and int(r["hotspot_count"]) == 2 for r in residues))
        interface_count = sum(r["is_interface"] == "True" for r in residues)
        self.assertGreater(interface_count, 0)
        coverage = next(r for r in common.read_csv(complex_dir / "coverage.csv") if main(r))
        self.assertEqual(int(coverage["interface_residues"]), interface_count)
        self.assertEqual(int(coverage["covered_interface_residues"]), interface_count)
        self.assertEqual(float(coverage["interface_coverage"]), 1.)
        self.assertEqual(int(coverage["covered_native_residues"]), 5)
        self.assertEqual(int(coverage["planned_samples"]), 200)
        self.assertEqual(int(coverage["output_count"]), 4)
        self.assertEqual(int(coverage["valid_count"]), 4)
        self.assertEqual(coverage["complete_budget"], "False")
        for index, expected_hits in ((0, 2), (1, 1)):
            task_rows = [r for r in common.read_csv(self.tasks[index][1] / "residue_coverage.csv")
                         if main(r)]
            self.assertEqual(len(task_rows), 5)
            self.assertTrue(all(int(r["hit_count"]) == expected_hits for r in task_rows))
        evidence = common.read_csv(self.tasks[0][1] / "sample_residue_rmsd.csv.gz")
        self.assertEqual(len(evidence), 3 * 5)
        shifted = [r for r in evidence if int(r["sample_index"]) == 2]
        self.assertEqual(len(shifted), 5)
        self.assertTrue(all(abs(float(r["best_run5_max_rmsd_A"]) - 10.) < 1e-5 for r in shifted))
        model_rows = [r for r in common.read_csv(complex_dir.parent / "coverage.csv") if main(r)]
        partial = next(r for r in model_rows if r["scope"] == "partial_budget")
        completed = next(r for r in model_rows if r["scope"] == "complete_budget")
        self.assertEqual(int(partial["included_complexes"]), 1)
        self.assertEqual(int(partial["interface_residues"]), interface_count)
        self.assertEqual(int(partial["output_count"]), 4)
        self.assertEqual(float(partial["micro_coverage"]), 1.)
        self.assertEqual(float(partial["macro_coverage"]), 1.)
        self.assertEqual(int(completed["included_complexes"]), 0)
        self.assertEqual(int(completed["output_count"]), 0)
        self.assertEqual(completed["micro_coverage"], "")
        before = (complex_dir / "window_recall.csv").read_bytes()
        coverage_before = (complex_dir / "residue_coverage.csv").read_bytes()
        self.analyze(0)
        self.assertEqual((complex_dir / "window_recall.csv").read_bytes(), before)
        self.assertEqual((complex_dir / "residue_coverage.csv").read_bytes(), coverage_before)
        legacy_names = ("samples.csv", "sample_window_rmsd.csv.gz", "window_recall.csv", "summary.yaml")
        legacy = {name: (self.tasks[0][1] / name).read_bytes() for name in legacy_names}
        analysis.analyze_task(self.tasks[0][0], coverage_only=True)
        self.assertEqual({name: (self.tasks[0][1] / name).read_bytes() for name in legacy_names}, legacy)
        self.assertEqual((complex_dir / "residue_coverage.csv").read_bytes(), coverage_before)

    def test_recall_thresholds_are_strict(self):
        matrix = np.asarray([[1.], [1.5], [2.], [2.5]])
        for threshold, expected in ((1., 0), (1.5, 1), (2., 2), (2.5, 3)):
            result = analysis.window_statistics(matrix, [self.window], 100, threshold)
            self.assertEqual(result[0]["hit_count"], expected)

    def test_invalid_outputs_consume_budget_without_quality_replenishment(self):
        first = self.output(0, 0, length=4)
        content = first.read_bytes()
        for index in range(1, 100):
            (first.parent / f"design_{index}_generated.cif").write_bytes(content)
        self.analyze(0)
        summary = yaml.safe_load((self.tasks[0][1] / "summary.yaml").read_text())
        self.assertEqual(summary["sample_counts"], {"invalid": 100})
        self.assertEqual(summary["status"], "complete_budget")
        recall = common.read_csv(self.tasks[0][1] / "window_recall.csv")
        self.assertTrue(all(int(r["hit_count"]) == 0 for r in recall))

    def test_fixed_lengths_two_to_nine_are_valid_and_mismatches_are_rejected(self):
        settings_path = self.root / "settings.yaml"
        settings = yaml.safe_load(settings_path.read_text())
        destination = self.tasks[0][1]
        complex_dir = destination if self.sites[0].get("run_root") else destination.parent
        for length in range(2, 10):
            with self.subTest(length=length):
                settings["peptide_length"] = length
                common.write_yaml(settings_path, settings)
                self.output(0, 0, length=length)
                self.output(0, 1, length=length + 1)
                self.analyze(0)
                samples = common.read_csv(destination / "samples.csv")
                self.assertEqual(samples[0]["status"], "ok")
                self.assertEqual(len(samples[0]["sequence"]), length)
                self.assertEqual(samples[1]["status"], "invalid")
                self.assertIn(f"length is not {length}", samples[1]["error"])
                evidence = common.read_csv(destination / "sample_residue_rmsd.csv.gz")
                self.assertTrue(any(float(row["best_run1_max_rmsd_A"]) < 1e-4 for row in evidence))
                recall = common.read_csv(complex_dir / "recall.csv")
                if length < 5:
                    self.assertEqual(samples[0]["best_rmsd_A"], "")
                    self.assertTrue(all(row["recall"] == "" for row in recall))
                    pairs = common.read_csv(destination / "sample_window_rmsd.csv.gz")
                    self.assertTrue(all(row["rmsd_A"] == "" for row in pairs))
                else:
                    self.assertLess(float(samples[0]["best_rmsd_A"]), 1e-4)
                    self.assertTrue(all(float(row["recall"]) == 1 for row in recall))

    def test_all_invalid_complete_budget_remains_in_coverage_denominator(self):
        for task_index in range(2):
            first = self.output(task_index, 0, length=4)
            content = first.read_bytes()
            for index in range(1, 100):
                (first.parent / f"design_{index}_generated.cif").write_bytes(content)
            self.analyze(task_index)
        model_dir = self.root / "results"
        rows = [r for r in common.read_csv(model_dir / "coverage.csv")
                if int(r["prefix"]) == 100 and float(r["threshold_A"]) == 2.5
                and int(r["min_run_length"]) == 1]
        completed = next(r for r in rows if r["scope"] == "complete_budget")
        partial = next(r for r in rows if r["scope"] == "partial_budget")
        self.assertEqual(int(completed["included_complexes"]), 1)
        self.assertEqual(int(completed["planned_samples"]), 200)
        self.assertEqual(int(completed["output_count"]), 200)
        self.assertEqual(int(completed["valid_count"]), 0)
        self.assertGreater(int(completed["interface_residues"]), 0)
        self.assertEqual(int(completed["covered_interface_residues"]), 0)
        self.assertEqual(int(completed["fully_covered_complexes"]), 0)
        self.assertEqual(float(completed["macro_coverage"]), 0.)
        self.assertEqual(float(completed["micro_coverage"]), 0.)
        self.assertEqual(int(partial["included_complexes"]), 0)
        self.assertEqual(int(partial["output_count"]), 0)


class CroppedBackboneBenchmarkTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.native_path = NATIVE.with_name("2vzg.pdb")
        listing = self.root / "pdb_paths.txt"
        listing.write_text(str(self.native_path) + "\n")
        full = yaml.safe_load((HERE.parent / "rfd/20261116_linear_5mer/config.yaml").read_text())
        config = full["benchmark"]
        config["gpus"] = list(range(config["gpu_count"]))
        config.update(peptide_length=5, samples_per_hotspot=100)
        config.pop("inputs_dir", None)
        config["final_dir"] = str(self.root / "final")
        config.pop("previous_output_dir", None)
        config["workers"] = 1
        config["hotspot_distance_max_A"] = 5.0
        config["crop"] = {"spatial_buffer_A": 8.0, "min_sequence_buffer": 5,
                          "exceptions": [], "deletions": {"2vzg": ["N280-C352"]}}
        config.update(output_dir=str(self.root), pdb_list=str(listing))
        common.write_yaml(self.root / "settings.yaml", config)
        gen_hot.prepare_hotspots(listing, self.root, settings=config)
        historical_fixture(self.root)
        self.sites = common.read_csv(self.root / "results/hotspots_mapping.csv")
        self.row = self.sites[0]
        native = common.read_structure(self.native_path)[0]
        self.receptor = common.backbone_residues(native[self.row["receptor_chain"]])
        self.peptide = common.backbone_residues(native["L"])
        self.kept = list(range(33)) + list(range(106, 126))

    def test_mmcif_preparation_matches_pdb_hotspots_sasa_and_crop_mapping(self):
        structure = PDBParser(QUIET=True).get_structure("native", str(self.native_path))
        writer = MMCIFIO()
        writer.set_structure(structure)
        excluded = {"run_root", "pdb_path", "receptor_pdb", "receptor_cif"}
        settings = common.read_run_settings(self.root)
        for extension in ("cif", "mmcif"):
            with self.subTest(extension=extension):
                source = self.root / f"2vzg.{extension}"
                writer.save(str(source))
                listing = self.root / f"{extension}_paths.txt"
                listing.write_text(str(source) + "\n")
                output = self.root / extension
                config = {**settings, "final_dir": str(output / "final")}
                gen_hot.prepare_hotspots(listing, output, settings=config)
                for filename in ("hotspots_mapping.csv", "residue_mapping.csv", "native_windows.csv"):
                    pdb_rows = common.read_csv(self.root / "results" / filename)
                    cif_rows = common.read_csv(output / "_work/inputs" / filename)
                    self.assertEqual([{k: v for k, v in row.items() if k not in excluded} for row in pdb_rows],
                                     [{k: v for k, v in row.items() if k not in excluded} for row in cif_rows])
                self.assertEqual(common.read_csv(self.root / "results/crop_summary.csv"),
                                 common.read_csv(output / "_work/inputs/crop_summary.csv"))

    def test_internal_crop_preserves_source_coordinates_and_hotspot_identity(self):
        self.assertEqual(self.row["retained_ranges"], "1-33,107-126")
        self.assertEqual(int(self.row["receptor_length"]), 53)
        np.testing.assert_array_equal(common.retained_indices(self.row), self.kept)
        self.assertEqual(self.row["receptor_sequence"], "".join(
            common.STANDARD_AA3_TO_AA1[self.receptor[i].name] for i in self.kept))
        normalized = common.backbone_residues(common.read_structure(self.row["receptor_cif"])[0]["A"])
        self.assertEqual(len(normalized), 126)
        np.testing.assert_allclose(common.backbone(normalized),
                                   common.backbone(self.receptor), atol=1e-6)
        for row in self.sites:
            index = int(row["internal_residue"]) - 1
            self.assertIn(index, self.kept)
            self.assertEqual(row["hotspot_id"], f"A{index + 1}")
            self.assertEqual(int(row["source_residue"]), self.receptor[index].seqid.num)
            self.assertLessEqual(float(row["distance_A"]), 5.0)
            self.assertGreater(float(row["sasa_A2"]), 0.0)

    def test_multiple_segments_allow_context_and_require_five_interface_flanks(self):
        native = common.read_structure(NATIVE.with_name("5e33.pdb"))[0]
        receptor = common.backbone_residues(native["A"])
        peptide = common.heavy_xyz(common.backbone_residues(native["L"]))
        distances = np.array([np.sqrt(np.sum(
            (common.heavy_xyz([residue])[:, None] - peptide[None]) ** 2,
            axis=-1).min()) for residue in receptor])
        cuts = ["-S101", "N117-S190", "K202-G305", "N336-P371", "D464-W488",
                "A582-R623", "V634-T661", "P675-"]
        config = {"hotspot_distance_max_A": 5.0, "crop": {
            "spatial_buffer_A": 8.0, "min_sequence_buffer": 5,
            "deletions": {"5e33": cuts}}}
        keep, crop = receptor_inputs.crop_receptor("5e33", [("A", residue) for residue in receptor], distances, config)
        self.assertEqual(crop["receptor_length"], 264)
        self.assertEqual(crop["retained_segments"], 7)
        self.assertEqual(crop["minimum_sequence_buffer"], 5)
        self.assertTrue(keep[distances <= 5].all())
        cuts[-1] = "Q674-"
        with self.assertRaisesRegex(ValueError, "sequence buffer is only 4"):
            receptor_inputs.crop_receptor("5e33", [("A", residue) for residue in receptor], distances, config)
        cuts[-1], cuts[5] = "P675-", "G582-R623"
        with self.assertRaisesRegex(ValueError, "does not match the native residue"):
            receptor_inputs.crop_receptor("5e33", [("A", residue) for residue in receptor], distances, config)

    def write_cropped_outputs(self):
        row = self.row
        common.write_csv(self.root / "results/hotspots_mapping.csv", [row])
        window = common.read_csv(self.root / "results/native_windows.csv")[0]
        common.write_csv(self.root / "results/native_windows.csv", [window])
        start = int(window["start_index"]) - 1
        peptide = self.peptide[start:start + 5]
        _, results = common.task_root(row, "rfd4")
        task = common.write_task(row, "rfd4", ["true"], self.root,
                                  str(results / "design_*_generated.cif"),
                                  r"design_(\d+)_generated\.cif$", settings=common.read_run_settings(self.root))
        rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
        translation = np.array([31., -17., 11.])
        for sample, preserve_gaps in enumerate((False, True)):
            structure, model = gemmi.Structure(), gemmi.Model("1")
            for name, indices, residues in (
                ("Z", list(range(5)), peptide),
                ("Y", self.kept, [self.receptor[i] for i in self.kept]),
            ):
                chain = gemmi.Chain(name)
                for ordinal, (index, original) in enumerate(zip(indices, residues), 1):
                    residue = original.clone()
                    residue.seqid = gemmi.SeqId(index + 1 if preserve_gaps else ordinal, " ")
                    residue.subchain = name
                    for atom in residue:
                        xyz = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                        atom.pos = gemmi.Position(*(xyz @ rotation + translation))
                    chain.add_residue(residue)
                model.add_chain(chain)
            structure.add_model(model)
            structure.setup_entities()
            common.make_mmcif_document(structure).write_file(
                str(results / f"design_{sample}_generated.cif"))
        return task, results, window

    def test_cropped_output_numbering_and_rigid_transform_preserve_recall(self):
        task, results, window = self.write_cropped_outputs()
        row = self.row
        start = int(window["start_index"]) - 1
        with contextlib.redirect_stdout(io.StringIO()):
            analysis.analyze_task(task["task_path"])
        samples = common.read_csv(results / "samples.csv")
        self.assertEqual(len(samples), 100)
        for sample in samples[:2]:
            self.assertEqual(sample["status"], "ok", sample["error"])
            self.assertLess(float(sample["best_rmsd_A"]), 1e-5)
            self.assertLess(float(sample["receptor_rmsd_A"]), 1e-5)
        self.assertTrue(all(sample["status"] == "missing" for sample in samples[2:]))
        native = analysis.native_residue_records(row, self.receptor, self.peptide)
        measured = [record for record in common.read_csv(results / "residue_coverage.csv")
                    if int(record["prefix"]) == 100 and float(record["threshold_A"]) == 2.5
                    and int(record["min_run_length"]) == 1]
        self.assertEqual(len(measured), len(self.peptide))
        self.assertEqual([r["is_interface"] for r in measured],
                         [str(r["is_interface"]) for r in native])
        np.testing.assert_allclose([float(r["distance_A"]) for r in measured],
                                   [r["distance_A"] for r in native], atol=1e-6)
        self.assertTrue(all(int(measured[i]["hit_count"]) == 2
                            for i in range(start, start + 5)))

    def test_explicit_output_mapping_aligns_both_numberings_and_rejects_wrong_source(self):
        _, results, window = self.write_cropped_outputs()
        start = int(window["start_index"]) - 1
        reference = common.backbone([self.receptor[i] for i in self.kept])
        expected = common.backbone(self.peptide[start:start + 5])
        mapping_path = self.root / "output_mapping.csv"
        row = {**self.row, "model_residue_mapping": str(mapping_path)}
        for sample, preserve_gaps in enumerate((False, True)):
            with self.subTest(preserve_gaps=preserve_gaps):
                mapping = [{"source_index": index + 1, "output_chain": "Y",
                            "output_residue": index + 1 if preserve_gaps else ordinal,
                            "output_insertion_code": ""}
                           for ordinal, index in enumerate(self.kept, 1)]
                common.write_csv(mapping_path, mapping)
                path = results / f"design_{sample}_generated.cif"
                peptide, error, _ = analysis.sample_backbone(path, row, reference, peptide_length=5)
                self.assertLess(error, 1e-5)
                np.testing.assert_allclose(peptide, expected, atol=1e-5)
                mapping[33]["source_index"] = 34
                common.write_csv(mapping_path, mapping)
                with self.assertRaisesRegex(ValueError, "native retained positions"):
                    analysis.sample_backbone(path, row, reference, peptide_length=5)

    def test_wrappers_preserve_disjoint_selection_and_original_hotspot(self):
        row = next(site for site in self.sites if int(site["internal_residue"]) >= 107)
        mapping = self.root / "results/hotspots_mapping.csv"
        common.write_csv(mapping, [row])
        for filename, model in (("1_run_rfd4.py", "rfd4"),
                                ("2_run_bg.py", "boltzgen"), ("3_run_rfd.py", "rfd")):
            with self.subTest(model=model):
                spec = importlib.util.spec_from_file_location(model, HERE / "benchmark_model" / filename)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                if model == "rfd4":
                    # The native annotated-CIF parser is checked separately in its own environment.
                    with patch.object(module.subprocess, "run") as prepare:
                        manifest = module.prepare_tasks(mapping, settings=common.read_run_settings(self.root))
                    prepare.assert_called_once()
                    self.assertIn("--prepare-disjoint", prepare.call_args.args[0])
                    for ranges in ("33-1", "1-33,33-126"):
                        with self.assertRaises(ValueError):
                            module.parse_ranges(ranges)
                else:
                    manifest = module.prepare_tasks(mapping, settings=common.read_run_settings(self.root))
                job = common.read_csv(manifest)[0]
                work = Path(job["work_dir"])
                if model == "rfd":
                    task = yaml.safe_load(Path(job["task_path"]).read_text())
                    overrides = dict(arg.split("=", 1) for arg in task["command"] if "=" in arg)
                    payload = {"contigmap": {"contigs": json.loads(overrides["contigmap.contigs"])},
                               "ppi": {"hotspot_res": json.loads(overrides["ppi.hotspot_res"])}}
                else:
                    payload = yaml.safe_load((work / "input.yaml").read_text())
                if model == "rfd4":
                    design = next(iter(payload.values()))
                    self.assertTrue(design["input_as_annotated_cif"])
                    self.assertNotIn("contig", design)
                    self.assertIn(f"A/*/{row['internal_residue']}",
                                  design["conditions"]["C_HOT"]["true"][0]["select"])
                    output_map = common.read_csv(work / "receptor_output_mapping.csv")
                    self.assertEqual([int(r["source_index"]) for r in output_map],
                                     [i + 1 for i in self.kept])
                    self.assertEqual([r["source_index"] for r in output_map],
                                     [r["output_residue"] for r in output_map])
                elif model == "boltzgen":
                    target = next(iter(payload["designs"].values()))["entities"][0]["file"]
                    self.assertEqual(target["include"],
                                     [{"chain": {"id": "A", "res_index": "1..33,107..126"}}])
                    self.assertEqual(target["binding_types"][0]["chain"]["binding"], row["internal_residue"])
                else:
                    self.assertEqual(payload["contigmap"]["contigs"], ["A1-33/A107-126/0 5-5"])
                    self.assertEqual(payload["ppi"]["hotspot_res"], [row["hotspot_id"]])


class FlatLayoutBenchmarkTest(unittest.TestCase):
    flat = True
    setUp = BackboneBenchmarkTest.setUp
    output = BackboneBenchmarkTest.output
    analyze = BackboneBenchmarkTest.analyze
    test_fixed_lengths_two_to_nine_are_valid_and_mismatches_are_rejected = (
        BackboneBenchmarkTest.test_fixed_lengths_two_to_nine_are_valid_and_mismatches_are_rejected)

    def test_compact_archive_reads_root_mappings_with_nested_target_inputs(self):
        inputs = self.root / "_work/inputs"
        targets = inputs / "targets"
        targets.mkdir()
        for path in list(inputs.iterdir()):
            if path.suffix in (".pdb", ".cif"):
                path.rename(targets / path.name)
        for name in ("hotspots_mapping.csv", "residue_mapping.csv", "native_windows.csv"):
            (inputs / name).rename(self.root / name)
        for name in ("hotspots_mapping.csv", "residue_mapping.csv"):
            rows = common.read_csv(self.root / name)
            for row in rows:
                for field in ("receptor_pdb", "receptor_cif"):
                    row[field] = str(targets / Path(row[field]).name)
            common.write_csv(self.root / name, rows)
        self.sites = common.read_csv(self.root / "hotspots_mapping.csv")
        for site, (task_path, _) in zip(self.sites, self.tasks):
            task = yaml.safe_load(task_path.read_text())
            task["row"] = site
            common.write_yaml(task_path, task)
        mapping = self.root / "hotspots_mapping.csv"
        self.assertEqual(common.inputs_root(self.root), self.root)
        self.assertEqual(common.model_mapping(self.root, "rfd4"), mapping)
        self.assertEqual(common.read_run_settings(self.root)["output_dir"], str(self.root))
        self.output(0, 0)
        with contextlib.redirect_stdout(io.StringIO()):
            analysis.analyze_tasks([self.tasks[0][0]])
        samples = common.read_csv(self.tasks[0][1] / "samples.csv")
        self.assertEqual(len(samples), 100)
        self.assertEqual(sum(row["status"] == "ok" for row in samples), 1)
        self.assertTrue(all(int(row["hit_count"]) == 1
                            for row in common.read_csv(self.tasks[0][1] / "window_recall.csv")))

    def test_parallel_analysis_waits_for_shared_lock_and_preserves_both_hotspots(self):
        self.output(0, 0)
        self.output(1, 0)
        work = self.root / "_work/rfd4"
        processes = []
        command = [sys.executable, "-B", "-c",
                   "import sys, analysis; print('ready', flush=True); analysis.analyze_tasks([sys.argv[1]])"]
        with (work / "analysis_tables.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                for index, (task_path, _) in enumerate(self.tasks):
                    # An already-written RFD-style outer lock must not deadlock the CLI.
                    prefix = ["flock", "-x", str(work / "analysis.lock")] if index == 0 else []
                    process = subprocess.Popen(prefix + command + [str(task_path)], cwd=HERE / "benchmark_model",
                                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                    processes.append(process)
                    self.assertEqual(process.stdout.readline().strip(), "ready")
                for process in processes:
                    with self.assertRaises(subprocess.TimeoutExpired):
                        process.communicate(timeout=.15)
                self.assertFalse((self.tasks[0][1] / "samples.csv").exists())
                fcntl.flock(lock, fcntl.LOCK_UN)
                for process in processes:
                    stdout, stderr = process.communicate(timeout=20)
                    self.assertEqual(process.returncode, 0, stdout + stderr)
            finally:
                fcntl.flock(lock, fcntl.LOCK_UN)
                for process in processes:
                    if process.poll() is None:
                        process.kill()
                    process.communicate()
        destination = self.tasks[0][1]
        samples = common.read_csv(destination / "samples.csv")
        self.assertEqual(len(samples), 200)
        self.assertEqual(sum(row["status"] == "ok" for row in samples), 2)
        self.assertEqual(len(common.read_csv(destination / "sample_window_rmsd.csv.gz")), 2)
        self.assertTrue(all(int(row["hit_count"]) == 2
                            for row in common.read_csv(destination / "window_recall.csv")))
        self.assertTrue(all(int(row["output_count"]) == 2
                            for row in common.read_csv(destination.parent / "recall.csv")))

    def test_fresh_preparation_and_all_model_writers(self):
        inputs = self.root / "_work/inputs"
        self.assertEqual(common.inputs_root(self.root), inputs)
        self.assertEqual(common.analysis_root(self.root), self.root / "results/analysis")
        settings = common.read_run_settings(self.root)
        self.assertEqual(settings["output_dir"], str(self.root))
        self.assertEqual(Path(settings["pdb_list"]), self.root / "pdb_paths.txt")
        self.assertTrue((self.root / "_work/inputs/crop_summary.csv").is_file())
        self.assertTrue((self.root / "_work/inputs/preparation_summary.yaml").is_file())
        self.assertFalse((self.root / "results/targets").exists())
        self.assertTrue(all(Path(row["receptor_pdb"]).parent == inputs for row in self.sites))
        for filename, model in (("1_run_rfd4.py", "rfd4"),
                                ("2_run_bg.py", "boltzgen"), ("3_run_rfd.py", "rfd")):
            with self.subTest(model=model):
                spec = importlib.util.spec_from_file_location(model, HERE / "benchmark_model" / filename)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                jobs = common.read_csv(module.prepare_tasks(inputs / "hotspots_mapping.csv", settings=settings))
                case = self.root / "_work" / model / "1v1t"
                for site in self.sites:
                    task_path = case / f"{site['hotspot_id']}.task.yaml"
                    task = yaml.safe_load(task_path.read_text())
                    if model == "rfd4":
                        self.assertIn("run_name_=1v1t", task["command"])
                    self.assertEqual(Path(task["summary_path"]), case / f"{site['hotspot_id']}.summary.yaml")
                    self.assertEqual(Path(task["results_dir"]), self.root / "results/analysis" / "1v1t")
                    self.assertIn(str(self.root / "results/1v1t"), task["generated_glob"])
                    self.assertFalse((case / site["hotspot_id"]).exists())
                self.assertTrue(all(Path(job["work_dir"]).is_dir() for job in jobs))
                self.assertFalse(list(case.glob("*.sh")))

    def test_all_model_writers_use_one_fixed_length_setting(self):
        mapping = self.root / "_work/inputs/hotspots_mapping.csv"
        settings_path = self.root / "settings.yaml"
        settings = yaml.safe_load(settings_path.read_text())
        for filename, model in (("1_run_rfd4.py", "rfd4"),
                                ("2_run_bg.py", "boltzgen"), ("3_run_rfd.py", "rfd")):
            spec = importlib.util.spec_from_file_location(model, HERE / "benchmark_model" / filename)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            for length in range(2, 10):
                with self.subTest(model=model, length=length):
                    settings["peptide_length"] = length
                    common.write_yaml(settings_path, settings)
                    module.prepare_tasks(mapping, settings=common.read_run_settings(self.root))
                    work = self.root / "_work" / model / self.sites[0]["complex_id"]
                    if model == "rfd":
                        for site in self.sites:
                            task = yaml.safe_load((work / f"{site['hotspot_id']}.task.yaml").read_text())
                            value = next(arg.split("=", 1)[1] for arg in task["command"]
                                         if arg.startswith("contigmap.contigs="))
                            self.assertTrue(json.loads(value)[0].endswith(f"/0 {length}-{length}"))
                    else:
                        payload = yaml.safe_load((work / "input.yaml").read_text())
                        if model == "rfd4":
                            self.assertTrue(all(value["contig"].startswith(f"PEP:{length}-{length},/0,")
                                                for value in payload.values()))
                        else:
                            self.assertTrue(all(value["entities"][1]["protein"]["sequence"] == length
                                                for value in payload["designs"].values()))

    def test_consolidated_tables_preserve_hotspots_and_replace_only_reanalyzed_rows(self):
        self.output(0, 0, compressed=True)
        self.output(0, 1, shift=10.)
        self.output(1, 0)
        self.analyze(0)
        self.analyze(1)
        destination = self.tasks[0][1]
        self.assertEqual(destination, self.tasks[1][1])
        self.assertEqual(destination, self.root / "results/analysis/1v1t")
        self.assertFalse(any(path.is_dir() for path in destination.iterdir()))
        samples = common.read_csv(destination / "samples.csv")
        self.assertEqual(len(samples), 200)
        self.assertEqual(len({(r["hotspot_id"], r["sample_index"]) for r in samples}), 200)
        self.assertEqual(sum(r["status"] == "ok" for r in samples), 3)
        expected = {"samples.csv": 200, "sample_window_rmsd.csv.gz": 3,
                    "sample_residue_rmsd.csv.gz": 15, "hotspot_window_recall.csv": 32,
                    "hotspot_residue_coverage.csv": 800}
        before = {name: common.read_csv(destination / name) for name in expected}
        for name, count in expected.items():
            self.assertEqual(len(before[name]), count, name)
            self.assertEqual({r["hotspot_id"] for r in before[name]},
                             {row["hotspot_id"] for row in self.sites})
        self.analyze(0)
        for name in expected:
            self.assertEqual(common.read_csv(destination / name), before[name], name)
        self.raws[0].joinpath("design_1_generated.cif").unlink()
        self.analyze(0)
        for name in expected:
            after = common.read_csv(destination / name)
            self.assertEqual([r for r in after if r["hotspot_id"] == self.sites[1]["hotspot_id"]],
                             [r for r in before[name] if r["hotspot_id"] == self.sites[1]["hotspot_id"]], name)
        self.assertEqual(len(common.read_csv(destination / "sample_window_rmsd.csv.gz")), 2)
        self.assertTrue(all(int(r["hit_count"]) == 2 for r in common.read_csv(destination / "window_recall.csv")))
        legacy_names = ("samples.csv", "sample_window_rmsd.csv.gz", "hotspot_window_recall.csv")
        saved = {name: (destination / name).read_bytes() for name in legacy_names}
        analysis.analyze_task(self.tasks[0][0], coverage_only=True)
        self.assertEqual({name: (destination / name).read_bytes() for name in legacy_names}, saved)
        for task_path, _ in self.tasks:
            task = yaml.safe_load(task_path.read_text())
            summary = yaml.safe_load(Path(task["summary_path"]).read_text())
            self.assertEqual(summary["sample_counts"], {"ok": 1, "missing": 99})
            self.assertEqual(summary["status"], "partial_budget")


class SubsegmentErrorsTest(unittest.TestCase):
    def test_budget_prefixes_are_bounded_unique_and_include_the_final_budget(self):
        self.assertEqual(analysis.analysis_prefixes({"samples_per_hotspot": 7,
                                                   "prefixes": [0, 1, 5, 5, 10, 100]}), [1, 5, 7])
        self.assertEqual(analysis.analysis_prefixes({"samples_per_hotspot": 1}), [1])

    def test_fixed_length_validation(self):
        for length in range(2, 10):
            self.assertEqual(common.get_peptide_length({"peptide_length": length}), length)
        for value in (0, -1, True, 2.5, "5", None):
            with self.assertRaises(ValueError):
                common.get_peptide_length({"peptide_length": value})

    def test_five_mer_scan_finds_internal_windows_and_short_inputs_are_inapplicable(self):
        native = np.arange(60, dtype=float).reshape(1, 5, 4, 3)
        generated = np.concatenate([native[0, :2] + 100, native[0], native[0, :2] + 200])
        np.testing.assert_array_equal(analysis.five_mer_rmsds(native, generated), [0.0])
        self.assertGreater(analysis.five_mer_rmsds(native, generated[::-1])[0], 1.0)
        for length in range(2, 5):
            self.assertTrue(np.isinf(analysis.five_mer_rmsds(native, generated[:length])).all())

    def test_accurate_internal_three_residues_with_wrong_ends(self):
        errors = np.full((5, 7), 10.)
        errors[1, 2], errors[2, 3], errors[3, 4] = .2, .3, .4
        result = analysis.subsegment_errors(errors)
        self.assertEqual(result.shape, (5, 7))
        np.testing.assert_allclose(result[0, 2:5], [.2, .3, .4])
        np.testing.assert_allclose(result[1, 2:5], [.3, .3, .4])
        np.testing.assert_allclose(result[2, 2:5], [.4, .4, .4])
        expected = np.zeros((5, 7), dtype=bool)
        expected[:3, 2:5] = True
        np.testing.assert_array_equal(result < 1., expected)
        self.assertTrue(np.all(result[1:] >= result[:-1]))

    def test_threshold_equality_is_excluded(self):
        errors = np.full((5, 3), 9.)
        errors[0, 0], errors[1, 1], errors[2, 2] = 2.5, 2.4999, 3.
        result = analysis.subsegment_errors(errors)
        self.assertEqual(result[0, 0], 2.5)
        self.assertEqual(result[1, 0], 2.5)
        np.testing.assert_array_equal(result[0] < 2.5, [False, True, False])
        self.assertFalse(np.any(result[1:] < 2.5))

    def test_disconnected_hits_cannot_form_a_long_segment(self):
        errors = np.full((5, 5), 10.)
        errors[np.arange(5), np.arange(5)] = [0., 0., 10., 0., 0.]
        result = analysis.subsegment_errors(errors)
        np.testing.assert_array_equal(result[0] < 1., [True, True, False, True, True])
        np.testing.assert_array_equal(result[1] < 1., [True, True, False, True, True])
        self.assertFalse(np.any(result[2:] < 1.))

    def test_union_across_samples_does_not_join_their_segments(self):
        first, second = np.full((5, 5), 10.), np.full((5, 5), 10.)
        first[0, 0] = first[1, 1] = 0.
        second[2, 2] = second[3, 3] = 0.
        # Pool segment evidence only after finding runs within each structure.
        pooled = np.minimum(analysis.subsegment_errors(first),
                            analysis.subsegment_errors(second))
        np.testing.assert_array_equal(pooled[0] < 1., [True, True, True, True, False])
        np.testing.assert_array_equal(pooled[1] < 1., [True, True, True, True, False])
        self.assertFalse(np.any(pooled[2:] < 1.))
        # This fixture would falsely create a four-residue run if inputs were pooled.
        incorrectly_pooled = analysis.subsegment_errors(np.minimum(first, second))
        self.assertTrue(np.all(incorrectly_pooled[3, :4] < 1.))

    def test_offset_segment_covers_native_ends_and_short_chain_limits(self):
        errors = np.full((5, 3), 10.)
        errors[2, 0], errors[3, 1], errors[4, 2] = .1, .2, .3
        result = analysis.subsegment_errors(errors)
        np.testing.assert_allclose(result[1], [.2, .2, .3])
        np.testing.assert_allclose(result[2], [.3, .3, .3])
        self.assertTrue(np.all(np.isinf(result[3:])))

    def test_generated_end_cannot_wrap_to_start(self):
        errors = np.full((5, 5), 10.)
        errors[4, 0] = errors[0, 1] = 0.
        result = analysis.subsegment_errors(errors)
        np.testing.assert_array_equal(result[0] < 1., [True, True, False, False, False])
        self.assertFalse(np.any(result[1:] < 1.))

    def test_reverse_native_order_cannot_form_forward_segments(self):
        errors = np.full((5, 5), 10.)
        errors[0, 4] = errors[1, 3] = errors[2, 2] = 0.
        result = analysis.subsegment_errors(errors)
        np.testing.assert_array_equal(result[0] < 1., [False, False, True, True, True])
        self.assertFalse(np.any(result[1:] < 1.))

    def test_mean_five_residue_rmsd_can_pass_while_contiguous_five_fails(self):
        per_residue = np.array([0., 0., 5., 0., 0.])
        errors = np.full((5, 5), 10.)
        errors[np.arange(5), np.arange(5)] = per_residue
        self.assertLess(np.sqrt(np.mean(per_residue ** 2)), 2.5)
        result = analysis.subsegment_errors(errors)
        np.testing.assert_allclose(result[4], [5., 5., 5., 5., 5.])
        self.assertFalse(np.any(result[4] < 2.5))


if __name__ == "__main__":
    unittest.main()
