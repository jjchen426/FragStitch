"""Check cropped RFD4 inputs without loading model checkpoints."""

import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml


def check_native_gap(source, prepared, peptide_length=5):
    import numpy as np
    from biotite.structure import get_residue_starts
    from atomworks.ml.utils.expandable_segment import realize_expandable_segments
    from rfproteina.conditions import C_CRDGRP, C_HOT, C_IDXGRP
    from rfproteina.conditions_reporting import run_pipeline_validation
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec

    conditions = {
        "C_SEQ": {"true": [{"select": "sel('A')"}]},
        "C_CRDGRP": {"1": [{"select": "sel('A/*/*/[N,CA,C,O]')"}]},
        "C_HOT": {"true": [{"select": "sel('A/*/107/[CG,OD1,OD2]')"}]},
    }
    unsafe = build_annotated_atom_array_from_condition_spec({
        "input": str(source), "contig": f"PEP:{peptide_length}-{peptide_length},/0,A1-33,A107-126",
        "conditions": conditions,
    }, spec_dir=source.parent)["atom_array"]

    def junction(atoms, left, right):
        first = np.flatnonzero((atoms.chain_id == "A") & (atoms.res_id == left) & (atoms.atom_name == "C"))[0]
        second = np.flatnonzero((atoms.chain_id == "A") & (atoms.res_id == right) & (atoms.atom_name == "N"))[0]
        return bool(second in atoms.bonds.get_bonds(first)[0]), float(np.linalg.norm(atoms.coord[first] - atoms.coord[second]))

    false_bond, distance = junction(unsafe, 33, 34)
    assert false_bond and distance > 20.0, (false_bond, distance)
    safe = build_annotated_atom_array_from_condition_spec({
        "input": str(prepared), "input_as_annotated_cif": True, "conditions": conditions,
    }, spec_dir=prepared.parent)["atom_array"]
    assert not junction(safe, 33, 107)[0]
    receptor = safe.chain_id == "A"
    expected = list(range(1, 34)) + list(range(107, 127))
    assert np.unique(safe.res_id[receptor]).tolist() == expected
    assert len(np.unique(C_IDXGRP.annotation(safe)[receptor])) == 1
    backbone = receptor & np.isin(safe.atom_name, ["N", "CA", "C", "O"])
    assert np.unique(C_CRDGRP.annotation(safe)[backbone]).tolist() == [1]
    assert np.unique(safe.res_id[C_HOT.mask(safe)]).tolist() == [107]
    expanded = realize_expandable_segments(safe.copy())
    starts = get_residue_starts(expanded)
    assert len(starts) == 53 + peptide_length, len(starts)
    assert sum(expanded.chain_id[starts] != "A") == peptide_length
    violations = run_pipeline_validation(safe)
    assert not violations, violations
    print(json.dumps({
        "unsafe_contig_has_false_junction_bond": false_bond,
        "junction_distance_A": distance, "safe_receptor_residues": 53,
        "safe_generated_peptide_length": peptide_length, "safe_total_residues": 53 + peptide_length,
        "same_chain": "A", "same_index_group": True,
        "native_validation_violations": violations,
    }, indent=2))


if __name__ == "__main__" and "--native-check" in sys.argv:
    check_native_gap(Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 5)
    raise SystemExit(0)


HERE = Path(__file__).resolve().parents[1] / "benchmark_model"
sys.path.insert(0, str(HERE))
from benchmark_common import read_csv, write_csv

spec = importlib.util.spec_from_file_location("rfd4_crop_adapter", HERE / "1_run_rfd4.py")
rfd4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rfd4)


class RFD4CropInputsTest(unittest.TestCase):
    def setUp(self):
        self.row = {"complex_id": "example", "hotspot_id": "A107", "internal_residue": 107,
                    "hotspot_atoms": "CG,OD1,OD2", "receptor_length": 53,
                    "receptor_cif": "/tmp/full_receptor.cif"}

    def test_terminal_crop_keeps_source_hotspot_number(self):
        self.row.update(retained_ranges="74-126")
        entry = next(iter(rfd4.build_spec(self.row, peptide_length=5).values()))
        self.assertEqual(entry["contig"], "PEP:5-5,/0,A74-126")
        self.assertIn("/107/", entry["conditions"]["C_HOT"]["true"][0]["select"])

    def test_gap_requires_annotated_input_and_skips_contig(self):
        self.row.update(retained_ranges="1-33,107-126")
        with self.assertRaises(ValueError):
            rfd4.build_spec(self.row, peptide_length=5)
        entry = next(iter(rfd4.build_spec(self.row, "/tmp/gap.cif", peptide_length=5).values()))
        self.assertNotIn("contig", entry)
        self.assertTrue(entry["input_as_annotated_cif"])

    def test_both_input_paths_receive_the_same_configured_length(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            settings = {"output_dir": str(root), "samples_per_hotspot": 100, "seed": 42,
                        "analysis_python": sys.executable, "rfd4": {
                "root": str(root), "script": str(root / "run.sh"),
                "checkpoint_bundle": str(root / "weights"), "compile_lengths": "auto"}}
            for length in range(2, 10):
                settings["peptide_length"] = length
                (root / "settings.yaml").write_text(yaml.safe_dump(settings))
                inputs = []
                for ranges in ("67-126", "1-33,100-126"):
                    row = dict(self.row, run_root=str(root), retained_ranges=ranges, receptor_length=60)
                    with patch.object(rfd4.subprocess, "run") as prepare:
                        task = rfd4.prepare_protein(settings, row["complex_id"], [row])
                    work = Path(task["work_dir"])
                    design = next(iter(yaml.safe_load((work / "input.yaml").read_text()).values()))
                    inputs.append(design)
                    if "," in ranges:
                        prepare.assert_called_once()
                        command = prepare.call_args.args[0]
                        self.assertEqual(command[command.index("--peptide-length") + 1], str(length))
                        self.assertEqual(design["input"], str(work / "receptor_gap_input.cif"))
                    else:
                        prepare.assert_not_called()
                        self.assertEqual(design["contig"], f"PEP:{length}-{length},/0,A67-126")
                    padded = 16 * ((60 + length + 15) // 16)
                    self.assertIn(f"compile_lengths=[{padded}]", yaml.safe_load((work / "A107.task.yaml").read_text())["command"])
                self.assertEqual(inputs[0]["conditions"], inputs[1]["conditions"])
            self.assertEqual(rfd4.choose_batch_size(300, peptide_length=2), 20)
            self.assertEqual(rfd4.choose_batch_size(300, peptide_length=9), 10)

    def test_ranges_are_ordered_and_nonoverlapping(self):
        self.assertEqual(rfd4.parse_ranges("1-33,107-126"), [(1, 33), (107, 126)])
        for invalid in ("1-33,30-126", "107-126,1-33", "0-33", "33-1"):
            with self.assertRaises(ValueError):
                rfd4.parse_ranges(invalid)

    def test_configured_budgets_set_native_replicates_and_task_counts(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            settings = {"analysis_python": sys.executable, "peptide_length": 3, "seed": 97,
                        "rfd4": {"root": str(root), "script": str(root / "run.sh"),
                                 "checkpoint_bundle": str(root / "weights")}}
            row = dict(self.row, run_root=str(root), retained_ranges="74-126")
            for samples, batch in ((1, 1), (7, 1), (30, 10), (75, 25), (100, 100), (150, 50), (200, 100)):
                with self.subTest(samples=samples):
                    settings["samples_per_hotspot"] = samples
                    (root / "settings.yaml").write_text(yaml.safe_dump(settings))
                    task = rfd4.prepare_protein(settings, row["complex_id"], [row])
                    self.assertEqual(task["batch_size"], batch)
                    self.assertEqual(task["num_of_batch"], samples // batch)
                    work = Path(task["work_dir"])
                    analysis = yaml.safe_load((work / "A107.task.yaml").read_text())
                    self.assertIn(f"num_replicates={samples}", analysis["command"])
                    self.assertIn("seed=97", analysis["command"])
                    self.assertEqual(analysis["batch_size"], batch)
                    self.assertEqual(analysis["num_of_batch"], samples // batch)
            self.assertEqual(rfd4.choose_batch_size(321, samples_per_hotspot=75), 5)
            self.assertEqual(rfd4.choose_batch_size(53, maximum=20, samples_per_hotspot=75), 5)

    def test_fresh_preparation_uses_every_selected_protein(self):
        with tempfile.TemporaryDirectory() as directory:
            mapping = Path(directory) / "hotspots_mapping.csv"
            rows = [dict(self.row, complex_id=f"protein{index:02d}", receptor_length=53 + index)
                    for index in range(67)]
            write_csv(mapping, rows)
            settings = {"output_dir": directory, "previous_output_dir": str(Path(directory) / "missing_old_run")}
            with patch.object(rfd4, "prepare_protein", side_effect=lambda config, cid, selected: {
                     "task_id": cid, "hotspot_count": len(selected),
                 }) as prepare, \
                 patch.object(rfd4, "write_task_manifest", side_effect=lambda model, tasks, **kwargs: tasks):
                tasks = rfd4.prepare_tasks(mapping, settings=settings)
            self.assertEqual([task["task_id"] for task in tasks], [row["complex_id"] for row in rows])
            self.assertEqual(prepare.call_count, 67)
            self.assertFalse(mapping.with_name("rfd4_hotspots_mapping.csv").exists())

    def test_rfd_hotspots_keep_independent_hydra_directories(self):
        spec = importlib.util.spec_from_file_location("rfd_flat_writer", HERE / "3_run_rfd.py")
        rfd = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(rfd)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model = root / "model"
            (model / "config/inference").mkdir(parents=True)
            (model / "config/inference/base.yaml").write_text(yaml.safe_dump({
                "inference": {}, "contigmap": {}, "ppi": {}, "diffuser": {},
            }))
            settings = {
                "output_dir": str(root), "final_dir": str(root / "final"),
                "analysis_python": sys.executable, "samples_per_hotspot": 100, "seed": 42, "peptide_length": 5,
                "rfd": {"root": str(model), "python": sys.executable,
                        "checkpoint": str(model / "model.pt"), "diffusion_steps": 50},
            }
            (root / "settings.yaml").write_text(yaml.safe_dump(settings))
            mapping = root / "_work/inputs/hotspots_mapping.csv"
            mapping.parent.mkdir(parents=True)
            rows = [dict(self.row, run_root=str(root), hotspot_id=f"A{residue}",
                         internal_residue=residue, receptor_pdb=str(mapping.parent / "example.pdb"))
                    for residue in (107, 108)]
            write_csv(mapping, rows)
            tasks = read_csv(rfd.prepare_tasks(mapping, settings=settings))
            work = root / "_work/rfd/example"
            directories = []
            for row, task in zip(rows, tasks):
                hotspot = row["hotspot_id"]
                command = yaml.safe_load(Path(task["task_path"]).read_text())["command"]
                overrides = dict(arg.split("=", 1) for arg in command if "=" in arg)
                directories.append(overrides["hydra.run.dir"])
                self.assertEqual(directories[-1], str(work / f"{hotspot}.hydra"))
                self.assertFalse((work / f"{hotspot}.yaml").exists())
                self.assertEqual(overrides["inference.output_prefix"],
                                 str(root / "results/example" / hotspot / "design"))
            self.assertEqual(len(set(directories)), 2)

if __name__ == "__main__":
    unittest.main()
