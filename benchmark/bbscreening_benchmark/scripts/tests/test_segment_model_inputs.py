"""Check shared generation inputs for receptors with separately encoded segments."""

import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml


SCRIPTS = Path(__file__).resolve().parents[1] / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import benchmark_common as common


def load_adapter(filename):
    spec = importlib.util.spec_from_file_location("segment_test_" + filename[:-3], SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


RFD4 = load_adapter("1_run_rfd4.py")
BG = load_adapter("2_run_bg.py")
RFD = load_adapter("3_run_rfd.py")


class SegmentModelInputsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        native = self.root / "native"
        base = native / "src/boltzgen/resources/config/design.yaml"
        base.parent.mkdir(parents=True)
        common.write_yaml(base, {"data": {"cfg": {}}, "trainer": {}, "writer": {}})
        self.settings = {
            "output_dir": str(self.root), "final_dir": str(self.root / "final"),
            "peptide_length": 5, "samples_per_hotspot": 100, "seed": 97, "gpus": [0, 1],
            "rfd4": {"root": str(native), "script": str(native / "run.sh"),
                     "checkpoint_bundle": str(native / "weights"), "compile_lengths": "auto"},
            "boltzgen": {"root": str(native), "python": sys.executable,
                         "checkpoint": str(native / "bg.ckpt"), "moldir": str(native / "mols")},
            "rfd": {"root": str(native), "python": sys.executable,
                    "checkpoint": str(native / "rfd.pt"), "diffusion_steps": 50},
        }
        self.segments = [{"chain": "A", "length": 100}, {"chain": "B", "length": 110},
                         {"chain": "C", "length": 100}]
        residue_mapping = self.root / "residue_mapping.csv"
        positions = [(segment["chain"], residue) for segment in self.segments
                     for residue in range(1, segment["length"] + 1)]
        self.mapping_rows = [{"source_index": str(index + 11), "input_chain": chain,
                              "input_residue": str(residue)}
                             for index, (chain, residue) in enumerate(positions)]
        common.write_csv(residue_mapping, self.mapping_rows)
        self.rows = [{"complex_id": "example", "hotspot_id": f"{chain}{residue}",
                      "input_chain": chain, "internal_residue": residue, "hotspot_atoms": "CG,CD1",
                      "receptor_length": 310, "segments_json": json.dumps(self.segments),
                      "receptor_pdb": str(self.root / "receptor.pdb"),
                      "receptor_cif": str(self.root / "receptor.cif"),
                      "residue_mapping": str(residue_mapping),
                      "reference_json": str(self.root / "reference.json"),
                      "reference_npz": str(self.root / "reference.npz")}
                     for chain, residue in (("B", 17), ("C", 9))]
        self.mapping = self.root / "hotspots_mapping.csv"
        common.write_csv(self.mapping, self.rows)

    def prepare(self, length, budget):
        self.settings.update(peptide_length=length, samples_per_hotspot=budget)
        common.write_yaml(self.root / "settings.yaml", self.settings)
        manifests = {}
        with patch.object(RFD4.subprocess, "run", side_effect=AssertionError("No native process needed")):
            for model, adapter in (("rfd4", RFD4), ("boltzgen", BG), ("rfd", RFD)):
                manifests[model] = common.read_csv(adapter.prepare_tasks(self.mapping, settings=self.settings))
        return manifests

    def test_five_mer_native_chain_conditions_and_output_mapping(self):
        manifests = self.prepare(5, 100)
        rfd4 = yaml.safe_load((self.root / "_work/rfd4/example/input.yaml").read_text())
        entry = rfd4["example_B17"]
        self.assertEqual(entry, {
            "input": self.rows[0]["receptor_cif"], "contig": "PEP:5-5,/0,A1-100,/0,B1-110,/0,C1-100",
            "conditions": {
                "C_SEQ": {"true": [{"select": f"sel('{chain}')"} for chain in "ABC"]},
                "C_CRDGRP": {"1": [{"select": f"sel('{chain}/*/*/[N,CA,C,O]')"} for chain in "ABC"]},
                "C_HOT": {"true": [{"select": "sel('B/*/17/[CG,CD1]')"}]},
            },
        })
        bg = yaml.safe_load((self.root / "_work/boltzgen/example/input.yaml").read_text())
        self.assertEqual(bg["designs"]["example_B17"], {"entities": [
            {"file": {"path": self.rows[0]["receptor_cif"],
                      "include": [{"chain": {"id": chain}} for chain in "ABC"],
                      "structure_groups": "all", "binding_types": [{"chain": {"id": "B", "binding": "17"}}]}},
            {"protein": {"id": "Z", "sequence": 5}},
        ]})
        for model in manifests:
            work = self.root / "_work" / model / "example"
            mapping = common.read_csv(work / "receptor_output_mapping.csv")
            self.assertEqual(mapping, [{"source_index": row["source_index"], "output_chain": row["input_chain"],
                                        "output_residue": row["input_residue"], "output_insertion_code": ""}
                                       for row in self.mapping_rows])
            tasks = [yaml.safe_load(path.read_text()) for path in sorted(work.glob("*.task.yaml"))]
            self.assertEqual(len(tasks), 2)
            for task in tasks:
                self.assertEqual(task["row"]["model_residue_mapping"], str(work / "receptor_output_mapping.csv"))
                self.assertEqual(task["row"]["reference_npz"], self.rows[0]["reference_npz"])
        self.assertEqual([len(manifests[model]) for model in ("rfd4", "boltzgen", "rfd")], [1, 2, 2])
        self.assertFalse(list(self.root.rglob("*.sh")))

    def test_lengths_budgets_and_seed_use_shared_native_protocols(self):
        for length, budget in ((3, 30), (7, 75)):
            with self.subTest(length=length, budget=budget):
                manifests = self.prepare(length, budget)
                work = self.root / "_work"
                spec = yaml.safe_load((work / "rfd4/example/input.yaml").read_text())
                self.assertTrue(all(item["contig"].startswith(f"PEP:{length}-{length},/0,")
                                    for item in spec.values()))
                bg = yaml.safe_load((work / "boltzgen/example/input.yaml").read_text())
                self.assertEqual(bg["samples_per_hotspot"], budget)
                self.assertEqual(bg["seed"], 97)
                self.assertTrue(all(item["entities"][1]["protein"]["sequence"] == length
                                    for item in bg["designs"].values()))
                self.assertEqual(bg["native_config"]["diffusion_samples"] *
                                 bg["native_config"]["data"]["cfg"]["multiplicity"], budget)
                for model in manifests:
                    for path in (work / model / "example").glob("*.task.yaml"):
                        task = yaml.safe_load(path.read_text())
                        self.assertEqual(task["batch_size"] * task["num_of_batch"], budget)
                        if model == "rfd4":
                            self.assertIn(f"num_replicates={budget}", task["command"])
                            self.assertIn("seed=97", task["command"])
                        elif model == "rfd":
                            overrides = dict(argument.split("=", 1) for argument in task["command"] if "=" in argument)
                            self.assertEqual(json.loads(overrides["contigmap.contigs"]),
                                             [f"A1-100/0 B1-110/0 C1-100/0 {length}-{length}"])
                            self.assertEqual(json.loads(overrides["ppi.hotspot_res"]), [task["row"]["hotspot_id"]])
                            self.assertEqual(overrides["inference.num_designs"], str(budget))
                            self.assertEqual(overrides["+inference.seed"], "97")
                            self.assertEqual(overrides["inference.deterministic"], "false")
                            self.assertEqual(overrides["inference.cautious"], "false")


if __name__ == "__main__":
    unittest.main()
