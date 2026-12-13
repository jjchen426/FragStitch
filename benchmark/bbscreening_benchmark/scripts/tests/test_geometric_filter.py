"""Exercise geometry limits, native model layouts and filtered final exports."""

import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import gemmi
import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
import analysis
import benchmark_common as common
import compact_rmsd
import export_final
import geometric_filter as geometry


def peptide_pair(cis=False):
    alpha, beta, oxygen = np.deg2rad([117.5, 57.5, -122.5])
    left, right = np.zeros((4, 3)), np.zeros((4, 3))
    left[1] = [1.525 * np.cos(alpha), 1.525 * np.sin(alpha), 0]
    left[0] = left[1] + [-1.46, 0, 0]
    left[3] = [1.23 * np.cos(oxygen), 1.23 * np.sin(oxygen), 0]
    right[0] = [1.33, 0, 0]
    right[1] = right[0] + [1.46 * np.cos(beta), (1 if cis else -1) * 1.46 * np.sin(beta), 0]
    right[2] = right[1] + [1.525, 0, 0]
    right[3] = right[2] + [1.23, 0, 0]
    return np.stack((left, right))


def add_atom(residue, name, position, *, element=None, occupancy=1., altloc="\0"):
    atom = gemmi.Atom()
    atom.name, atom.element = name, gemmi.Element(element or name[0])
    atom.pos, atom.occ, atom.altloc = gemmi.Position(*position), occupancy, altloc
    residue.add_atom(atom)


def backbone_chain(name, xyz, resname="ALA"):
    chain = gemmi.Chain(name)
    for number, coordinates in enumerate(xyz, 1):
        residue = gemmi.Residue()
        residue.name, residue.seqid = resname, gemmi.SeqId(number, " ")
        for atom_name, position in zip(common.BACKBONE, coordinates):
            add_atom(residue, atom_name, position)
        chain.add_residue(residue)
    return chain


def fixture(root, model, budget=4):
    inputs = root / "inputs"
    inputs.mkdir(exist_ok=True)
    receptor = np.arange(36, dtype=float).reshape(3, 4, 3)
    receptor[:, :, 1] += np.arange(3)[:, None] ** 2
    native = peptide_pair()
    np.savez(inputs / "reference.npz", receptor=receptor, peptide=native)
    records = [{"complex_id": "case", "native_index": i + 1, "chain": "P", "source_residue": i + 1,
                "source_insertion_code": "", "amino_acid": "A", "is_interface": True} for i in range(2)]
    (inputs / "reference.json").write_text(json.dumps({"peptide_records": records, "peptide_edges": [True, False]}))
    mapping = [{"output_chain": "A", "output_residue": i + 1, "output_insertion_code": ""} for i in range(3)]
    common.write_csv(inputs / "mapping.csv", mapping)
    row = {"complex_id": "case", "hotspot_id": "A1", "receptor_sequence": "AAA",
           "reference_json": str(inputs / "reference.json"), "reference_npz": str(inputs / "reference.npz"),
           "model_residue_mapping": str(inputs / "mapping.csv")}
    common.write_csv(root / "hotspots_mapping.csv", [row])
    settings = {"peptide_length": 2, "samples_per_hotspot": budget, "final_dir": str(root / "final"),
                "reference_type": "cyclic", "seed": 42, "model": model}
    common.write_yaml(root / "settings.yaml", settings)
    raw = root / "results/case"
    raw.mkdir(parents=True)
    files = []
    for index in range(4):
        if model == "rfd":
            path = raw / "A1" / f"design_{42 + index}.pdb"
        elif model == "rfd4":
            path = raw / "inference_samples" / f"case_A1_{index}" / f"case_A1_{index}_generated.cif.gz"
        else:
            path = raw / f"case_A1_{index:02}.cif"
        path.parent.mkdir(parents=True, exist_ok=True)
        structure, output = gemmi.Structure(), gemmi.Model("1")
        peptide = native.copy()
        if index == 1:
            peptide[1, 0] = [.7, 0, 0]
        else:
            peptide += [0, 20, 0]
        for chain_name, xyz in (("A", receptor), ("B", peptide)):
            resname = "UNK" if chain_name == "B" and index == 2 else "ALA"
            output.add_chain(backbone_chain(chain_name, xyz + [10, 20, -5], resname))
        structure.add_model(output)
        text = structure.make_pdb_string() if model == "rfd" else structure.make_mmcif_document().as_string()
        if index == 3:
            text = "invalid structure\n"
        if path.suffix == ".gz":
            path.write_bytes(gzip.compress(text.encode()))
        else:
            path.write_text(text)
        files.append(path)
    pattern = {"rfd": r"design_(\d+)\.pdb", "rfd4": r"case_A1_(\d+)_generated\.cif\.gz",
               "boltzgen": r"case_A1_(\d+)\.cif"}[model]
    task = root / "_work" / model / "case/A1.task.yaml"
    task.parent.mkdir(parents=True)
    common.write_yaml(task, {"model": model, "row": row, "generated_glob": str(raw / "**" / files[0].name.replace("42", "*")
                       if model == "rfd" else raw / "**" / ("case_A1_*_generated.cif.gz" if model == "rfd4" else "case_A1_*.cif")),
                       "sample_regex": pattern, "sample_offset": 42 if model == "rfd" else 0})
    return task, row, receptor, files


def clash_fixture(root, *, model="rfd", cyclic=False, cropped=False):
    task, row, receptor, files = fixture(root, model)
    native = peptide_pair() + [0, 20, 0]
    reference, ref_model = gemmi.Structure(), gemmi.Model("1")
    row.update(pdb_path=str(root / "reference.pdb"), receptor_chain="A", peptide_chain="Z", receptor_length=3)
    if cyclic:
        ref_model.add_chain(backbone_chain("A", receptor[:2]))
        ref_model.add_chain(backbone_chain("B", receptor[2:]))
        np.savez(row["reference_npz"], receptor=receptor, peptide=native)
        metadata = Path(row["reference_json"])
        saved = json.loads(metadata.read_text())
        saved.update(source_protein=str(root / "source_protein.pdb"), peptide_edges=[True, True])
        metadata.write_text(json.dumps(saved))
    else:
        ref_model.add_chain(backbone_chain("A", receptor))
        for field in ("reference_json", "reference_npz", "model_residue_mapping"):
            del row[field]
        if cropped:
            row["retained_ranges"] = "1-3"
    ref_model.add_chain(backbone_chain("Z", native))
    reference.add_model(ref_model)
    pattern = {"rfd": r"design_(\d+)\.pdb", "rfd4": r"case_A1_(\d+)_generated\.cif\.gz",
               "boltzgen": r"case_A1_(\d+)\.cif"}[model]
    common.write_yaml(task, {"model": model, "row": row, "generated_glob": str(files[0]),
                             "sample_regex": pattern, "sample_offset": 42 if model == "rfd" else 0})
    return task, row, reference, native


def measure(task, *, filtered=True):
    return compact_rmsd.measure_target([task], {"peptide_length": 2, "samples_per_hotspot": 1},
                                       filter_geometry=filtered)


class GeometryFilterTest(unittest.TestCase):
    def test_trans_cis_boundaries_and_editable_thresholds(self):
        for cis in (False, True):
            self.assertEqual(geometry.check_backbone(peptide_pair(cis)), [])
        for limit in geometry.THRESHOLDS["C_N_A"]:
            xyz = peptide_pair()
            xyz[1] += [limit - 1.33, 0, 0]
            self.assertFalse(any(name.startswith("C_N_A") for name, _, _ in geometry.check_backbone(xyz)))
        with patch.dict(geometry.THRESHOLDS, {"C_N_A": [1.34, 1.45]}):
            violations = geometry.check_backbone(peptide_pair())
            self.assertIn(("C_N_A[1-2]", 1.33, "1.34..1.45"), violations)

    def test_sterics_carbonyl_and_nonfinite_values(self):
        xyz = peptide_pair()
        xyz[0, 3] = [0, 0, 1.23]
        self.assertTrue(any(name.startswith("Carbonyl") for name, _, _ in geometry.check_backbone(xyz)))
        xyz = np.concatenate([peptide_pair(), peptide_pair()[:1]])
        self.assertIn(("Nonadjacent_N1_N3_A", 0., ">=1.8"), geometry.check_backbone(xyz))
        xyz[0, 0, 0] = np.nan
        self.assertEqual(geometry.check_backbone(xyz), [("Nonfinite_coordinates", 1, "0")])

    def test_full_linear_sidechain_filters_only_below_the_vdw_limit(self):
        with tempfile.TemporaryDirectory() as folder:
            task, row, reference, native = clash_fixture(Path(folder))
            carbon = native[0, 2]
            reference[0].add_chain(backbone_chain("B", native))
            residue = reference[0]["A"][0]
            add_atom(residue, "H", carbon)
            add_atom(residue, "D", carbon)
            add_atom(residue, "CB", carbon, occupancy=.2, altloc="A")
            add_atom(residue, "CB", carbon + [0, 0, 2.39], occupancy=.8, altloc="B")
            water = gemmi.Residue()
            water.name, water.seqid = "HOH", gemmi.SeqId(4, " ")
            add_atom(water, "O", carbon)
            reference[0]["A"].add_residue(water)
            for distance, expected in ((2.39, "passed"), (2.37, "filtered")):
                with self.subTest(distance=distance):
                    common.heavy_atoms(reference[0]["A"][0])["CB"].pos = gemmi.Position(*(carbon + [0, 0, distance]))
                    reference.write_pdb(row["pdb_path"])
                    bundle = measure(task)
                    self.assertEqual(bundle["geometry_status"][0, 0], expected)
                    if expected == "passed":
                        self.assertEqual(bundle["status"][0, 0], "ok")
                        self.assertLess(bundle["rmsd_A"].max(), .001)
                    else:
                        self.assertEqual(bundle["status"][0, 0], "invalid")
                        self.assertTrue(np.isinf(bundle["rmsd_A"]).all())
                        self.assertTrue(np.isinf(bundle["window_min_rmsd"]).all())
                        metric, value, allowed = bundle["filter_rows"][0, 3:]
                        self.assertEqual((len(bundle["filter_rows"]), metric, allowed),
                                         (1, "Receptor_clash_C1_A1CB", ">=2.38"))
                        self.assertAlmostEqual(float(value), distance)
                        self.assertLess(measure(task, filtered=False)["rmsd_A"].max(), .001)

    def test_exact_boundary_and_worst_relative_overlap_per_peptide_atom(self):
        with tempfile.TemporaryDirectory() as folder:
            _, row, reference, native = clash_fixture(Path(folder))
            residue, carbon = reference[0]["A"][0], native[0, 2]
            limit = .70 * (float(np.float32(1.70)) + gemmi.Element("C").vdw_r)
            add_atom(residue, "CB", carbon)
            for distance, count in ((np.nextafter(limit, 0), 1), (limit, 0), (np.nextafter(limit, np.inf), 0)):
                with self.subTest(distance=distance):
                    residue["CB"][0].pos = gemmi.Position(*(carbon + [0, 0, distance]))
                    index = geometry.receptor_clash_index(row, reference[0], None)
                    self.assertEqual(len(geometry.check_backbone(native, receptor=index)), count)
            add_atom(residue, "OG", carbon + [0, 0, 2.00])
            add_atom(residue, "SG", carbon + [0, 0, 2.05])
            index = geometry.receptor_clash_index(row, reference[0], None)
            self.assertEqual(geometry.check_backbone(native, receptor=index),
                             [("Receptor_clash_C1_A1SG", 2.05, ">=2.45")])
            add_atom(residue, "CD", carbon)
            index = geometry.receptor_clash_index(row, reference[0], None)
            for i, atom in enumerate(common.BACKBONE):
                probe = native + 100
                probe[0, i] = carbon
                limit = .70 * (gemmi.Element(atom[0]).vdw_r + gemmi.Element("C").vdw_r)
                self.assertEqual(geometry.check_receptor_clashes(probe, index),
                                 [(f"Receptor_clash_{atom}1_A1CD", 0., f">={limit:.4g}")])

    def test_cropped_linear_and_multichain_cyclic_use_removed_residues(self):
        for cyclic, chain in ((False, "A"), (True, "A"), (True, "B")):
            with self.subTest(cyclic=cyclic, chain=chain), tempfile.TemporaryDirectory() as folder:
                task, row, reference, native = clash_fixture(Path(folder), cyclic=cyclic, cropped=True)
                reference.write_pdb(row["pdb_path"])
                self.assertEqual(measure(task)["geometry_status"][0, 0], "passed")
                removed = backbone_chain(chain, native[:1])[0].clone()
                removed.seqid = gemmi.SeqId(9, "K")
                reference[0][chain].add_residue(removed)
                reference.write_pdb(row["pdb_path"])
                bundle = measure(task)
                self.assertEqual(bundle["geometry_status"][0, 0], "filtered")
                self.assertEqual(bundle["status"][0, 0], "invalid")
                self.assertTrue(np.isinf(bundle["rmsd_A"]).all())
                self.assertIn(f"Receptor_clash_C1_{chain}9KC", bundle["filter_rows"][:, 3])
                self.assertLess(bundle["receptor_rmsd_A"][0, 0], .001)

    def test_cyclic_reference_with_a_source_requires_the_full_pdb(self):
        with tempfile.TemporaryDirectory() as folder:
            task, _, _, _ = clash_fixture(Path(folder), cyclic=True)
            with self.assertRaisesRegex(FileNotFoundError, "reference.pdb"):
                measure(task)
            saved = yaml.safe_load(task.read_text())
            del saved["row"]["pdb_path"]
            common.write_yaml(task, saved)
            with self.assertRaisesRegex(ValueError, "pdb_path"):
                measure(task)

    def test_invalid_element_radius_fails_reference_preparation(self):
        with tempfile.TemporaryDirectory() as folder:
            task, row, reference, _ = clash_fixture(Path(folder), cyclic=True)
            reference.write_pdb(row["pdb_path"])
            for bad_radius in (np.nan, np.inf, 0., -1.):
                with self.subTest(radius=bad_radius), patch.object(gemmi.Element, "vdw_r", bad_radius):
                    with self.assertRaisesRegex(ValueError, "van der Waals radius"):
                        measure(task)

    def test_diffused_receptor_used_for_rfd4_and_boltzgen_while_rfd_uses_crystal(self):
        for model in ("rfd4", "boltzgen"):
            with self.subTest(model=model), tempfile.TemporaryDirectory() as folder:
                root = Path(folder)
                task, row, reference, native = clash_fixture(root, model=model)
                # Put a clashing CB in the static crystal reference at 1.5 A from peptide C1.
                carbon = native[0, 2]
                add_atom(reference[0]["A"][0], "CB", carbon + [0, 0, 1.50])
                reference.write_pdb(row["pdb_path"])
                # Diffused output has NO clashing CB -> RFD4 & BoltzGen must PASS (ignoring moved crystal sidechain).
                bundle = measure(task)
                self.assertEqual(bundle["geometry_status"][0, 0], "passed")
                self.assertEqual(json.loads(str(bundle["metadata_json"]))["geometry_filter"]["receptor_source"],
                                 "diffused_output")
                # Now put a clashing CB inside the diffused output CIF itself -> must FILTER!
                out_path = Path(yaml.safe_load(task.read_text())["generated_glob"])
                st = common.read_structure(out_path)
                pep_c1 = st[0]["B"][0]["C"][0].pos
                add_atom(st[0]["A"][0], "CB", [pep_c1.x, pep_c1.y, pep_c1.z + 2.37])
                text = st.make_mmcif_document().as_string()
                if out_path.suffix == ".gz":
                    out_path.write_bytes(gzip.compress(text.encode()))
                else:
                    out_path.write_text(text)
                bundle_clash = measure(task)
                self.assertEqual(bundle_clash["geometry_status"][0, 0], "filtered")
                self.assertTrue(np.isinf(bundle_clash["rmsd_A"]).all())
                self.assertEqual(bundle_clash["filter_rows"][0, 3], "Receptor_clash_C1_A1CB")
                # Move diffused CB to 2.39 A (>= 2.38 A) -> must PASS again!
                st[0]["A"][0]["CB"][0].pos = gemmi.Position(pep_c1.x, pep_c1.y, pep_c1.z + 2.39)
                text = st.make_mmcif_document().as_string()
                if out_path.suffix == ".gz":
                    out_path.write_bytes(gzip.compress(text.encode()))
                else:
                    out_path.write_text(text)
                self.assertEqual(measure(task)["geometry_status"][0, 0], "passed")

    def test_vectorized_diffused_clash_matches_kdtree_exactly(self):
        with tempfile.TemporaryDirectory() as folder:
            _, row, reference, native = clash_fixture(Path(folder), model="rfd")
            residue, carbon = reference[0]["A"][0], native[0, 2]
            add_atom(residue, "OG", carbon + [0, 0, 2.00])
            add_atom(residue, "SG", carbon + [0, 0, 2.05])
            add_atom(residue, "CD", carbon + [0, 0, 2.37])
            kd_index = geometry.receptor_clash_index(row, reference[0], None)
            vec_data = geometry.diffused_receptor_clash_data([reference[0]["A"]], "test")
            self.assertEqual(
                geometry.check_receptor_clashes(native, kd_index),
                geometry.check_receptor_clashes(native, vec_data),
            )

    def test_export_rejects_stale_receptor_source_for_all_atom_models(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fixture(root, "rfd4")
            geometry.filter_run(root)
            cache = root / "results/analysis_filtered/case/complete_rmsd.npz"
            with np.load(cache, allow_pickle=False) as saved:
                bundle = dict(saved)
            metadata = json.loads(str(bundle["metadata_json"]))
            metadata["geometry_filter"].pop("receptor_source")
            bundle["metadata_json"] = np.asarray(json.dumps(metadata))
            np.savez_compressed(cache, **bundle)
            with self.assertRaisesRegex(ValueError, "Receptor clash source changed"):
                export_final.export_final(root, filtered=True)

    def test_export_rejects_a_cache_without_the_receptor_vdw_threshold(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fixture(root, "boltzgen")
            geometry.filter_run(root)
            cache = root / "results/analysis_filtered/case/complete_rmsd.npz"
            with np.load(cache, allow_pickle=False) as saved:
                bundle = dict(saved)
            metadata = json.loads(str(bundle["metadata_json"]))
            self.assertEqual(metadata["geometry_filter"]["thresholds"].pop("receptor_vdw_fraction"), .70)
            bundle["metadata_json"] = np.asarray(json.dumps(metadata))
            np.savez_compressed(cache, **bundle)
            with self.assertRaisesRegex(ValueError, "thresholds changed"):
                export_final.export_final(root, filtered=True)

    def test_three_model_layouts_keep_slots_details_and_unfiltered_data(self):
        for model in export_final.MODELS:
            with self.subTest(model=model), tempfile.TemporaryDirectory() as folder:
                root = Path(folder)
                task, row, receptor, files = fixture(root, model)
                original = common.analysis_root(root) / "case/complete_rmsd.npz"
                original.parent.mkdir(parents=True)
                original.write_bytes(b"preserved unfiltered cache")
                raw_before = [path.read_bytes() for path in files]
                with patch.object(compact_rmsd, "whole_window_rmsds", wraps=compact_rmsd.whole_window_rmsds) as measure:
                    geometry.filter_run(root, model=model)
                self.assertEqual(measure.call_count, 2)
                cache = root / "results/analysis_filtered" / "case/complete_rmsd.npz"
                with np.load(cache, allow_pickle=False) as bundle:
                    np.testing.assert_array_equal(bundle["geometry_status"], [["passed", "filtered", "passed", "invalid"]])
                    self.assertTrue(np.isinf(bundle["rmsd_A"][0, [1, 3]]).all())
                    self.assertEqual(bundle["sequence"][0, 2], "XX")
                    self.assertTrue(json.loads(str(bundle["metadata_json"]))["complete_budget"])
                destination = export_final.export_final(root, root / "delivery", filtered=True)
                self.assertEqual(destination, root / "delivery")
                self.assertFalse((destination / "filtered").exists())
                target = destination / "case"
                details = common.read_csv(target / "filter.csv")
                self.assertEqual(list(details[0]), geometry.FILTER_FIELDS)
                self.assertEqual({int(item["Sample"]) for item in details}, set(range(4)))
                self.assertTrue(any(item["Sample"] == "1" and item["Metric"].startswith("Receptor_clash_")
                                    for item in details))
                cn = next(item for item in details if item["Metric"] == "C_N_A[1-2]")
                self.assertAlmostEqual(float(cn["Value"]), .7, places=3)
                summary = common.read_csv(destination / "filter_summary.csv")[0]
                self.assertEqual([int(summary[key]) for key in geometry.SUMMARY_FIELDS[2:]], [4, 2, 1, 1])
                coverage = common.read_csv(destination / "coverage.csv")[0]
                self.assertEqual(float(coverage["Coverage_1p5A_pct"]), 0)
                windows = common.read_csv(destination / "window_coverage.csv")[0]
                self.assertEqual(float(windows["Coverage_2p5A_pct"]), 0)
                self.assertEqual(original.read_bytes(), b"preserved unfiltered cache")
                self.assertEqual(raw_before, [path.read_bytes() for path in files])
                self.assertFalse((root / "final").exists())
                with patch.dict(geometry.THRESHOLDS, {"C_N_A": [1.0, 1.5]}):
                    with self.assertRaisesRegex(ValueError, "thresholds changed"):
                        export_final.export_final(root, root / "delivery", filtered=True)

    def test_exact_filtered_destination_preserves_each_model_run_and_raw_exports(self):
        for model in export_final.MODELS:
            with self.subTest(model=model), tempfile.TemporaryDirectory() as folder:
                root = Path(folder) / "run"
                root.mkdir()
                unfiltered = Path(folder) / "condition"
                unfiltered.mkdir()
                (unfiltered / "README.md").write_text("Original unfiltered report\n")
                _, _, _, files = fixture(root, model)
                preserved = {path: path.read_bytes() for path in [unfiltered / "README.md", *files]}
                table = unfiltered / "coverage.csv"
                table.write_text("Original unfiltered coverage\n")
                preserved[table] = table.read_bytes()
                geometry.filter_run(root)
                destination = unfiltered.with_name(unfiltered.name + "_filtered")
                self.assertEqual(export_final.export_final(root, destination, filtered=True), destination)
                self.assertFalse((destination / "filtered").exists())
                self.assertIn(f"| {model} | 1 / 1 |", (destination / "README.md").read_text())
                self.assertTrue((destination / "case/filter.csv").exists())
                self.assertEqual(len(common.read_csv(destination / "coverage.csv")), 1)
                self.assertEqual(len(common.read_csv(destination / "filter_summary.csv")), 1)
                cache = root / "results/analysis_filtered/case/complete_rmsd.npz"
                self.assertTrue(cache.samefile(destination / "case/complete_rmsd.npz"))
                self.assertEqual(preserved, {path: path.read_bytes() for path in preserved})

    def test_partial_budget_exports_all_present_samples_without_coverage(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fixture(root, "boltzgen", budget=5)
            geometry.filter_run(root, model="boltzgen")
            destination = export_final.export_final(root, filtered=True)
            self.assertEqual(destination, root / "results/review/filtered")
            self.assertEqual(len({r["Sample"] for r in common.read_csv(destination / "case/filter.csv")}), 4)
            self.assertEqual(common.read_csv(destination / "coverage.csv"), [])
            self.assertFalse((destination / "case/complete_rmsd.npz").exists())

    def test_unknown_names_are_opt_in_for_linear_reader(self):
        with tempfile.TemporaryDirectory() as folder:
            _, _, receptor, files = fixture(Path(folder), "boltzgen")
            row = {"receptor_sequence": "AAA"}
            with self.assertRaisesRegex(ValueError, "standard amino acid"):
                analysis.sample_backbone(files[2], row, receptor, peptide_length=2)
            _, _, sequence = analysis.sample_backbone(files[2], row, receptor, peptide_length=2, allow_unknown=True)
            self.assertEqual(sequence, "XX")

    def test_window_coverage_uses_residue_union_not_window_count(self):
        from test_final_export import FinalExportTest
        with tempfile.TemporaryDirectory() as folder:
            helper = FinalExportTest()
            root = helper.add_run(Path(folder))
            path = helper.add_cache(root)
            with np.load(path, allow_pickle=False) as saved:
                bundle = {key: saved[key] for key in saved.files}
            metadata = json.loads(str(bundle["metadata_json"]))
            metadata["geometry_filter"] = {
                "thresholds": geometry.THRESHOLDS,
                "receptor_source": geometry.receptor_clash_source(metadata["model"]),
            }
            bundle.update(metadata_json=np.asarray(json.dumps(metadata)),
                          geometry_status=np.asarray([["passed", "filtered"]]),
                          filter_rows=np.asarray([["A1", "0", "passed", "", "", ""],
                                                  ["A1", "1", "filtered", "C_N_A[1-2]", "1.1", "1.2..1.45"]]))
            cache = root / "results/analysis_filtered/case/complete_rmsd.npz"
            cache.parent.mkdir(parents=True)
            np.savez_compressed(cache, **bundle)
            destination = export_final.export_final(root, filtered=True)
            coverage = common.read_csv(destination / "window_coverage.csv")[0]
            recall = common.read_csv(destination / "recall.csv")[0]
            self.assertEqual(float(coverage["Coverage_2p5A_pct"]), 100)
            self.assertEqual(float(recall["Recall_2p5A_pct"]), 50)


if __name__ == "__main__":
    unittest.main()
