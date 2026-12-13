"""Focused checks for mapped receptor geometry and filtered recall."""

import importlib.util
import json
from pathlib import Path

import gemmi
import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("sampling_evaluate", Path(__file__).resolve().parents[1] / "final_analysis/sampling_validation_evaluate.py")
evaluate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evaluate)


def residue(number, offset=0):
    result = gemmi.Residue()
    result.name = "ALA"
    result.seqid = gemmi.SeqId(number, " ")
    coordinates = {"N": [0, 0, 0], "CA": [1.45, 0, 0], "C": [2, 1.4, 0],
                   "O": [1.5, 2.5, 0], "CB": [1.7, -0.6, 1.3]}
    for name, xyz in coordinates.items():
        atom = gemmi.Atom()
        atom.name = name
        atom.element = gemmi.Element(name[0])
        atom.pos = gemmi.Position(*(np.asarray(xyz) + offset))
        result.add_atom(atom)
    return result


def test_restored_backbone_does_not_hide_broken_sidechain():
    original = [residue(1), residue(2, 8)]
    generated = [r.clone() for r in original]
    generated[1].find_atom("CB", "*").pos.x += 7
    metrics = evaluate.receptor_metrics(generated, original, evaluate.common.backbone(original), np.array([False]))
    assert metrics["backbone_rmsd_A"] < 1e-10
    assert metrics["connected_pairs"] == 0
    assert metrics["heavy_atom_rmsd_A"] > 1
    assert np.max(np.abs(metrics["sidechain_bond_delta_A"])) > 4


def test_rigid_transform_has_zero_receptor_drift():
    original = [residue(1), residue(2, 8)]
    generated = [r.clone() for r in original]
    rotation = np.asarray([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    for r in generated:
        for atom in r:
            atom.pos = gemmi.Position(*(np.asarray(list(atom.pos)) @ rotation + [5, 10, 20]))
    metrics = evaluate.receptor_metrics(generated, original, evaluate.common.backbone(original), np.array([False]))
    assert metrics["backbone_rmsd_A"] < 1e-10
    assert metrics["heavy_atom_rmsd_A"] < 1e-10
    np.testing.assert_allclose(metrics["intra_bond_delta_A"], 0, atol=1e-10)


def test_crop_gap_is_excluded_even_if_coordinates_are_close(tmp_path):
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    for i in range(1, 4):
        chain.add_residue(residue(i))
    model.add_chain(chain)
    structure.add_model(model)
    path = tmp_path / "reference.pdb"
    structure.write_pdb(str(path))
    mapping = [{"source_index": "1"}, {"source_index": "3"}]
    native = evaluate.common.backbone([residue(1), residue(3)])
    _, edges = evaluate.mapped_reference({"pdb_path": str(path), "receptor_chain": "A"}, mapping, native)
    assert edges.tolist() == [False]


def test_prepared_crop_resolves_original_source_indices(tmp_path):
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    chain.add_residue(residue(1))
    chain.add_residue(residue(2, 8))
    model.add_chain(chain)
    structure.add_model(model)
    path = tmp_path / "receptor.cif"
    structure.make_mmcif_document().write_file(str(path))
    mapping_path = tmp_path / "mapping.csv"
    mapping_path.write_text("source_index,source_chain,input_chain,input_residue\n33,B,A,1\n100,B,A,2\n")
    mapping = [{"source_index": "33"}, {"source_index": "100"}]
    native = evaluate.common.backbone([residue(1), residue(2, 8)])
    retained, edges = evaluate.mapped_reference(
        {"reference_json": "prepared.json", "receptor_cif": str(path), "residue_mapping": str(mapping_path)}, mapping, native)
    assert len(retained) == 2
    assert edges.tolist() == [False]


def test_reference_defects_and_missing_sidechain_are_reported_separately():
    original = [residue(1)]
    original[0].find_atom("N", "*").pos.x -= 1
    generated = [original[0].clone()]
    generated[0].remove_atom("CB", "*")
    metrics = evaluate.receptor_metrics(generated, original, evaluate.common.backbone(original), np.array([], dtype=bool))
    assert metrics["reference_bond_violations"] == 1
    assert metrics["new_bond_violations"] == 0
    assert not metrics["absolute_backbone_pass"]
    assert metrics["no_new_backbone_violations_pass"]
    assert metrics["missing_reference_atoms"] == 1
    assert metrics["sidechain_missing_terms"] > 0
    generated[0].find_atom("O", "*").pos.z += 3
    metrics = evaluate.receptor_metrics(generated, original, evaluate.common.backbone(original), np.array([], dtype=bool))
    assert metrics["new_bond_violations"] == 1
    assert not metrics["no_new_backbone_violations_pass"]


def test_recall_thresholds_and_full_peptide_filter():
    records = [{"complex_id": "test", "is_interface": True} for _ in range(5)]
    windows = evaluate.reference_windows(5, [True] * 4 + [False], 5, records)
    errors = np.full((3, len(windows["window_id"])), np.inf)
    errors[0] = 0.1
    errors[1] = np.where(windows["window_length"] == 1, 1.5, 2.5)
    rows = evaluate.coverage_rows("k1", "test", windows, records, errors, np.array([False, True, False]))
    assert all(row["covered"] for row in rows if not row["geometry_filtered"])
    assert not any(row["covered"] for row in rows if row["geometry_filtered"])
    assert all(row["samples"] == 3 for row in rows)
    assert all(row["eligible_samples"] == 1 for row in rows if row["geometry_filtered"])


def test_duplicate_sample_and_manifest_validation(tmp_path):
    job = dict(condition="k1", target="x", hotspot="A1", task_yaml="task.yaml", raw_dir="raw",
               k=1, sigma=1, steps=60, samples=2)
    manifest = tmp_path / "jobs.json"
    manifest.write_text("[]")
    with pytest.raises(ValueError, match="at least one job"):
        evaluate.read_manifest(manifest)
    manifest.write_text(json.dumps([job, job]))
    with pytest.raises(ValueError, match="Duplicate job"):
        evaluate.read_manifest(manifest)
    job["samples"] = 2.5
    manifest.write_text(json.dumps([job]))
    with pytest.raises(ValueError, match="integer"):
        evaluate.read_manifest(manifest)
    for folder in (tmp_path / "a", tmp_path / "b"):
        folder.mkdir()
        (folder / "x_0_generated.cif").touch()
    with pytest.raises(ValueError, match="Duplicate"):
        evaluate.sample_slots({"raw_dir": str(tmp_path), "samples": 2}, {"sample_regex": r"x_(\d+)_generated\.cif"})


def test_explicit_historical_paths_preserve_sample_slots(tmp_path):
    paths = [str(tmp_path / "design_42.pdb"), "", str(tmp_path / "design_99.pdb")]
    slots = evaluate.sample_slots({"generated_paths": paths, "samples": 3}, {})
    assert slots == {0: Path(paths[0]), 2: Path(paths[2])}
    with pytest.raises(ValueError, match="one slot"):
        evaluate.sample_slots({"generated_paths": paths, "samples": 2}, {})


def test_canonical_restraint_parser_and_malformed_geometry(tmp_path):
    path = tmp_path / "stereo.txt"
    path.write_text("Bond Residue Mean StdDev\nN-CA ALA 1.45 0.02\nCA-CB ALA 1.52 0.02\n-\n"
                    "Angle Residue Mean StdDev\nN-CA-C ALA 111.0 2.7\n-\n"
                    "Non-bonded distance Minimum Tolerance\nC-C 3.4 1.5\n-\n")
    restraints = evaluate.canonical_restraints(path)
    assert restraints["ALA"]["angle"] == [(["N", "CA", "C"], 111.0, 2.7)]
    original = [residue(1)]
    generated = [original[0].clone()]
    generated[0].find_atom("N", "*").pos = gemmi.Position(1.45, -2.5, 0)
    generated[0].remove_atom("CB", "*")
    metrics = evaluate.canonical_metrics(generated, original, restraints)
    assert metrics["canonical_backbone_bond_6sigma_outliers"] == 1
    assert metrics["canonical_backbone_bond_new_6sigma_outliers"] == 1
    assert metrics["canonical_backbone_angle_6sigma_outliers"] == 1
    assert metrics["canonical_sidechain_bond_count"] == 0
    assert metrics["canonical_sidechain_bond_missing_count"] == 1
    assert metrics["canonical_sidechain_bond_6sigma_outlier_fraction"] == ""
    assert metrics["canonical_sidechain_bond_reference_count"] == 1


def test_canonical_backbone_angles_are_residue_specific():
    restraints = evaluate.canonical_restraints()
    means = {name: next(mean for names, mean, std in restraints[name]["angle"] if names == ["N", "CA", "C"])
             for name in ("ALA", "GLY", "PRO")}
    assert len(set(means.values())) == 3
    for name in ("ALA", "GLY", "PRO"):
        assert any(names == ["CA", "C", "O"] for names, _, _ in restraints[name]["angle"])


def test_canonical_acceptance_rejects_intraangle_outlier_and_missing_terms():
    entry = dict(status="ok", peptide_full_backbone_pass=True,
                 peptide_canonical_backbone_bond_count=15, peptide_canonical_backbone_angle_count=10,
                 peptide_canonical_backbone_bond_6sigma_outliers=0, peptide_canonical_backbone_angle_6sigma_outliers=0)
    assert evaluate.peptide_canonical_pass(entry)
    assert not evaluate.peptide_canonical_pass(dict(entry, peptide_canonical_backbone_angle_6sigma_outliers=1))
    assert not evaluate.peptide_canonical_pass(dict(entry, peptide_canonical_backbone_angle_count=9))
    assert not evaluate.peptide_canonical_pass(dict(entry, status="invalid"))


def test_late_diagnostic_error_discards_partial_sample(tmp_path, monkeypatch):
    task = tmp_path / "task.yaml"
    task.write_text("row:\n  complex_id: example\n  hotspot_id: A1\n  model_residue_mapping: unused.csv\n")
    receptor = [residue(1), residue(2, 8)]
    peptide = [residue(i + 1, i * 4) for i in range(5)]
    native_rec, native_pep = evaluate.common.backbone(receptor), evaluate.common.backbone(peptide)
    records = [{"complex_id": "example", "is_interface": True} for _ in peptide]
    monkeypatch.setattr(evaluate.common, "read_csv", lambda path: [])
    monkeypatch.setattr(evaluate, "_reference", lambda row, cutoff: (native_rec, native_pep, records, [True] * 4 + [False]))
    monkeypatch.setattr(evaluate, "mapped_reference", lambda *args: (receptor, np.array([False])))
    monkeypatch.setattr(evaluate, "output_residues", lambda *args: (receptor, peptide))
    original_metrics = evaluate.receptor_metrics

    def incomplete_metrics(*args):
        values = original_metrics(*args)
        del values["connected_pairs"]
        return values

    monkeypatch.setattr(evaluate, "receptor_metrics", incomplete_metrics)
    job = dict(condition="test", target="example", hotspot="A1", k=1, sigma=3, steps=60,
               samples=1, task_yaml=str(task), generated_paths=[str(tmp_path / "sample.pdb")])
    rows, _, _, errors, passing = evaluate.evaluate_job(job, tmp_path / "results")
    assert rows[0]["status"] == "invalid"
    assert "connected_pairs" in rows[0]["error"]
    assert not rows[0]["peptide_canonical_pass"]
    assert not rows[0]["usable_absolute_pass"]
    assert not rows[0]["usable_no_new_reference_violations_pass"]
    assert not passing.any() and np.isinf(errors).all()
    with np.load(tmp_path / "results/metrics/test/example/A1.npz") as arrays:
        assert np.isnan(arrays["backbone_A"]).all()
        assert not any(key.startswith("receptor_0_") for key in arrays.files)
