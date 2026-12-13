"""Exercise manifest preparation and downstream consumers on synthetic uncropped CIFs."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import gemmi
import numpy as np
import pytest
import yaml

SCRIPTS = Path(__file__).resolve().parents[1] / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import analysis
import benchmark_common as common
from mmcif import make_mmcif_document
import prepare_bundle
import prepare_cyclic
from receptor_inputs import receptor_sasa
import run_benchmark as runner


def residue(number, x, y, z, *, direction=(1, 0), insertion=" ", name="ALA",
            missing=(), zero=(), alternate=()):
    item = gemmi.Residue()
    item.name, item.seqid = name, gemmi.SeqId(number, insertion)
    item.het_flag, item.entity_type = "A", gemmi.EntityType.Polymer
    offsets = {"N": (0, 0), "CA": (1, 0.4), "C": (2, 0), "O": (2, 0.7), "CB": (1, -0.8)}
    if name == "THR":
        offsets.update(OG1=(1, -1.2), CG2=(1.5, -1.2))
    dx, dy = direction
    for atom_name, (along, across) in offsets.items():
        if atom_name in missing:
            continue
        atom = gemmi.Atom()
        atom.name, atom.element = atom_name, gemmi.Element(atom_name[0])
        atom.pos = gemmi.Position(x + along * dx - across * dy, y + along * dy + across * dx, z)
        atom.occ = 0.0 if atom_name in zero else 1.0
        if atom_name in alternate:
            minor = atom.clone()
            minor.altloc, minor.occ = "A", 0.25
            minor.pos = gemmi.Position(1, 0, 0)
            item.add_atom(minor)
            atom.altloc, atom.occ = "B", 0.75
        item.add_atom(atom)
    return item


def structure(chains):
    result, model = gemmi.Structure(), gemmi.Model("1")
    for label, items in chains.items():
        chain = gemmi.Chain(label)
        for item in items:
            chain.add_residue(item)
            chain[-1].subchain = label
        model.add_chain(chain)
    result.add_model(model)
    result.setup_entities()
    result.assign_label_seq_id()
    return result


def write_cif(path, chains):
    path.parent.mkdir(parents=True, exist_ok=True)
    make_mmcif_document(structure(chains)).write_file(str(path))


def peptide(ring):
    if ring:
        points = [(0, 0), (3, 0), (6, 0), (6, 3), (3, 3), (0, 3)]
    else:
        points = [(3 * i, 0) for i in range(6)]
    result = []
    for i, (x, y) in enumerate(points):
        nx, ny = points[(i + 1) % len(points)] if ring or i < 5 else (x + 3, y)
        result.append(residue(40 + i, x, y, 0, direction=((nx - x) / 3, (ny - y) / 3),
                              insertion="A" if i == 2 else " "))
    return result


@pytest.fixture
def manifest(tmp_path):
    single = [residue(101 + i, 3 * i, 0, 5, alternate=("C", "CB") if i == 0 else ()) for i in range(6)]
    multi = [residue(-2, 0, 0, 3), residue(-1, 4, 0, 3),
             residue(10, 0, 3, 2, insertion="A", name="THR"), residue(11, 3, 3, 2),
             residue(30, 12, 0, 4), residue(31, 15, 0, 4)]
    incomplete = [residue(1, 0, 0, 4), residue(2, 3, 0, 4), residue(10, 30, 0, 4),
                  residue(11, 33, 0, 4, missing=("O",)), residue(12, 36, 0, 4),
                  residue(13, 39, 0, 4, zero=("O",)), residue(14, 42, 0, 4, missing=("C", "O")),
                  residue(15, 45, 0, 4, name="MSE")]
    members = [
        ("linear_t001", "1SYN", {"R": single}, "L", False, "LINEAR", ""),
        ("linear_t002", "2SYN", {"R": multi}, "E", True, "LINEAR", ""),
        ("cyclic_t003", "3SYN", {"H": incomplete, "K": [residue(1, 0, 3, 4), residue(2, 3, 3, 4)]},
         "P", True, "SS*1", "BB+SS*1"),
        ("cyclic_t004", "4SYN", {"F": single}, "B", False, "BB", "SS*1"),
    ]
    rows = []
    for target, pdb, receptor, ligand, merlin, kind, json_kind in members:
        cif = Path("structures") / target / f"{pdb.lower()}.cif"
        sidecar = cif.with_suffix(".json") if json_kind else None
        write_cif(tmp_path / cif, {**receptor, ligand: peptide(bool(json_kind))})
        if sidecar:
            (tmp_path / sidecar).write_text(json.dumps({"cyclic_peptide": {"cyclization_type": json_kind}}))
        rows.append({"target_id": target, "group_id": f"group_{pdb}", "pdb_id": pdb,
                     "peptide_type": target.split("_")[0], "cyclization_type": kind, "backbone_cyclic": kind == "BB",
                     "receptor_chains": ";".join(receptor), "peptide_chain": ligand,
                     "merlin_compute_required": merlin, "uncropped_cif_relpath": str(cif),
                     "cyclic_json_relpath": str(sidecar) if sidecar else ""})
    path = tmp_path / "dataset_manifest.csv"
    common.write_csv(path, rows)
    return path


def settings(manifest, **options):
    return {"inputs_dir": manifest.parent / "inputs", "bundle": {"manifest": manifest, "peptide_type": "all"},
            **options}


def test_segments_native_topology_altloc_and_sasa(manifest):
    config = settings(manifest, workers=2)
    inputs = config["inputs_dir"]
    originals = {manifest.parent / r["uncropped_cif_relpath"] for r in common.read_csv(manifest)}
    before = {path: path.read_bytes() for path in originals}
    with patch.object(prepare_cyclic, "ProcessPoolExecutor", wraps=prepare_cyclic.ProcessPoolExecutor) as pool:
        sites = common.read_csv(prepare_bundle.prepare_hotspots(settings=config))
        pool.assert_called_once_with(max_workers=2)
    selections = common.read_csv(inputs / "selection.csv")
    assert [s["input_segments"] for s in selections] == ["1", "3", "4", "1"]
    windows = common.read_csv(inputs / "native_windows.csv")
    combined = []
    for row in common.read_csv(manifest):
        cid = row["pdb_id"].lower()
        path = inputs / cid
        ref = json.loads((path / "reference.json").read_text())
        assert (ref["target_id"], ref["peptide_type"], ref["pdb_id"]) == (
            row["target_id"], row["peptide_type"], row["pdb_id"])
        source = manifest.parent / row["uncropped_cif_relpath"]
        assert ref["source_cif"] == str(source)
        assert ref["source_cyclic_json"] == (str(manifest.parent / row["cyclic_json_relpath"])
                                             if row["cyclic_json_relpath"] else None)
        closed = cid == "3syn"
        assert ref["peptide_edges"] == [True] * 5 + [closed]
        assert ref["backbone_cyclic"] is closed
        assert (ref["closure_CN_distance_A"] <= 2) == (row["peptide_type"] == "cyclic")
        target_windows = [w for w in windows if w["complex_id"] == cid]
        expected = [[(start + i) % 6 for i in range(5)] for start in range(6 if closed else 2)]
        assert [w["indices"] for w in target_windows] == [";".join(map(str, indices)) for indices in expected]
        assert [w["wraps"] for w in target_windows] == [str(indices[-1] < indices[0]) for indices in expected]
        records = ref["peptide_records"]
        assert all(r["chain"] == "Z" and r["is_interface"] == (r["distance_A"] <= 5) for r in records)
        assert ref["source_peptide_chain"] == row["peptide_chain"]
        chains = row["receptor_chains"].split(";")
        assert ref["receptor_chains"] == chains
        exp = receptor_sasa(source, chains, prepare_bundle.INPUT_DEFAULTS)
        mapping = common.read_csv(path / "residue_mapping.csv")
        for m in mapping:
            assert float(m["sasa_A2"]) == exp[m["source_chain"], int(m["source_residue"]), m["source_insertion_code"]]
        combined.extend({"complex_id": cid, **m} for m in mapping)
        target_sites = [site for site in sites if site["complex_id"] == cid]
        assert all(json.loads(s["segments_json"]) == ref["segments"] for s in target_sites)
        assert {(s["input_chain"], s["internal_residue"]) for s in target_sites} == {
            (m["input_chain"], m["input_residue"]) for m in mapping if float(m["distance_A"]) <= 5 and float(m["sasa_A2"]) > 0}
        for suffix in ("pdb", "cif"):
            native = common.read_structure(path / f"reference.{suffix}")[0]
            assert [c.name for c in native] == [*chains, "Z"]
            for record, item in zip(records, native["Z"], strict=True):
                assert (record["source_residue"], record["source_insertion_code"]) == (item.seqid.num, item.seqid.icode.strip())
            receptor = common.read_structure(path / f"receptor.{suffix}")[0]
            assert [(c.name, len(c)) for c in receptor] == [(s["chain"], s["length"]) for s in ref["segments"]]
            with np.load(path / "reference.npz") as xyz:
                np.testing.assert_allclose(xyz["receptor"], common.backbone([r for c in receptor for r in c]), atol=1e-6)
                np.testing.assert_allclose(xyz["peptide"], common.backbone(list(native["Z"])), atol=1e-6)
            if cid == "1syn":
                assert [a.pos.z for a in receptor["A"][0] if a.name in ("C", "CB")] == [5, 5]
                assert all(a.altloc == "\0" for a in native["R"][0])
        if cid == "1syn":
            assert [s["hotspot_id"] for s in target_sites] == [f"A{i}" for i in range(1, 7)]
            assert all(r["distance_A"] == 5 and r["is_interface"] for r in records)
        if cid == "2syn":
            assert [s["hotspot_id"] for s in target_sites] == ["Rm2", "Rm1", "R10A", "R11", "R30", "R31"]
            assert target_sites[2]["hotspot_atoms"] == "CB,OG1,CG2"
        if cid == "3syn":
            assert [m["source_residue"] for m in mapping if m["source_chain"] == "H"] == ["1", "2", "10", "12"]
            filtered = receptor_sasa(path / "reference.cif", chains, prepare_bundle.INPUT_DEFAULTS)
            assert exp["H", 10, ""] < filtered["H", 10, ""]
    assert common.read_csv(inputs / "residue_mapping.csv") == combined
    assert yaml.safe_load((inputs / "summary.yaml").read_text())["targets"] == 4
    assert all(path.read_bytes() == data for path, data in before.items())


def test_cli_selection_and_reuse(manifest):
    root = manifest.parent
    selectors = root / "targets.txt"
    selectors.write_text("# decision\n\n3sYn  # include\nlinear_t001\n2SYN\n4syn\nother\n")
    inputs = root / "shared"
    result = subprocess.run([sys.executable, str(SCRIPTS / "prepare_bundle.py"), "--manifest", manifest.name,
                             "--targets-file", selectors.name, "--peptide-type", "all", "--inputs-dir", inputs.name,
                             "--only-merlin-recompute"], cwd=root, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    config_dir = root / "config"
    config_dir.mkdir()
    bundle = {"manifest": "../dataset_manifest.csv", "targets_file": "../targets.txt",
              "peptide_type": "all", "only_merlin_recompute": True}
    path = config_dir / "config.yaml"
    common.write_yaml(path, {"benchmark": {"bundle": bundle, "reference_type": "cyclic", "model": "rfd4",
                                           "output_dir": "out", "inputs_dir": "../shared", "seed": 1, "gpu_count": 1,
                                           "samples_per_hotspot": 1, "peptide_length": 5}})
    config = runner.read_config(path)
    definition = yaml.safe_load((inputs / "preparation.yaml").read_text())
    assert definition["bundle"] == config["bundle"] == {**bundle, "manifest": str(manifest), "targets_file": str(selectors)}
    assert definition["target_ids"] == ["linear_t002", "cyclic_t003"]
    assert "pdb_list" not in config
    mapping = inputs / "hotspots_mapping.csv"
    before = mapping.stat().st_mtime_ns
    assert runner.prepare_inputs(config, SCRIPTS) == mapping
    assert mapping.stat().st_mtime_ns == before
    for changed in ({**config, "bundle": {**config["bundle"], "peptide_type": "cyclic"}},
                    {**config, "sasa_sphere_points": 150}):
        with pytest.raises(ValueError, match="new inputs_dir"):
            runner.prepare_inputs(changed, SCRIPTS)
    selectors.write_text("linear_t002\n")
    with pytest.raises(ValueError, match="new inputs_dir"):
        runner.prepare_inputs(config, SCRIPTS)
    selectors.write_text("linear_t002\ncyclic_t003\n")
    rows = common.read_csv(manifest)
    rows[1]["peptide_chain"] = "S"
    common.write_csv(manifest, rows)
    with pytest.raises(ValueError, match="new inputs_dir"):
        runner.prepare_inputs(config, SCRIPTS)
    assert yaml.safe_load((inputs / "preparation.yaml").read_text()) == definition
    assert mapping.stat().st_mtime_ns == before


def test_crop_retains_original_index_and_full_reference(manifest):
    row = common.read_csv(manifest)[0]
    source = manifest.parent / row["uncropped_cif_relpath"]
    model = common.read_structure(source)[0]
    write_cif(source, {"R": [residue(90, -3, 0, 6), *model["R"]], "L": list(model["L"])})
    config = settings(manifest, crop={"retained_regions": {"1SYN": [["R", "A101", "A106"]]},
                                      "allowed_spatial_exceptions": {"1SYN": ["R:90"]}, "min_sequence_buffer": 0})
    sites = common.read_csv(prepare_bundle.prepare_hotspots(settings=config))
    sites = [s for s in sites if s["complex_id"] == "1syn"]
    assert [s["hotspot_id"] for s in sites] == [f"A{i}" for i in range(2, 8)]
    assert [s["internal_residue"] for s in sites] == list(map(str, range(1, 7)))
    assert common.read_structure(sites[0]["pdb_path"])[0]["R"][0].seqid.num == 90
    assert len(common.read_structure(sites[0]["receptor_pdb"])[0]["A"]) == 6
    selection = common.read_csv(config["inputs_dir"] / "selection.csv")[0]
    assert (selection["cropped"], selection["retained_regions"], selection["source_receptor_length"]) == (
        "True", "R:101-106", "7")
    removed, = common.read_csv(config["inputs_dir"] / "crop_near_residues.csv")
    assert (removed["pdb_id"], removed["chain"], removed["residue"], removed["allowed_exception"]) == ("1SYN", "R", "90", "True")


def test_concurrent_launchers_preserve_one_selected_cohort(manifest):
    inputs = manifest.parent / "shared"

    def launch(kind):
        return subprocess.run([sys.executable, str(SCRIPTS / "prepare_bundle.py"), "--manifest", str(manifest),
                               "--inputs-dir", str(inputs), "--peptide-type", kind], capture_output=True, text=True)

    kinds = ("linear", "cyclic")
    with ThreadPoolExecutor(2) as pool:
        results = list(pool.map(launch, kinds))
    assert sorted(r.returncode for r in results) == [0, 1]
    assert "new inputs_dir" in next(r.stderr for r in results if r.returncode)
    winner = next(kind for kind, r in zip(kinds, results) if not r.returncode)
    selected = [r for r in common.read_csv(manifest) if r["peptide_type"] == winner]
    record = yaml.safe_load((inputs / "preparation.yaml").read_text())
    assert record["target_ids"] == [r["target_id"] for r in selected]
    assert {r["complex_id"] for r in common.read_csv(inputs / "hotspots_mapping.csv")} == {r["pdb_id"].lower() for r in selected}


@pytest.mark.parametrize("kind,flag,closed", [("BB", False, True), ("SS*2", True, False), ("", True, True)])
def test_manifest_cyclization_fallback(manifest, kind, flag, closed):
    row = common.read_csv(manifest)[2]
    row.update(cyclization_type=kind, backbone_cyclic=flag, cyclic_json_relpath="")
    common.write_csv(manifest, [row])
    config = settings(manifest, bundle={"manifest": manifest}, reference_type="cyclic")
    prepare_bundle.prepare_hotspots(settings=config)
    ref = json.loads((config["inputs_dir"] / "3syn/reference.json").read_text())
    assert ref["backbone_cyclic"] is closed and ref["source_cyclic_json"] is None


def test_z_chain_collision_and_empty_selection(manifest):
    rows = common.read_csv(manifest)
    rows[0]["receptor_chains"] = "Z"
    common.write_csv(manifest, rows)
    config = settings(manifest)
    with pytest.raises(ValueError, match="linear_t001.*chain Z"):
        prepare_bundle.prepare_hotspots(settings=config)
    assert not (config["inputs_dir"] / "hotspots_mapping.csv").exists()
    selectors = manifest.parent / "none.txt"
    selectors.write_text("# empty\n")
    config["bundle"]["targets_file"] = selectors
    assert common.read_csv(prepare_bundle.prepare_hotspots(settings=config)) == []
    assert yaml.safe_load((config["inputs_dir"] / "summary.yaml").read_text())["targets"] == 0


def test_interface_windows_and_sasa_have_independent_denominators(manifest):
    row = common.read_csv(manifest)[0]
    common.write_csv(manifest, [row])
    source = manifest.parent / row["uncropped_cif_relpath"]
    write_cif(source, {"R": [residue(106, 15, 0, 5)], "L": peptide(False)})
    for positive in (True, False):
        config = settings(manifest, inputs_dir=manifest.parent / f"positive-{positive}",
                          require_positive_receptor_sasa=positive)
        with patch.object(prepare_cyclic, "full_receptor_sasa", return_value={("R", 106, ""): 0.0}):
            sites = common.read_csv(prepare_bundle.prepare_hotspots(settings=config))
        inputs = config["inputs_dir"]
        assert [s["hotspot_id"] for s in sites] == ([] if positive else ["A1"])
        assert [w["indices"] for w in common.read_csv(inputs / "native_windows.csv")] == ["1;2;3;4;5"]
        assert common.read_csv(inputs / "selection.csv")[0]["native_interface_residues"] == "1"


def model_config(manifest, model):
    root = manifest.parent
    base = root / "native/src/boltzgen/resources/config/design.yaml"
    base.parent.mkdir(parents=True, exist_ok=True)
    common.write_yaml(base, {"data": {"cfg": {}}, "trainer": {}, "writer": {}})
    return {"bundle": {"manifest": manifest.name, "peptide_type": "all"},
            "model": model, "output_dir": model, "inputs_dir": "inputs", "peptide_length": 5,
            "samples_per_hotspot": 1, "seed": 7, "gpu_count": 1, "recall_thresholds_A": [0.01], "prefixes": [1],
            "rfd4": {"root": "native", "script": "native/run.sh", "checkpoint_bundle": "native/weights"},
            "boltzgen": {"root": "native", "python": sys.executable, "checkpoint": "native/bg.ckpt", "moldir": "native/mols"},
            "rfd": {"root": "native", "python": sys.executable, "checkpoint": "native/rfd.pt", "diffusion_steps": 50}}


def write_generated(path, row, indices):
    receptor = common.read_structure(row["receptor_cif"])[0]
    ligand = common.read_structure(row["pdb_path"])[0]["Z"]
    sample = structure({"Z": [ligand[i] for i in indices], **{c.name: list(c) for c in reversed(list(receptor))}})
    for chain in sample[0]:
        for item in chain:
            for atom in item:
                x, y, z = atom.pos
                atom.pos = gemmi.Position(20 - y, x - 9, z + 11)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".pdb":
        sample.write_pdb(str(path))
    else:
        make_mmcif_document(sample).write_file(str(path))


@pytest.mark.parametrize("model", common.MODELS)
def test_prepare_only_native_tasks_and_analysis(manifest, model):
    config = model_config(manifest, model)
    directory = manifest.parent
    config_path = directory / "config.yaml"
    common.write_yaml(config_path, {"benchmark": config})
    result = subprocess.run([sys.executable, "-I", "-B", str(SCRIPTS / "run_benchmark.py"),
                             "--config", str(config_path), "--prepare-only"], cwd=directory,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    root, inputs = directory / model, directory / "inputs"
    runner.validate_task_inputs(root, [model])
    jobs = runner.scheduler.jobs_for(root, model, common.read_run_settings(root))
    task_paths = [path for job in jobs for path in job["paths"]]
    sites = common.read_csv(inputs / "hotspots_mapping.csv")
    assert len(task_paths) == len(set(task_paths)) == len(sites)
    tasks = {}
    for path in task_paths:
        task = yaml.safe_load(path.read_text())
        row = task["row"]
        cid, site = row["complex_id"], row["hotspot_id"]
        tasks[cid, site] = (path, row)
        segments = json.loads(row["segments_json"])
        parts = [f"{s['chain']}1-{s['length']}" for s in segments]
        chain, number, atoms = row["input_chain"], row["internal_residue"], row["hotspot_atoms"]
        if model == "rfd4":
            spec = yaml.safe_load((path.parent / "input.yaml").read_text())[f"{cid}_{site}"]
            assert spec["contig"] == ",/0,".join(["PEP:5-5", *parts])
            assert spec["conditions"]["C_HOT"]["true"] == [{"select": f"sel('{chain}/*/{number}/[{atoms}]')"}]
        elif model == "boltzgen":
            spec = yaml.safe_load((path.parent / "input.yaml").read_text())["designs"][f"{cid}_{site}"]["entities"]
            assert spec[0]["file"]["include"] == [{"chain": {"id": s["chain"]}} for s in segments]
            assert spec[0]["file"]["binding_types"] == [{"chain": {"id": chain, "binding": number}}]
            assert spec[1] == {"protein": {"id": "Z", "sequence": 5}}
        else:
            options = dict(token.split("=", 1) for token in task["command"] if "=" in token)
            assert json.loads(options["contigmap.contigs"]) == ["/0 ".join([*parts, "5-5"])]
            assert json.loads(options["ppi.hotspot_res"]) == [f"{chain}{number}"]

    samples = [("2syn", "R10A", [0, 1, 2, 3, 4]), ("3syn", "K1", [4, 5, 0, 1, 2])]
    for cid, site, indices in samples:
        task_path, row = tasks[cid, site]
        raw = root / "results" / cid
        generated = {"rfd4": raw / "inference_samples" / f"{cid}_{site}_0_generated.cif",
                     "boltzgen": raw / f"{cid}_{site}_0.cif", "rfd": raw / site / "design_7.pdb"}[model]
        write_generated(generated, row, indices)
        analysis.analyze_tasks([task_path])
        destination = root / "results/analysis" / cid
        sample = common.read_csv(destination / "samples.csv")[0]
        assert sample["status"] == "ok", sample["error"]
        assert float(sample["receptor_rmsd_A"]) < 1e-6 and float(sample["best_rmsd_A"]) < 1e-6
        assert sample["best_window_id"] == f"{cid}_w{indices[0] + 1}"
        coverage = next(r for r in common.read_csv(destination / "coverage.csv") if r["min_run_length"] == "5")
        assert (int(coverage["covered_interface_residues"]), int(coverage["interface_residues"])) == (5, 6)


def test_analysis_preserves_sample_counts_with_no_native_interface_windows(manifest):
    common.write_csv(manifest, common.read_csv(manifest)[:1])
    config = model_config(manifest, "rfd4")
    config["native_interface_cutoff_A"] = 4.9
    root = manifest.parent / "rfd4"
    path = manifest.parent / "config.yaml"
    common.write_yaml(path, {"benchmark": config})
    runner.run(path, prepare_only=True)
    task = root / "_work/rfd4/1syn/A1.task.yaml"
    row = yaml.safe_load(task.read_text())["row"]
    write_generated(root / "results/1syn/inference_samples/1syn_A1_0_generated.cif", row, range(5))
    analysis.analyze_tasks([task])
    out = root / "results/analysis"
    recall = common.read_csv(out / "1syn/recall.csv")[0]
    assert (recall["windows"], recall["recall"], recall["output_count"], recall["valid_count"]) == ("0", "", "1", "1")
    aggregate = common.read_csv(out / "recall.csv")[0]
    assert aggregate["macro_recall"] == aggregate["micro_recall"] == ""
    coverage = common.read_csv(out / "1syn/coverage.csv")[0]
    assert (coverage["interface_residues"], coverage["interface_coverage"], coverage["native_residues"]) == ("0", "", "6")


@pytest.mark.parametrize("kind", ["linear", "cyclic"])
def test_legacy_source_lists_and_preparation_records(manifest, kind):
    root = manifest.parent
    row = common.read_csv(manifest)[0 if kind == "linear" else -1]
    pdb, chain, ligand = row["pdb_id"], row["receptor_chains"], row["peptide_chain"]
    model = common.read_structure(root / row["uncropped_cif_relpath"])[0]
    config = model_config(manifest, "rfd4")
    del config["bundle"]
    config.update(reference_type=kind, workers=1, native_interface_cutoff_A=5.1,
                  crop={"spatial_buffer_A": 8}, hotspot_distance_max_A=5, require_positive_receptor_sasa=True,
                  sasa_probe_radius_A=1.4, sasa_sphere_points=100)
    document = {"benchmark": config}
    if kind == "linear":
        source = root / f"{pdb}.pdb"
        structure({chain: list(model[chain]), ligand: list(model[ligand])}).write_pdb(str(source))
    else:
        old = root / "legacy"
        saved = old / "homology/results"
        exported = old / "representatives" / pdb
        saved.mkdir(parents=True)
        exported.mkdir(parents=True)
        common.write_csv(saved / "members.csv", [{**row, "is_representative": True, "peptide_length": len(model[ligand])}])
        common.write_csv(saved / "chains.csv", [{"pdb_id": pdb, "chain_id": chain, "role": "receptor",
                                                  "observed_length": len(model[chain])}])
        (old / pdb).mkdir()
        (old / pdb / f"{pdb}.json").write_bytes((root / row["cyclic_json_relpath"]).read_bytes())
        source = exported / f"{pdb}_protein.pdb"
        structure({chain: list(model[chain])}).write_pdb(str(source))
        structure({ligand: list(model[ligand])}).write_pdb(str(exported / f"{pdb}_CP.pdb"))
        document.update(dataset={"source_dir": "legacy", "representatives_dir": "legacy/representatives"},
                        selection={"representatives": [pdb], "peptide_length_exclusive_max": 10,
                                   "peptide_contact_fraction_min": 0})
    (root / "pdb_paths.txt").write_text(str(source.relative_to(root)) + "\n")
    path = root / "config.yaml"
    common.write_yaml(path, document)
    resolved = runner.read_config(path)
    mapping = runner.prepare_inputs(resolved, SCRIPTS)
    sites = common.read_csv(mapping)
    record = yaml.safe_load((mapping.parent / "preparation.yaml").read_text())
    assert "bundle" not in record and record["pdb_paths"] == [str(source.relative_to(root))]
    assert runner.prepare_inputs(resolved, SCRIPTS) == mapping
    if kind == "linear":
        assert [s["hotspot_id"] for s in sites] == [f"A{i}" for i in range(1, 7)]
        assert "segments_json" not in sites[0] and "start_index" in common.read_csv(mapping.parent / "native_windows.csv")[0]
    else:
        ref = json.loads(Path(sites[0]["reference_json"]).read_text())
        assert ref["source_protein"] == str(source) and "source_cif" not in ref
        assert ref["peptide_records"][0]["chain"] == ligand
        assert common.read_structure(sites[0]["pdb_path"])[0]["Z"][0].seqid.num == 1
