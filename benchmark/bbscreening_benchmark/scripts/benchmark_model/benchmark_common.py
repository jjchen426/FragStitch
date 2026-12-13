"""Shared benchmark paths, data access, geometry and task metadata."""

from __future__ import annotations

from collections import defaultdict
from functools import partial
from pathlib import Path

import numpy as np
import yaml

from mmcif import make_mmcif_document
from table_io import read_csv, timestamp as iso_timestamp, write_csv
from structure_io import BACKBONE, STANDARD_AA3_TO_AA1, SURFACE_TIP_ATOMS, backbone_residues, read_structure

MODELS = ("rfd4", "boltzgen", "rfd")
timestamp = partial(iso_timestamp, "Asia/Shanghai")


# The 2026-11-22 benchmark expanded these three surface TIP groups.
BENCHMARK_TIP_ATOMS = {
    **SURFACE_TIP_ATOMS,
    "Y": "CG,CD1,CD2,CE1,CE2,CZ,OH",
    "T": "CB,OG1,CG2",
    "I": "CB,CG1,CG2,CD1",
}


def read_pdb_paths(path, *, lines=None):
    """Resolve list entries in order, including entries from a saved preparation record."""
    path = Path(path).resolve()
    if lines is None:
        lines = path.read_text().splitlines()
    return [(path.parent / line.strip()).resolve() for line in lines
            if line.strip() and not line.lstrip().startswith("#")]


def read_run_settings(root):
    return yaml.safe_load((Path(root) / "settings.yaml").read_text())


def run_root(row):
    return Path(row["run_root"]) if row.get("run_root") else Path(row["receptor_pdb"]).parents[2]


def analysis_root(root, settings=None):
    root = Path(root)
    saved = root / "settings.yaml"
    if settings is None:
        settings = read_run_settings(root) if saved.exists() else {}
    return root / "results/analysis" if settings.get("final_dir") else root / "results"


def final_root(root):
    root = Path(root)
    settings = read_run_settings(root)
    return Path(settings["final_dir"]) if settings.get("final_dir") else root / "final"


def inputs_root(root):
    root = Path(root)
    saved = root / "settings.yaml"
    settings = read_run_settings(root) if saved.exists() else {}
    if settings.get("inputs_dir"):
        return Path(settings["inputs_dir"])
    if (root / "hotspots_mapping.csv").exists():
        return root
    path = root / "_work/inputs"
    return path if path.exists() or analysis_root(root) != root / "results" else root / "results"


def get_peptide_length(settings):
    length = settings["peptide_length"]
    if type(length) is not int or length < 1:
        raise ValueError("peptide_length must be a positive integer")
    return length


def read_hotspots(mapping_path, *, run_root=None):
    rows = read_csv(mapping_path)
    if run_root is not None:
        for row in rows:
            row["run_root"] = str(run_root)
    return rows


def write_yaml(path, value):
    Path(path).write_text(yaml.safe_dump(value, sort_keys=False, allow_unicode=True))


def heavy_atoms(residue):
    atoms = {}
    for atom in residue:
        if not atom.element.is_hydrogen:
            if atom.name not in atoms or atom.occ > atoms[atom.name].occ:
                atoms[atom.name] = atom
    return atoms


def heavy_xyz(residues):
    return np.asarray([[a.pos.x, a.pos.y, a.pos.z]
                       for r in residues for a in heavy_atoms(r).values()])


def choose_hotspot_atoms(residue, peptide_xyz, cutoff):
    """Select the contacting sidechain group or backbone using the confirmed rule."""
    aa = STANDARD_AA3_TO_AA1[residue.name]
    if aa in ("G", "P"):
        return "ALL", "ALL"
    observed = heavy_atoms(residue)
    sidechain = ("CB",) if aa == "A" else tuple(BENCHMARK_TIP_ATOMS[aa].split(","))

    def distance(names):
        xyz = np.asarray([[observed[name].pos.x, observed[name].pos.y, observed[name].pos.z]
                          for name in names if name in observed])
        if not len(xyz):
            return float("inf")
        return float(np.sqrt(np.min(np.sum((xyz[:, None] - peptide_xyz[None]) ** 2, axis=-1))))

    side_distance, backbone_distance = distance(sidechain), distance(BACKBONE)
    # Incomplete sidechains remain usable when an observed group atom proves contact.
    missing = any(name not in observed for name in sidechain)
    if side_distance <= cutoff:
        return ("CB" if aa == "A" else "TIP"), ",".join(sidechain)
    if backbone_distance <= cutoff or missing or backbone_distance <= side_distance:
        return "BB", ",".join(BACKBONE)
    return ("CB" if aa == "A" else "TIP"), ",".join(sidechain)


def backbone(residues):
    atoms = [heavy_atoms(r) for r in residues]
    xyz = np.asarray([[[a[name].pos.x, a[name].pos.y, a[name].pos.z]
                       for name in BACKBONE] for a in atoms])
    if not np.isfinite(xyz).all():
        raise ValueError("Nonfinite backbone coordinates")
    return xyz


def retained_indices(row):
    """Map generated receptor positions to zero-based positions in the native receptor."""
    if not row.get("retained_ranges"):
        return list(range(int(row["receptor_length"])))
    indices = []
    for part in row["retained_ranges"].split(","):
        start, end = map(int, part.split("-"))
        if start < 1 or end < start or (indices and start <= indices[-1] + 1):
            raise ValueError(f"Invalid retained ranges: {row['retained_ranges']}")
        indices.extend(range(start - 1, end))
    if len(indices) != int(row["receptor_length"]):
        raise ValueError("Retained residue count does not match receptor_length")
    return indices


def task_root(row, model, *, settings=None):
    root = run_root(row)
    suffix = Path(row["complex_id"])
    if not row.get("run_root"):
        suffix /= row["hotspot_id"]
    work, results = root / "_work" / model / suffix, analysis_root(root, settings) / suffix
    work.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    return work, results


def group_hotspots(mapping_path, *, run_root=None):
    groups = defaultdict(list)
    for row in read_hotspots(mapping_path, run_root=run_root):
        groups[row["complex_id"]].append(row)
    return dict(groups)


def model_mapping(root, model):
    path = inputs_root(root) / f"{model}_hotspots_mapping.csv"
    return path if path.exists() else inputs_root(root) / "hotspots_mapping.csv"


def protein_root(row, model):
    root = run_root(row)
    work = root / "_work" / model / row["complex_id"]
    results = root / "results" / row["complex_id"]
    work.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    return work, results


def write_segment_mapping(work, row):
    """Keep each prepared receptor segment's chain and residue identifiers."""
    mapping = read_csv(row["residue_mapping"])
    path = work / "receptor_output_mapping.csv"
    write_csv(path, [{"source_index": item["source_index"], "output_chain": item["input_chain"],
                     "output_residue": item["input_residue"], "output_insertion_code": ""}
                    for item in mapping])
    return str(path)


def write_task(row, model, command, cwd, generated_glob, sample_regex, status="ready", note="",
               *, settings, sample_offset=0, batch_size=None):
    work, results = task_root(row, model, settings=settings)
    flat = bool(row.get("run_root"))
    task_path = work / (f"{row['hotspot_id']}.task.yaml" if flat else "task.yaml")
    summary_path = work / f"{row['hotspot_id']}.summary.yaml" if flat else results / "summary.yaml"
    owner = row["hotspot_id"] if model == "rfd" else "model"
    log_path = work / f"{owner}.log"
    attempts_path = work / (f"{owner}.generation_attempts.yaml" if model == "rfd" else "generation_attempts.yaml")
    samples = settings["samples_per_hotspot"]
    batch_size = (1 if model == "rfd" else samples) if batch_size is None else batch_size
    task = {"model": model, "row": row, "command": command, "cwd": str(cwd),
            "generated_glob": generated_glob, "sample_regex": sample_regex,
            "results_dir": str(results), "summary_path": str(summary_path), "status": status, "note": note,
            "batch_size": batch_size, "num_of_batch": (samples + batch_size - 1) // batch_size,
            "sample_offset": sample_offset}
    write_yaml(task_path, task)
    return {"task_id": f"{row['complex_id']}_{row['hotspot_id']}", "complex_id": row["complex_id"],
            "hotspot_id": row["hotspot_id"], "model": model, "work_dir": str(work),
            "log_path": str(log_path), "attempts_path": str(attempts_path),
            "task_path": str(task_path), "summary_path": str(summary_path), "status": status, "note": note}


def write_task_manifest(model, tasks, *, run_root):
    work = Path(run_root) / "_work" / model
    work.mkdir(parents=True, exist_ok=True)
    manifest = work / "tasks.csv"
    fields = list(dict.fromkeys(key for task in tasks for key in task)) or [
        "task_id", "complex_id", "model", "work_dir", "status"]
    write_csv(manifest, tasks, fields)
    return manifest
