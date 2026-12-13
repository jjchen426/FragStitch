"""Shared benchmark paths, data access, geometry and task metadata."""

from __future__ import annotations

from collections import defaultdict
import csv
import gzip
from pathlib import Path

import gemmi
import numpy as np
import yaml

AMINO_ACIDS = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))
BACKBONE = ("N", "CA", "C", "O")


def _read_structure(path):
    path = Path(path)
    if path.name.endswith(".zst"):
        import zstandard
        with zstandard.open(path, "rt") as handle:
            text = handle.read()
    elif path.name.endswith(".gz"):
        text = gzip.decompress(path.read_bytes()).decode()
    else:
        text = path.read_text()
    if path.name.removesuffix(".gz").removesuffix(".zst").endswith(".pdb"):
        return gemmi.read_pdb_string(text)
    return gemmi.make_structure_from_block(gemmi.cif.read_string(text).sole_block())


def _residues(chain, *, allow_unknown=False):
    residues = []
    for residue in chain:
        names = {atom.name for atom in residue}
        if residue.name not in AMINO_ACIDS and not (allow_unknown and residue.name == "UNK"):
            if {"N", "CA"} <= names:
                raise ValueError(f"Expected standard amino acid: {chain.name}{residue.seqid} {residue.name}")
            continue
        if not set(BACKBONE) <= names:
            raise ValueError(f"Missing backbone atoms: {chain.name}{residue.seqid}")
        residues.append(residue)
    return residues


# Historical fixed TIP groups retained for this experiment.
TIP_ATOMS = {
    "W": "CG,CD1,CD2,NE1,CE2,CE3,CZ2,CZ3,CH2",
    "H": "CG,ND1,CD2,CE1,NE2",
    "Y": "CZ,OH",
    "F": "CG,CD1,CD2,CE1,CE2,CZ",
    "N": "CB,CG,OD1,ND2",
    "D": "CB,CG,OD1,OD2",
    "Q": "CG,CD,OE1,NE2",
    "E": "CG,CD,OE1,OE2",
    "C": "CB,SG",
    "S": "CB,OG",
    "T": "CB,OG1",
    "L": "CB,CG,CD1,CD2",
    "V": "CG1,CG2",
    "I": "CB,CG2",
    "M": "SD,CE",
    "K": "CE,NZ",
    "R": "CD,NE,CZ,NH1,NH2",
}


_L_AMINO_ACIDS = frozenset(
    "ALA ARG ASN ASP CYS GLN GLU HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)


def _component_type(component_id: str) -> str | None:
    if component_id in _L_AMINO_ACIDS:
        return "L-peptide linking"
    if component_id == "GLY":
        return "peptide linking"
    residue = gemmi.find_tabulated_residue(component_id)
    if residue.kind == gemmi.ResidueKind.AAD:
        return "D-peptide linking"
    if residue.is_amino_acid():
        return "peptide linking"
    if residue.kind == gemmi.ResidueKind.RNA:
        return "RNA linking"
    if residue.kind == gemmi.ResidueKind.DNA:
        return "DNA linking"
    return None


def ensure_chemical_component_types(document: gemmi.cif.Document) -> gemmi.cif.Document:
    """Fill absent known monomer types without changing coordinates or explicit types."""
    for block in document:
        if not block.find_values("_chem_comp.id"):
            continue
        if not block.find_values("_chem_comp.type"):
            category = block.get_mmcif_category("_chem_comp.")
            category["type"] = [False] * len(category["id"])
            block.set_mmcif_category("_chem_comp.", category)
        for row in block.find(["_chem_comp.id", "_chem_comp.type"]):
            if not gemmi.cif.is_null(row[1]):
                continue
            component_id = gemmi.cif.as_string(row[0]).upper()
            component_type = _component_type(component_id)
            if component_type is not None:
                row[1] = gemmi.cif.quote(component_type)
    return document


def make_mmcif_document(structure: gemmi.Structure) -> gemmi.cif.Document:
    """Build a native Gemmi document with viewer-readable known monomer types."""
    return ensure_chemical_component_types(structure.make_mmcif_document())


def read_run_settings(root):
    return yaml.safe_load((Path(root) / "settings.yaml").read_text())


def run_root(row):
    return Path(row["run_root"]) if row.get("run_root") else Path(row["receptor_pdb"]).parents[2]


def analysis_root(root, settings=None):
    root = Path(root)
    saved = root / "settings.yaml"
    if settings is None:
        settings = yaml.safe_load(saved.read_text()) if saved.exists() else {}
    return root / "results/analysis" if settings.get("final_dir") else root / "results"


def final_root(root):
    root = Path(root)
    settings = read_run_settings(root)
    return Path(settings["final_dir"]) if settings.get("final_dir") else root / "final"


def inputs_root(root):
    root = Path(root)
    saved = root / "settings.yaml"
    settings = yaml.safe_load(saved.read_text()) if saved.exists() else {}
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


def read_csv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_hotspots(mapping_path, *, run_root=None):
    rows = read_csv(mapping_path)
    if run_root is not None:
        for row in rows:
            row["run_root"] = str(run_root)
    return rows


def write_csv(path, rows, fields=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    fields = fields or list(rows[0])
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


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
