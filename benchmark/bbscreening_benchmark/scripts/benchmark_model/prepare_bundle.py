"""Prepare shared benchmark inputs from an uncropped CIF delivery manifest."""

import argparse
import fcntl
import json
from pathlib import Path

import yaml

from benchmark_common import BACKBONE, STANDARD_AA3_TO_AA1, heavy_atoms, read_csv, read_structure, write_yaml
from prepare_cyclic import NativeComplex, nearest_distances, write_prepared_inputs
from reference import residues


INPUT_DEFAULTS = {
    "hotspot_distance_max_A": 5.0, "require_positive_receptor_sasa": True,
    "sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100, "native_interface_cutoff_A": 5.0,
}


def bundle_settings(settings, directory):
    """Normalize selectors and resolve list paths relative to their configuration."""
    bundle = dict(settings["bundle"])
    for field in ("manifest", "targets_file"):
        value = bundle.get(field)
        if field == "manifest" and not value:
            raise ValueError("bundle.manifest is required")
        bundle[field] = str((directory / Path(value).expanduser()).resolve()) if value else None
    bundle.setdefault("peptide_type", settings.get("reference_type", "linear"))
    if bundle["peptide_type"] not in ("linear", "cyclic", "all"):
        raise ValueError("bundle.peptide_type must be linear, cyclic or all")
    if not isinstance(bundle.setdefault("only_merlin_recompute", False), bool):
        raise ValueError("bundle.only_merlin_recompute must be a boolean")
    return {"crop": {}, **INPUT_DEFAULTS, **settings, "bundle": bundle}


def selected_targets(bundle):
    selectors = None
    if bundle["targets_file"]:
        selectors = {line.partition("#")[0].strip().lower()
                     for line in Path(bundle["targets_file"]).read_text().splitlines()}
    selected = []
    for row in read_csv(bundle["manifest"]):
        if bundle["peptide_type"] not in ("all", row["peptide_type"]):
            continue
        if bundle["only_merlin_recompute"] and row["merlin_compute_required"].strip().lower() != "true":
            continue
        if selectors is None or row["target_id"].lower() in selectors or row["pdb_id"].lower() in selectors:
            selected.append(row)
    for field in ("target_id", "pdb_id"):
        if len({r[field].lower() for r in selected}) != len(selected):
            raise ValueError(f"Selected manifest targets must have distinct {field} values")
    return selected


def receptor_chains(row):
    chains = [chain.strip() for chain in row["receptor_chains"].split(";")]
    if "Z" in chains:
        raise ValueError(f"{row['target_id']}: reference peptide chain Z collides with a receptor chain")
    if "" in chains or len(set(chains)) != len(chains) or row["peptide_chain"] in chains:
        raise ValueError(f"{row['target_id']}: expected distinct receptor and peptide chains")
    return chains


def observed_backbone(residue):
    if residue.name not in STANDARD_AA3_TO_AA1:
        return False
    atoms = heavy_atoms(residue)
    return all(name in atoms and atoms[name].occ > 0 for name in BACKBONE)


def load_target(row, cif, chains, directory):
    model = read_structure(cif)[0]
    full = [(chain, residue) for chain in chains for residue in model[chain] if observed_backbone(residue)]
    peptide = residues(model[row["peptide_chain"]])
    if not full or not peptide:
        raise ValueError(f"{row['target_id']}: no complete receptor or peptide backbone in {cif}")
    distances = nearest_distances(peptide, [r for _, r in full])
    cyclic_json, closed = None, False
    if row["peptide_type"] == "cyclic":
        if row["cyclic_json_relpath"]:
            cyclic_json = directory / row["cyclic_json_relpath"]
            cyclization = json.loads(cyclic_json.read_text())["cyclic_peptide"]["cyclization_type"]
        else:
            cyclization = row["cyclization_type"] or ("BB" if row["backbone_cyclic"].lower() == "true" else "")
        closed = "BB" in cyclization.split("+")
    sources = {"target_id": row["target_id"], "peptide_type": row["peptide_type"], "receptor_chains": chains,
               "source_cif": str(cif), "source_cyclic_json": str(cyclic_json) if cyclic_json else None,
               "source_peptide_chain": row["peptide_chain"], "peptide_chain": "Z"}
    return NativeComplex(row, full, peptide, distances, closed, sources)


def prepare_hotspots(*, settings):
    config = bundle_settings(settings, Path.cwd())
    bundle = config["bundle"]
    directory = Path(bundle["manifest"]).parent
    selected = selected_targets(bundle)
    inputs = Path(config["inputs_dir"]).resolve()
    inputs.mkdir(parents=True, exist_ok=True)
    mapping = inputs / "hotspots_mapping.csv"
    record = inputs / "preparation.yaml"
    definition = {key: config[key] for key in ("crop", *INPUT_DEFAULTS)}
    definition.update(bundle=bundle, target_ids=[row["target_id"] for row in selected])
    source_fields = ("pdb_id", "group_id", "peptide_type", "receptor_chains", "peptide_chain",
                     "uncropped_cif_relpath", "cyclic_json_relpath", "cyclization_type", "backbone_cyclic")
    definition["sources"] = {row["target_id"]: {key: row[key] for key in source_fields} for row in selected}
    # Different model runs can prepare the same inputs_dir at the same time.
    with record.open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        lock.seek(0)
        saved = yaml.safe_load(lock)
        complete = mapping.is_file()
        if (saved is not None or complete) and saved != definition:
            raise ValueError("Shared input preparation differs from config; use a new inputs_dir")
        if complete:
            for name in ("residue_mapping.csv", "native_windows.csv"):
                if not (inputs / name).is_file():
                    raise FileNotFoundError(inputs / name)
            return mapping
        sasa_jobs = [(directory / row["uncropped_cif_relpath"], receptor_chains(row), config) for row in selected]
        complexes = (load_target(row, path, chains, directory)
                     for row, (path, chains, _) in zip(selected, sasa_jobs))
        config.setdefault("models", [config["model"]] if config.get("model") else [])
        config.setdefault("samples_per_hotspot", 0)
        write_yaml(record, definition)
        pending = write_prepared_inputs(mapping.with_suffix(".csv.tmp"), config, complexes, sasa_jobs)
        pending.replace(mapping)
    return mapping


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--inputs-dir", type=Path, required=True)
    parser.add_argument("--peptide-type", choices=("linear", "cyclic", "all"), required=True)
    parser.add_argument("--targets-file", type=Path)
    parser.add_argument("--only-merlin-recompute", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print(prepare_hotspots(settings={
        "inputs_dir": args.inputs_dir, "workers": args.workers,
        "bundle": {"manifest": args.manifest, "peptide_type": args.peptide_type,
                   "targets_file": args.targets_file, "only_merlin_recompute": args.only_merlin_recompute},
    }))
