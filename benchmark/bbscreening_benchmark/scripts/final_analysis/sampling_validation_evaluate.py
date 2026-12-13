"""Evaluate raw RFD4 five-mers, mapped receptors, and native-interface recall."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import importlib.util
from itertools import combinations, repeat
import json
from pathlib import Path
import re

import numpy as np
import yaml
from rdkit import Chem


HERE = Path(__file__).resolve().parent
STEREOCHEMISTRY = Path("/home/junjiechen/install/RFdiffusion2/openfold/resources/stereo_chemical_props.txt")
spec = importlib.util.spec_from_file_location(
    "rfd4_intrinsic_geometry", HERE / "geometry_quality.py")
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)
common = geometry.common
analysis = geometry.analysis
from compact_rmsd import _reference, reference_windows, whole_window_rmsds
from reference import residues


def read_manifest(path):
    path = Path(path)
    data = common.read_csv(path) if path.suffix == ".csv" else json.loads(path.read_text())
    jobs = data["jobs"] if isinstance(data, dict) else data
    if not jobs:
        raise ValueError("Manifest must contain at least one job")
    identities = set()
    for job in jobs:
        for name in ("condition", "target", "hotspot", "task_yaml", "raw_dir", "k", "sigma", "steps", "samples"):
            if name not in job or job[name] == "":
                raise ValueError(f"Missing manifest field: {name}")
        for name in ("steps", "samples"):
            if float(job[name]) != int(job[name]):
                raise ValueError(f"{name} must be an integer")
            job[name] = int(job[name])
            if job[name] < 1:
                raise ValueError(f"{name} must be positive")
        for name in ("k", "sigma"):
            job[name] = float(job[name])
            if not np.isfinite(job[name]) or job[name] < 0:
                raise ValueError(f"{name} must be finite and nonnegative")
        for name in ("condition", "target", "hotspot"):
            if Path(job[name]).name != job[name] or job[name] in (".", ".."):
                raise ValueError(f"{name} must be a single path component")
        identity = tuple(job[name] for name in ("condition", "target", "hotspot"))
        if identity in identities:
            raise ValueError(f"Duplicate job: {identity}")
        identities.add(identity)
        for name in ("task_yaml", "raw_dir"):
            job[name] = str((path.parent / job[name]).resolve())
        if "generated_paths" in job:
            if not isinstance(job["generated_paths"], list):
                raise ValueError("generated_paths must be an indexed list")
            job["generated_paths"] = [str((path.parent / value).resolve()) if value else ""
                                      for value in job["generated_paths"]]
    return jobs


def sample_slots(job, task):
    if "generated_paths" in job:
        paths = job["generated_paths"]
        if len(paths) != job["samples"]:
            raise ValueError("generated_paths must contain one slot per declared sample")
        return {index: Path(path) for index, path in enumerate(paths) if path}
    expression = re.compile(job.get("sample_regex", task["sample_regex"]))
    slots = {}
    for path in sorted(Path(job["raw_dir"]).rglob("*_generated.cif*")):
        match = expression.fullmatch(path.name)
        if match is None:
            continue
        index = int(match[1]) - int(task.get("sample_offset", 0))
        if not 0 <= index < job["samples"] or index in slots:
            raise ValueError(f"Duplicate or out-of-budget sample: {path}")
        slots[index] = path
    return slots


def mapped_reference(row, mapping, native):
    if row.get("reference_json"):
        model = common.read_structure(row["receptor_cif"])[0]
        prepared = {(chain.name, residue.seqid.num): residue for chain in model for residue in residues(chain)}
        original = {int(item["source_index"]) - 1:
                    (item["source_chain"], prepared[(item["input_chain"], int(item["input_residue"]))])
                    for item in common.read_csv(row["residue_mapping"])}
    else:
        model = common.read_structure(row["pdb_path"])[0]
        original = [(row["receptor_chain"], residue)
                    for residue in common.backbone_residues(model[row["receptor_chain"]])]
    indices = [int(item["source_index"]) - 1 for item in mapping]
    retained = [original[index] for index in indices]
    np.testing.assert_allclose(common.backbone([r for _, r in retained]), native, atol=0.02, rtol=0)
    # Reference C-N distance separates actual chain breaks from retained neighbors.
    edges = np.asarray([b == a + 1 and retained[i][0] == retained[i + 1][0]
                        and np.linalg.norm(native[i, 2] - native[i + 1, 0]) < 2.0
                        for i, (a, b) in enumerate(zip(indices, indices[1:]))], dtype=bool)
    return [r for _, r in retained], edges


def output_residues(path, row, mapping):
    model = common.read_structure(path)[0]
    entries = [((chain.name, residue.seqid.num, str(residue.seqid.icode).strip()), residue)
               for chain in model for residue in common.backbone_residues(chain)]
    output = dict(entries)
    if len(output) != len(entries):
        raise ValueError("Duplicate output residue identifiers")
    keys = [(item["output_chain"], int(item["output_residue"]), item["output_insertion_code"])
            for item in mapping]
    receptor = [output[key] for key in keys]
    if "".join(common.STANDARD_AA3_TO_AA1[r.name] for r in receptor) != row["receptor_sequence"]:
        raise ValueError("Mapped receptor sequence differs from the reference")
    retained = set(keys)
    peptide = [(key, residue) for key, residue in entries if key not in retained]
    if len(peptide) != 5 or len({key[0] for key, _ in peptide}) != 1:
        raise ValueError("Expected one generated five-residue peptide chain")
    return receptor, [residue for _, residue in peptide]


@lru_cache(maxsize=20)
def residue_topology(name):
    """Use RDKit's standard amino-acid templates, preserving PDB atom names."""
    molecule = Chem.MolFromSequence(common.STANDARD_AA3_TO_AA1[name])
    names = {atom.GetIdx(): atom.GetPDBResidueInfo().GetName().strip() for atom in molecule.GetAtoms()}
    bonds = [(names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]) for b in molecule.GetBonds()]
    angles = [(names[a.GetIdx()], names[center.GetIdx()], names[b.GetIdx()])
              for center in molecule.GetAtoms() for a, b in combinations(center.GetNeighbors(), 2)]
    return bonds, angles


def atom_coordinates(residue):
    return {name: np.asarray(list(atom.pos)) for name, atom in common.heavy_atoms(residue).items()}


def angle(coordinates):
    a, b, c = coordinates
    left, right = a - b, c - b
    denominator = np.linalg.norm(left) * np.linalg.norm(right)
    return float(np.degrees(np.arccos(np.clip(np.dot(left, right) / denominator, -1, 1)))) if denominator else np.nan


@lru_cache(maxsize=4)
def canonical_restraints(path=STEREOCHEMISTRY):
    """Read the local OpenFold bond-length and angle means and standard deviations."""
    result, kind = {}, None
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] in ("Bond", "Angle"):
            kind = fields[0].lower()
        elif fields[0] == "-":
            kind = None
        elif kind:
            names, residue, mean, std = fields
            names, mean, std = names.split("-"), float(mean), float(std)
            if len(names) != (2 if kind == "bond" else 3) or not np.isfinite([mean, std]).all() or std <= 0:
                raise ValueError(f"Invalid canonical restraint: {line}")
            result.setdefault(residue, {"bond": [], "angle": []})[kind].append((names, mean, std))
    return result


def canonical_metrics(generated, reference=None, restraints=None):
    """Report new lenient |z| > 6 diagnostics independently of existing pass flags."""
    restraints = canonical_restraints() if restraints is None else restraints
    output = {}
    for kind in ("bond", "angle"):
        values, zscores, reference_zscores, backbone, labels = [], [], [], [], []
        for index, residue in enumerate(generated):
            atoms = atom_coordinates(residue)
            native = atom_coordinates(reference[index]) if reference is not None else {}
            for names, mean, std in restraints[residue.name][kind]:
                measure = (lambda coords: float(np.linalg.norm(coords[0] - coords[1]))) if kind == "bond" else angle
                value = measure([atoms[name] for name in names]) if all(name in atoms for name in names) else np.nan
                native_value = measure([native[name] for name in names]) if all(name in native for name in names) else np.nan
                values.append(value)
                zscores.append((value - mean) / std)
                reference_zscores.append((native_value - mean) / std)
                backbone.append(all(name in common.BACKBONE for name in names))
                labels.append(f"{index + 1}:{residue.name}:{'-'.join(names)}")
        z, ref_z, bb = np.asarray(zscores), np.asarray(reference_zscores), np.asarray(backbone, dtype=bool)
        prefix = "canonical_" + kind
        output.update({prefix + "_value": np.asarray(values), prefix + "_z": z,
                       prefix + "_reference_z": ref_z, prefix + "_backbone": bb,
                       prefix + "_label": np.asarray(labels)})
        for scope, mask in (("", np.ones(len(z), dtype=bool)), ("backbone_", bb), ("sidechain_", ~bb)):
            generated_z, native_z = z[mask], ref_z[mask]
            finite, native_finite = np.isfinite(generated_z), np.isfinite(native_z)
            outliers, native_outliers = np.abs(generated_z) > 6, np.abs(native_z) > 6
            name = "canonical_" + scope + kind
            output.update({name + "_count": int(finite.sum()), name + "_missing_count": int((~finite).sum()),
                           name + "_6sigma_outliers": int((finite & outliers).sum()),
                           name + "_6sigma_outlier_fraction": float(outliers[finite].mean()) if finite.any() else "",
                           name + "_max_abs_z": maximum(generated_z, absolute=True)})
            if reference is not None:
                output.update({name + "_reference_count": int(native_finite.sum()),
                               name + "_reference_6sigma_outliers": int((native_finite & native_outliers).sum()),
                               name + "_matched_reference_count": int((finite & native_finite).sum()),
                               name + "_new_6sigma_outliers": int((finite & native_finite & outliers & ~native_outliers).sum())})
    return output


def covalent_metrics(generated, reference=None):
    """Measure canonical sidechain bonds/angles without imposing new pass cutoffs."""
    values = {"bond_A": [], "angle_degrees": [], "bond_delta_A": [], "angle_delta_degrees": []}
    labels = {"bond": [], "angle": []}
    missing = 0
    for index, residue in enumerate(generated):
        xyz = atom_coordinates(residue)
        ref = atom_coordinates(reference[index]) if reference is not None else None
        for kind, entries in zip(("bond", "angle"), residue_topology(residue.name)):
            for names in entries:
                if all(name in common.BACKBONE for name in names) or "OXT" in names:
                    continue
                if not all(name in xyz for name in names):
                    missing += 1
                    continue
                measure = (lambda points: float(np.linalg.norm(points[0] - points[1]))) if kind == "bond" else angle
                unit = "A" if kind == "bond" else "degrees"
                value = measure([xyz[name] for name in names])
                values[f"{kind}_{unit}"].append(value)
                labels[kind].append(f"{index + 1}:{residue.name}:{'-'.join(names)}")
                baseline = measure([ref[name] for name in names]) if ref is not None and all(name in ref for name in names) else np.nan
                values[f"{kind}_delta_{unit}"].append(value - baseline)
    return {**{name: np.asarray(value) for name, value in values.items()},
            **{name + "_label": np.asarray(value) for name, value in labels.items()},
            "missing_terms": missing}


def receptor_metrics(generated, reference, native, edges):
    xyz = common.backbone(generated)
    aligned, rmsd = analysis.align_peptide(xyz, native, xyz)
    atom_error = np.linalg.norm(aligned - native, axis=-1)
    intra = np.linalg.norm(np.diff(xyz, axis=1), axis=-1)
    ref_intra = np.linalg.norm(np.diff(native, axis=1), axis=-1)
    junction = geometry.junction_geometry(xyz[:-1][edges], xyz[1:][edges])
    ref_junction = geometry.junction_geometry(native[:-1][edges], native[1:][edges])
    intra_pass = (intra >= [1.35, 1.40, 1.15]) & (intra <= [1.55, 1.65, 1.35])
    ref_intra_pass = (ref_intra >= [1.35, 1.40, 1.15]) & (ref_intra <= [1.55, 1.65, 1.35])
    bond_pass = np.concatenate((intra_pass.ravel(), junction["r_pass"]))
    ref_bond_pass = np.concatenate((ref_intra_pass.ravel(), ref_junction["r_pass"]))
    components = ("alpha_pass", "beta_pass", "tau_c_pass", "conformation_pass")
    angle_pass = np.concatenate([junction[name] for name in components])
    ref_angle_pass = np.concatenate([ref_junction[name] for name in components])
    new_bond_violations = int((~bond_pass & ref_bond_pass).sum())
    new_angle_violations = int((~angle_pass & ref_angle_pass).sum())
    bond_delta = np.concatenate(((intra - ref_intra).ravel(), junction["r"] - ref_junction["r"]))
    result = {"backbone_rmsd_A": rmsd, "residue_rmsd_A": np.sqrt(np.mean(atom_error ** 2, axis=-1)),
              "atom_error_A": atom_error, "intra_bond_A": intra, "intra_bond_delta_A": intra - ref_intra,
              "intra_bonds_pass": bool(intra_pass.all()),
              "peptide_cn_pass": bool(junction["r_pass"].all()),
              "peptide_geometry_pass": bool(junction["pass"].all()),
              "connected_pairs": int(edges.sum()), "bond_count": len(bond_pass),
              "bond_violations": int((~bond_pass).sum()), "bond_violation_fraction": float((~bond_pass).mean()),
              "reference_bond_violations": int((~ref_bond_pass).sum()),
              "reference_angle_component_violations": int((~ref_angle_pass).sum()),
              "new_bond_violations": new_bond_violations, "new_angle_component_violations": new_angle_violations,
              "bond_deviation_ge_0_3_A": int((np.abs(bond_delta) >= 0.3).sum()),
              "max_abs_bond_delta_A": maximum(bond_delta, absolute=True),
              "absolute_backbone_pass": bool(bond_pass.all() and angle_pass.all()),
              "no_new_backbone_violations_pass": new_bond_violations == new_angle_violations == 0}
    for name in ("r", "ca", "alpha", "beta", "omega", "tau_c"):
        result[name] = junction[name]
        delta = junction[name] - ref_junction[name]
        result[name + "_delta"] = (delta + 180) % 360 - 180 if name in ("omega", "tau_c") else delta
    result["intra_angle_degrees"] = np.asarray([[angle(coords[[0, 1, 2]]), angle(coords[[1, 2, 3]])] for coords in xyz])
    ref_angles = np.asarray([[angle(coords[[0, 1, 2]]), angle(coords[[1, 2, 3]])] for coords in native])
    result["intra_angle_delta_degrees"] = result["intra_angle_degrees"] - ref_angles
    moving, fixed, groups = [], [], []
    missing = 0
    for index, (generated_residue, reference_residue) in enumerate(zip(generated, reference)):
        atoms, reference_atoms = atom_coordinates(generated_residue), atom_coordinates(reference_residue)
        missing += len(set(reference_atoms) - set(atoms))
        for name in sorted(set(atoms) & set(reference_atoms)):
            moving.append(atoms[name])
            fixed.append(reference_atoms[name])
            groups.append(index)
    transformed, _ = analysis.align_peptide(xyz, native, np.asarray(moving))
    errors = np.linalg.norm(transformed - np.asarray(fixed), axis=-1)
    result.update(heavy_atom_rmsd_A=float(np.sqrt(np.mean(errors ** 2))),
                  heavy_atom_error_A=errors, heavy_atom_count=len(errors), missing_reference_atoms=missing,
                  heavy_atom_residue_rmsd_A=np.asarray([np.sqrt(np.mean(errors[np.asarray(groups) == i] ** 2))
                                                      for i in range(len(generated))]))
    result.update({"sidechain_" + name: value for name, value in covalent_metrics(generated, reference).items()})
    result["sidechain_bond_deviation_ge_0_3_A"] = int((np.abs(result["sidechain_bond_delta_A"]) >= 0.3).sum())
    result["sidechain_reference_bond_count"] = int(np.isfinite(result["sidechain_bond_delta_A"]).sum())
    result.update(canonical_metrics(generated, reference))
    return result


def maximum(values, absolute=False):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    return float(np.max(np.abs(values) if absolute else values)) if values.size else ""


def peptide_canonical_pass(entry):
    return (entry["status"] == "ok" and entry["peptide_full_backbone_pass"]
            and all(entry.get(f"peptide_canonical_backbone_{kind}_count") == count
                    and entry.get(f"peptide_canonical_backbone_{kind}_6sigma_outliers") == 0
                    for kind, count in (("bond", 15), ("angle", 10))))


def evaluate_job(job, output):
    task = yaml.safe_load(Path(job["task_yaml"]).read_text())
    row = task["row"]
    if row["complex_id"] != job["target"] or row["hotspot_id"] != job["hotspot"]:
        raise ValueError("Manifest identity differs from task metadata")
    mapping = common.read_csv(row["model_residue_mapping"])
    native_rec, native_pep, records, native_edges = _reference(row, 5.0)
    original, edges = mapped_reference(row, mapping, native_rec)
    windows = reference_windows(len(native_pep), native_edges, 5, records)
    slots = sample_slots(job, task)
    count = job["samples"]
    backbones = np.full((count, 5, 4, 3), np.nan)
    errors = np.full((count, len(windows["window_id"])), np.inf)
    rows, receptor_data, peptide_data = [], {}, {}
    for index in range(count):
        entry = {key: job[key] for key in ("condition", "target", "hotspot", "k", "sigma", "steps", "samples")}
        entry.update(sample=index, path=str(slots.get(index, "")), status="missing", error="")
        if index in slots:
            try:
                receptor, peptide = output_residues(slots[index], row, mapping)
                xyz, _ = analysis.align_peptide(common.backbone(receptor), native_rec, common.backbone(peptide))
                rec = receptor_metrics(receptor, original, native_rec, edges)
                side = covalent_metrics(peptide)
                side.update(canonical_metrics(peptide))
                errors[index] = whole_window_rmsds(native_pep, xyz, windows)[0]
                backbones[index] = xyz
                receptor_data[index], peptide_data[index] = rec, side
                entry.update(status="ok", sequence="".join(common.STANDARD_AA3_TO_AA1[r.name] for r in peptide),
                             receptor_backbone_rmsd_A=rec["backbone_rmsd_A"],
                             receptor_max_residue_rmsd_A=maximum(rec["residue_rmsd_A"]),
                             receptor_max_atom_error_A=maximum(rec["atom_error_A"]),
                             receptor_heavy_atom_rmsd_A=rec["heavy_atom_rmsd_A"],
                             receptor_max_heavy_atom_residue_rmsd_A=maximum(rec["heavy_atom_residue_rmsd_A"]),
                             receptor_max_heavy_atom_error_A=maximum(rec["heavy_atom_error_A"]))
                for name in ("intra_bonds_pass", "peptide_cn_pass", "peptide_geometry_pass", "connected_pairs", "sidechain_missing_terms", "heavy_atom_count", "missing_reference_atoms",
                             "bond_count", "bond_violations", "bond_violation_fraction", "reference_bond_violations", "reference_angle_component_violations",
                             "new_bond_violations", "new_angle_component_violations", "bond_deviation_ge_0_3_A", "max_abs_bond_delta_A",
                             "absolute_backbone_pass", "no_new_backbone_violations_pass", "sidechain_bond_deviation_ge_0_3_A", "sidechain_reference_bond_count"):
                    entry["receptor_" + name] = rec[name]
                for name in ("intra_bond_delta_A", "intra_angle_delta_degrees", "r_delta", "alpha_delta", "beta_delta",
                             "omega_delta", "tau_c_delta", "sidechain_bond_delta_A", "sidechain_angle_delta_degrees"):
                    entry["receptor_max_abs_" + name] = maximum(rec[name], absolute=True)
                entry["peptide_max_sidechain_bond_A"] = maximum(side["bond_A"])
                entry["peptide_missing_sidechain_terms"] = side["missing_terms"]
                for prefix, values in (("peptide", side), ("receptor", rec)):
                    entry.update({prefix + "_" + name: value for name, value in values.items()
                                  if name.startswith("canonical_") and np.isscalar(value)})
            except (OSError, ValueError, RuntimeError, IndexError, KeyError, np.linalg.LinAlgError) as error:
                backbones[index], errors[index] = np.nan, np.inf
                receptor_data.pop(index, None)
                peptide_data.pop(index, None)
                entry = {key: entry[key] for key in ("condition", "target", "hotspot", "k", "sigma", "steps", "samples", "sample", "path")}
                entry.update(status="invalid", error=f"{type(error).__name__}: {error}")
        rows.append(entry)
    with np.errstate(invalid="ignore", divide="ignore"):
        metrics, flags = geometry.geometry_metrics(backbones)
    valid_status = np.asarray([entry["status"] == "ok" for entry in rows])
    for flag in flags.values():
        flag &= valid_status
    for index, entry in enumerate(rows):
        entry.update({"peptide_" + name: bool(value[index]) for name, value in flags.items()})
        entry["peptide_canonical_pass"] = peptide_canonical_pass(entry)
        entry["usable_absolute_pass"] = bool(flags["full_backbone_pass"][index] and entry.get("receptor_absolute_backbone_pass", False))
        entry["usable_no_new_reference_violations_pass"] = bool(flags["full_backbone_pass"][index] and entry.get("receptor_no_new_backbone_violations_pass", False))
        for name, values in metrics.items():
            entry["peptide_max_" + name] = maximum(values[index])
    arrays = {**windows, **metrics, **flags, "backbone_A": backbones, "window_rmsd_A": errors,
              "sample_index": np.arange(count), "status": np.asarray([r["status"] for r in rows]),
              "generated_path": np.asarray([r["path"] for r in rows]), "error": np.asarray([r["error"] for r in rows]),
              "peptide_canonical_pass": np.asarray([r["peptide_canonical_pass"] for r in rows]),
              "usable_absolute_pass": np.asarray([r["usable_absolute_pass"] for r in rows]),
              "usable_no_new_reference_violations_pass": np.asarray([r["usable_no_new_reference_violations_pass"] for r in rows]),
              "metadata_json": np.asarray(json.dumps(dict(job=job, native_records=records, receptor_edges=edges.tolist())))}
    for group, data in (("receptor", receptor_data), ("peptide_sidechain", peptide_data)):
        for index, values in data.items():
            arrays.update({f"{group}_{index}_{name}": value for name, value in values.items()})
    destination = output / "metrics" / job["condition"] / job["target"] / f"{job['hotspot']}.npz"
    destination.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(destination, **arrays)
    return rows, windows, records, errors, flags["full_backbone_pass"]


def coverage_rows(condition, target, windows, records, errors, passing, usable=None):
    rows = []
    filters = {"raw": np.ones(len(errors), dtype=bool), "peptide_geometry": passing, **(usable or {})}
    for filter_name, mask in filters.items():
        filtered = filter_name != "raw"
        best = errors[mask].min(axis=0) if mask.any() else np.full(errors.shape[1], np.inf)
        for index, window in enumerate(windows["window_id"]):
            length = int(windows["window_length"][index])
            threshold = 1.5 if length == 1 else 2.5
            rows.append(dict(condition=condition, target=target, filter=filter_name, geometry_filtered=filtered,
                             window_id=str(window), length=length, interface_count=int(windows["interface_count"][index]),
                             native_indices=";".join(str(i + 1) for i in windows["native_indices"][index, :length]),
                             threshold_A=threshold, samples=len(errors), eligible_samples=int(mask.sum()),
                             best_rmsd_A=float(best[index]) if np.isfinite(best[index]) else "",
                             covered=bool(best[index] < threshold)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    if "runs" not in output.parts or "final" in output.parts:
        parser.error("Output must be inside runs, outside final")
    jobs = read_manifest(args.manifest)
    output.mkdir(parents=True, exist_ok=True)
    samples, groups = [], {}
    with ProcessPoolExecutor(max_workers=min(8, len(jobs))) as executor:
        for job, result in zip(jobs, executor.map(evaluate_job, jobs, repeat(output))):
            rows, windows, records, errors, passing = result
            samples.extend(rows)
            key = (job["condition"], job["target"])
            if key in groups:
                prior = groups[key]
                if records != prior[1] or not np.array_equal(windows["window_id"], prior[0]["window_id"]):
                    raise ValueError("Hotspot jobs disagree on the native reference")
                prior[2].append(errors)
                prior[3].append(passing)
            else:
                groups[key] = (windows, records, [errors], [passing])
            print(json.dumps(dict(condition=job["condition"], target=job["target"], hotspot=job["hotspot"],
                                  samples=len(rows), valid=sum(r["status"] == "ok" for r in rows), geometry_pass=int(passing.sum()))), flush=True)
    coverage, summary = [], []
    for (condition, target), (windows, records, error_arrays, pass_arrays) in groups.items():
        errors, passing = np.concatenate(error_arrays), np.concatenate(pass_arrays)
        selected = [r for r in samples if r["condition"] == condition and r["target"] == target]
        usable = {name: np.asarray([r[name + "_pass"] for r in selected])
                  for name in ("peptide_canonical", "usable_absolute", "usable_no_new_reference_violations")}
        entries = coverage_rows(condition, target, windows, records, errors, passing, usable)
        coverage.extend(entries)
        row = dict(condition=condition, target=target, hotspots=len(error_arrays), samples=len(errors),
                   valid=sum(r["status"] == "ok" for r in selected), geometry_pass=int(passing.sum()),
                   geometry_pass_pct=100 * float(passing.mean()))
        for name in ("receptor_absolute_backbone_pass", "receptor_no_new_backbone_violations_pass"):
            row[name] = sum(r.get(name, False) for r in selected)
            row[name + "_pct"] = 100 * row[name] / len(selected)
        for name in ("receptor_backbone_rmsd_A", "receptor_bond_violation_fraction",
                     "receptor_max_abs_bond_delta_A", "receptor_max_abs_sidechain_bond_delta_A"):
            values = [r[name] for r in selected if r.get(name, "") != ""]
            row[name + "_mean"] = float(np.mean(values)) if values else ""
        for name, mask in usable.items():
            row[name + "_pass"] = int(mask.sum())
            row[name + "_pass_pct"] = 100 * float(mask.mean())
        for name in ("k", "sigma", "steps"):
            values = {r[name] for r in selected}
            if len(values) != 1:
                raise ValueError(f"Condition {condition} has inconsistent {name}")
            row[name] = values.pop()
        for filter_name in ("raw", "peptide_geometry", *usable):
            for length in (1, 2, 3, 4, 5):
                subset = [r for r in entries if r["filter"] == filter_name and r["length"] == length and r["interface_count"] > 0]
                prefix = f"{filter_name}_interface_L{length}"
                row[prefix + "_covered"] = sum(r["covered"] for r in subset)
                row[prefix + "_total"] = len(subset)
                row[prefix + "_pct"] = 100 * sum(r["covered"] for r in subset) / len(subset) if subset else ""
        summary.append(row)
    conditions = []
    for condition in dict.fromkeys(row["condition"] for row in summary):
        selected = [r for r in summary if r["condition"] == condition]
        if any(len({r[key] for r in selected}) != 1 for key in ("k", "sigma", "steps")):
            raise ValueError(f"Condition {condition} has inconsistent parameters across targets")
        row = dict(condition=condition, targets=len(selected), **{key: selected[0][key] for key in ("k", "sigma", "steps")})
        for name in ("samples", "valid", "geometry_pass", "peptide_canonical_pass", "usable_absolute_pass", "usable_no_new_reference_violations_pass"):
            row[name] = sum(r[name] for r in selected)
        for name in selected[0]:
            if name.endswith(("_pct", "_mean")):
                values = [r[name] for r in selected if r[name] != ""]
                row[name + "_target_macro"] = float(np.mean(values)) if values else ""
        conditions.append(row)
    fields = list(dict.fromkeys(key for row in samples for key in row))
    common.write_csv(output / "sample_metrics.csv", samples, fields)
    common.write_csv(output / "native_coverage.csv", coverage)
    common.write_csv(output / "target_summary.csv", summary)
    common.write_csv(output / "condition_summary.csv", conditions)
    settings = dict(manifest=str(args.manifest.resolve()), jobs=jobs, backbone_geometry=geometry.GEOMETRY_SETTINGS,
                    canonical_stereochemistry_source=str(STEREOCHEMISTRY),
                    canonical_outlier_diagnostic="New descriptive |z| > 6 using residue-specific OpenFold means/std; includes N-CA-C and CA-C-O; existing pass flags unchanged",
                    peptide_canonical="Existing whole-five-mer backbone pass plus all 15 intraresidue backbone bonds and 10 intraresidue backbone angles measured, with zero |z| > 6 outliers; sidechains excluded",
                    canonical_missing_terms="Missing/nonfinite terms excluded from assessed fractions and reported separately; reference-new outliers require both terms measured",
                    generated_length=5, reference_connectivity_cn_max_A=2.0,
                    residue_recall_threshold_A=1.5, whole_window_recall_threshold_A=2.5,
                    interface_window="At least one native interface residue; interface contact cutoff 5 A",
                    geometry_filter="Whole generated five-mer passes established backbone geometry and self sterics",
                    usable_absolute="Peptide geometry pass and all receptor backbone bond/junction criteria pass",
                    usable_no_new_reference_violations="Peptide geometry pass and zero receptor violations newly failing a criterion that the same reference term passed",
                    sidechain="RDKit canonical intraresidue heavy-atom topology; descriptive lengths/angles and receptor reference differences; no pass cutoff",
                    sidechain_scope="Standard residue intraresidue bonds including backbone attachments; excludes OXT, disulfides, and other crosslinks")
    (output / "evaluation_settings.json").write_text(json.dumps(settings, indent=2) + "\n")


if __name__ == "__main__":
    main()
