"""Shared intrinsic backbone measurements for complete 5mer sample pools."""

from copy import deepcopy
from datetime import datetime
from itertools import combinations
import json
from numbers import Real
from pathlib import Path
import sys
from zoneinfo import ZoneInfo

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
BENCHMARK = ROOT / "benchmark/bbscreening_benchmark/scripts/benchmark_model"
STITCH = ROOT / "engine/src"
sys.path[:0] = [str(BENCHMARK), str(STITCH)]

import analysis
import benchmark_common as common
from compact_rmsd import _reference
from fragment_stitch_v3.common import write_json, write_rows as write_table
from fragment_stitch_v3.geometry import angular_difference


def timestamp():
    return datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(timespec="seconds")


# Frozen v3.2 intrinsic 5-mer backbone geometry checks (decoupled from retired fragment_stitch_v3.stitch.geometry).
THRESHOLDS = {
    "N_CA_A": [1.35, 1.55],
    "CA_C_A": [1.40, 1.65],
    "C_O_A": [1.15, 1.35],
    "C_N_A": [1.20, 1.45],
    "CA_CA_trans_A": [3.50, 4.10],
    "CA_CA_cis_A": [2.70, 3.40],
    "CA_C_N_deg": [105.0, 130.0],
    "C_N_CA_deg": [110.0, 135.0],
    "omega_max_deviation_deg": 30.0,
    "carbonyl_max_deviation_deg": 35.0,
    "adjacent_min_A": 1.65,
    "nonadjacent_min_A": 1.80,
}

GEOMETRY_SETTINGS = {
    "backbone_atom_order": ["N", "CA", "C", "O"],
    "junction": {
        "c_n_A": THRESHOLDS["C_N_A"],
        "ca_trans_A": THRESHOLDS["CA_CA_trans_A"],
        "ca_cis_A": THRESHOLDS["CA_CA_cis_A"],
        "alpha_degrees": THRESHOLDS["CA_C_N_deg"],
        "beta_degrees": THRESHOLDS["C_N_CA_deg"],
        "omega_cis_center_degrees": 0.0,
        "omega_trans_center_degrees": 180.0,
        "omega_max_deviation_degrees": THRESHOLDS["omega_max_deviation_deg"],
        "tau_c_center_degrees": 180.0,
        "tau_c_max_deviation_degrees": THRESHOLDS["carbonyl_max_deviation_deg"],
    },
    "intraresidue_bonds_A": {"n_ca": THRESHOLDS["N_CA_A"], "ca_c": THRESHOLDS["CA_C_A"], "c_o": THRESHOLDS["C_O_A"]},
    "adjacent_nonbonded_min_A": THRESHOLDS["adjacent_min_A"],
    "nonadjacent_min_A": THRESHOLDS["nonadjacent_min_A"],
    "receptor_min_A": 1.8,
    "backbone_vdw_fraction": None,
    "receptor_contact_cutoff_A": 5.0,
    "endpoint_radius_A": THRESHOLDS["C_N_A"][1],
    "cost": {
        "r_center_A": 1.33, "r_scale_A": 0.125,
        "alpha_center_degrees": 117.5, "alpha_scale_degrees": 12.5,
        "beta_center_degrees": 122.5, "beta_scale_degrees": 12.5,
        "omega_scale_degrees": 30.0, "tau_c_scale_degrees": 35.0,
    },
}


def _angles(first, center, last):
    one = first - center
    two = last - center
    denominator = np.linalg.norm(one, axis=1) * np.linalg.norm(two, axis=1)
    values = np.full(len(first), np.nan, dtype=np.float64)
    valid = denominator != 0
    cosine = np.sum(one[valid] * two[valid], axis=1) / denominator[valid]
    values[valid] = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return values


def _dihedrals(first, second, third, fourth):
    first_bond = second - first
    middle_bond = third - second
    last_bond = fourth - third
    first_normal = np.cross(first_bond, middle_bond)
    last_normal = np.cross(middle_bond, last_bond)
    first_norm = np.linalg.norm(first_normal, axis=1)
    last_norm = np.linalg.norm(last_normal, axis=1)
    middle_norm = np.linalg.norm(middle_bond, axis=1)
    valid = (first_norm != 0) & (last_norm != 0) & (middle_norm != 0)
    values = np.full(len(first), np.nan, dtype=np.float64)
    first_unit = first_normal[valid] / first_norm[valid, None]
    last_unit = last_normal[valid] / last_norm[valid, None]
    middle_unit = middle_bond[valid] / middle_norm[valid, None]
    values[valid] = np.degrees(np.arctan2(
        np.sum(np.cross(first_unit, last_unit) * middle_unit, axis=1),
        np.sum(first_unit * last_unit, axis=1),
    ))
    return values


def resolve_geometry_settings(overrides=None):
    settings = deepcopy(GEOMETRY_SETTINGS)
    for name, value in (overrides or {}).items():
        if isinstance(value, dict) and isinstance(settings.get(name), dict):
            settings[name].update(deepcopy(value))
        else:
            settings[name] = deepcopy(value)
    fraction = settings["backbone_vdw_fraction"]
    if fraction is not None:
        if isinstance(fraction, (bool, np.bool_)) or not isinstance(fraction, Real) or not np.isfinite(fraction) or fraction <= 0:
            raise ValueError("backbone_vdw_fraction must be a positive finite float or None")
        settings["backbone_vdw_fraction"] = float(fraction)
    settings["endpoint_radius_A"] = float(settings["junction"]["c_n_A"][1])
    return settings


def junction_geometry(left, right, settings=None, *, require_trans=False):
    settings = resolve_geometry_settings(settings)
    limits, cost_settings = settings["junction"], settings["cost"]
    left, right = np.broadcast_arrays(np.asarray(left, dtype=float), np.asarray(right, dtype=float))
    if left.ndim < 2 or left.shape[-2:] != (4, 3):
        raise ValueError("Junction residues must have shape (..., 4, 3)")
    shape = left.shape[:-2]
    left = left.reshape(-1, 4, 3)
    right = right.reshape(-1, 4, 3)
    r = np.linalg.norm(left[:, 2] - right[:, 0], axis=1)
    ca = np.linalg.norm(left[:, 1] - right[:, 1], axis=1)
    alpha = _angles(left[:, 1], left[:, 2], right[:, 0])
    beta = _angles(left[:, 2], right[:, 0], right[:, 1])
    omega = _dihedrals(left[:, 1], left[:, 2], right[:, 0], right[:, 1])
    tau_c = _dihedrals(left[:, 1], left[:, 2], right[:, 0], left[:, 3])
    cis_deviation = np.abs(angular_difference(omega, limits["omega_cis_center_degrees"]))
    trans_deviation = np.abs(angular_difference(omega, limits["omega_trans_center_degrees"]))
    tau_deviation = np.abs(angular_difference(tau_c, limits["tau_c_center_degrees"]))
    finite = (
        np.isfinite(left).all(axis=(1, 2))
        & np.isfinite(right).all(axis=(1, 2))
        & np.isfinite(np.column_stack((r, ca, alpha, beta, omega, tau_c))).all(axis=1)
    )
    cis_omega_pass = cis_deviation <= limits["omega_max_deviation_degrees"]
    trans_omega_pass = trans_deviation <= limits["omega_max_deviation_degrees"]
    cis_ca_pass = (ca >= limits["ca_cis_A"][0]) & (ca <= limits["ca_cis_A"][1])
    trans_ca_pass = (ca >= limits["ca_trans_A"][0]) & (ca <= limits["ca_trans_A"][1])
    r_pass = (r >= limits["c_n_A"][0]) & (r <= limits["c_n_A"][1])
    alpha_pass = (alpha >= limits["alpha_degrees"][0]) & (alpha <= limits["alpha_degrees"][1])
    beta_pass = (beta >= limits["beta_degrees"][0]) & (beta <= limits["beta_degrees"][1])
    tau_c_pass = tau_deviation <= limits["tau_c_max_deviation_degrees"]
    trans = np.broadcast_to(np.asarray(require_trans, dtype=bool), shape).reshape(-1)
    conformation_pass = (cis_omega_pass & cis_ca_pass & ~trans) | (trans_omega_pass & trans_ca_pass)
    accepted = finite & r_pass & alpha_pass & beta_pass & tau_c_pass & conformation_pass
    omega_cost = np.minimum(cis_deviation, trans_deviation)
    unbounded_cost = (
        ((r - cost_settings["r_center_A"]) / cost_settings["r_scale_A"]) ** 2
        + ((alpha - cost_settings["alpha_center_degrees"]) / cost_settings["alpha_scale_degrees"]) ** 2
        + ((beta - cost_settings["beta_center_degrees"]) / cost_settings["beta_scale_degrees"]) ** 2
        + (omega_cost / cost_settings["omega_scale_degrees"]) ** 2
        + (tau_deviation / cost_settings["tau_c_scale_degrees"]) ** 2
    )
    cost = np.ones(len(left), dtype=float)
    cost[finite] = 1.0 - 1.0 / (1.0 + unbounded_cost[finite])
    values = {
        "finite": finite, "r": r, "ca": ca, "alpha": alpha, "beta": beta,
        "omega": omega, "tau_c": tau_c, "cis": cis_omega_pass,
        "pass": accepted, "cost": cost, "r_pass": r_pass,
        "alpha_pass": alpha_pass, "beta_pass": beta_pass, "tau_c_pass": tau_c_pass,
        "cis_omega_pass": cis_omega_pass, "trans_omega_pass": trans_omega_pass,
        "cis_ca_pass": cis_ca_pass, "trans_ca_pass": trans_ca_pass,
        "conformation_pass": conformation_pass,
    }
    return {name: value.reshape(shape) for name, value in values.items()}


def residue_validity(coords, settings=None):
    settings = resolve_geometry_settings(settings)
    coords = np.asarray(coords, dtype=float)
    if coords.ndim < 2 or coords.shape[-2:] != (4, 3):
        raise ValueError("Residue coordinates must have shape (..., 4, 3)")
    limits = settings["intraresidue_bonds_A"]
    bounds = np.asarray([limits[name] for name in ("n_ca", "ca_c", "c_o")])
    lengths = np.linalg.norm(np.diff(coords, axis=-2), axis=-1)
    return (
        np.isfinite(coords).all(axis=(-2, -1))
        & (lengths >= bounds[:, 0]).all(axis=-1)
        & (lengths <= bounds[:, 1]).all(axis=-1)
    )


def adjacent_validity(left, right, settings=None):
    settings = resolve_geometry_settings(settings)
    left, right = np.broadcast_arrays(np.asarray(left, dtype=float), np.asarray(right, dtype=float))
    if left.ndim < 2 or left.shape[-2:] != (4, 3):
        raise ValueError("Adjacent residues must have shape (..., 4, 3)")
    distances = np.linalg.norm(left[..., :, None, :] - right[..., None, :, :], axis=-1)
    distances[..., 2, 0] = np.inf
    return (
        np.isfinite(left).all(axis=(-2, -1))
        & np.isfinite(right).all(axis=(-2, -1))
        & (distances >= settings["adjacent_nonbonded_min_A"]).all(axis=(-2, -1))
    )


def validate_backbone(coords, receptor_tree=None, cyclic=False, settings=None, *, trans_junction_indices=()):
    coords = np.asarray(coords)
    if coords.ndim != 3 or coords.shape[1:] != (4, 3) or len(coords) == 0:
        return False, "invalid_backbone_shape"
    coords = np.asarray(coords, dtype=float)
    if not np.isfinite(coords).all():
        return False, "nonfinite_backbone"
    settings = resolve_geometry_settings(settings)
    if not residue_validity(coords, settings).all():
        return False, "invalid_residue_bonds"
    left = coords if cyclic else coords[:-1]
    right = np.roll(coords, -1, axis=0) if cyclic else coords[1:]
    trans_junctions = list(trans_junction_indices)
    require_trans = np.zeros(len(left), dtype=bool)
    require_trans[trans_junctions] = True
    if not junction_geometry(left, right, settings, require_trans=require_trans)["pass"].all():
        return False, "invalid_peptide_junction"
    if not adjacent_validity(left, right, settings).all():
        return False, "adjacent_backbone_clash"
    for first in range(len(coords)):
        for second in range(first + 2, len(coords)):
            if cyclic and first == 0 and second == len(coords) - 1:
                continue
            distances = np.linalg.norm(coords[first, :, None] - coords[second, None, :], axis=-1)
            if np.any(distances < settings["nonadjacent_min_A"]):
                return False, "nonadjacent_backbone_clash"
    if receptor_tree is not None:
        distances = receptor_tree.query(coords.reshape(-1, 3))[0]
        if np.any(distances < settings["receptor_min_A"]):
            return False, "receptor_backbone_clash"
    return True, "pass"


def receptor_contact_count(coords, receptor_tree, receptor_residue_ids, cutoff=None, settings=None):
    if cutoff is None:
        cutoff = resolve_geometry_settings(settings)["receptor_contact_cutoff_A"]
    ids = np.asarray(receptor_residue_ids)
    if len(ids) != receptor_tree.n:
        raise ValueError("Receptor residue identities must match the tree's atom count")
    neighbors = receptor_tree.query_ball_point(np.asarray(coords, dtype=float).reshape(-1, 3), cutoff)
    indices = {index for group in neighbors for index in group}
    return len({ids[index] for index in indices})


def write_rows(path, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(key for row in rows for key in row))
    write_table(path, rows, fields)


def load_sources(path):
    with np.load(path, allow_pickle=False) as saved:
        metadata = json.loads(str(saved["metadata_json"]))
        assert metadata["complete_budget"] and metadata["generated_length"] == 5
        assert metadata["settings"]["samples_per_hotspot"] == 100
        np.testing.assert_array_equal(saved["sample_index"], np.arange(100))
        rows = {row["hotspot_id"]: row for row in metadata["task_rows"]}
        sources = {str(hotspot): {"row": rows[str(hotspot)], "paths": saved["generated_path"][index].tolist(),
                                  "status": saved["status"][index].tolist(), "cache": str(path)}
                   for index, hotspot in enumerate(saved["hotspot_id"])}
    return metadata, sources


def geometry_metrics(coordinates):
    """Measure the five retained residues and four original peptide bonds."""
    finite = np.isfinite(coordinates).all(axis=(1, 2, 3))
    internal = np.linalg.norm(np.diff(coordinates, axis=2), axis=-1)
    internal_pass = residue_validity(coordinates)
    original_bonds = junction_geometry(coordinates[:, :-1], coordinates[:, 1:])
    adjacent_pass = adjacent_validity(coordinates[:, :-1], coordinates[:, 1:]).all(axis=1)
    nonadjacent_min = np.full(len(coordinates), np.inf)
    for first, second in combinations(range(5), 2):
        if second == first + 1:
            continue
        distances = np.linalg.norm(coordinates[:, first, :, None] - coordinates[:, second, None, :], axis=-1)
        nonadjacent_min = np.minimum(nonadjacent_min, distances.min(axis=(1, 2)))
    flags = {
        "finite": finite,
        "intraresidue_bonds_pass": finite & internal_pass.all(axis=1),
        "native_peptide_cn_pass": finite & original_bonds["r_pass"].all(axis=1),
        "native_peptide_geometry_pass": finite & original_bonds["pass"].all(axis=1),
        "self_sterics_pass": finite & adjacent_pass & (nonadjacent_min >= GEOMETRY_SETTINGS["nonadjacent_min_A"]),
    }
    flags["full_backbone_pass"] = (flags["intraresidue_bonds_pass"] & flags["native_peptide_geometry_pass"]
                                    & flags["self_sterics_pass"])
    metrics = {"n_ca_A": internal[:, :, 0], "ca_c_A": internal[:, :, 1], "c_o_A": internal[:, :, 2],
               "c_n_A": original_bonds["r"], "ca_ca_A": original_bonds["ca"],
               "alpha_degrees": original_bonds["alpha"], "beta_degrees": original_bonds["beta"],
               "omega_degrees": original_bonds["omega"], "tau_c_degrees": original_bonds["tau_c"],
               "minimum_nonadjacent_A": nonadjacent_min}
    checks = set(range(min(3, len(coordinates))))
    for flag in flags.values():
        checks.update(np.flatnonzero(flag)[:1].tolist())
        checks.update(np.flatnonzero(~flag)[:1].tolist())
    for index in checks:
        assert bool(flags["full_backbone_pass"][index]) == validate_backbone(coordinates[index])[0]
    return metrics, flags


def measure_target(job, *, allow_unknown=False):
    dataset, condition, target, sources, destination = job
    coordinates, identities, errors = [], [], []
    references, mappings = {}, {}
    for hotspot, source in sorted(sources.items()):
        row = source["row"]
        reference_key = tuple(str(row.get(key, "")) for key in
                              ("reference_npz", "pdb_path", "receptor_chain", "peptide_chain", "retained_ranges"))
        if reference_key not in references:
            references[reference_key] = _reference(row, 5.0)[0]
        mapping_path = row.get("model_residue_mapping")
        if mapping_path and mapping_path not in mappings:
            mappings[mapping_path] = common.read_csv(mapping_path)
        for sample, path in enumerate(source["paths"]):
            try:
                backbone, _, _ = analysis.sample_backbone(path, row, references[reference_key], peptide_length=5,
                                                          mapping=mappings.get(mapping_path), allow_unknown=allow_unknown)
            except (OSError, ValueError, RuntimeError, IndexError) as error:
                backbone = np.full((5, 4, 3), np.nan)
                errors.append({"hotspot": hotspot, "sample": sample, "path": path, "error": str(error)})
            coordinates.append(backbone)
            identities.append((hotspot, sample, path))
    coordinates = np.asarray(coordinates)
    metrics, flags = geometry_metrics(coordinates)
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(destination, **metrics, **flags,
                        hotspot_id=np.asarray([item[0] for item in identities]),
                        sample_index=np.asarray([item[1] for item in identities]),
                        generated_path=np.asarray([item[2] for item in identities]))
    summary = {"dataset": dataset, "condition": condition, "target": target, "hotspots": len(sources),
               "samples": len(coordinates), "read_errors": len(errors), "metrics_path": str(destination)}
    summary.update({name: int(values.sum()) for name, values in flags.items()})
    return summary, errors


