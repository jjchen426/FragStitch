"""Shared intrinsic backbone measurements for complete 5mer sample pools."""

from functools import partial
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
BENCHMARK = ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
STITCH = ROOT / "method_development/rfdscreening/fragment_stitch/engine/src"
sys.path[:0] = [str(BENCHMARK), str(STITCH), str(ROOT / "src")]

import analysis
import benchmark_common as common
from compact_rmsd import _reference
from fragment_stitch_v3.stitch.geometry import GEOMETRY_SETTINGS, adjacent_validity, junction_geometry, residue_validity, validate_backbone
from afscreening.table_io import timestamp as iso_timestamp
from fragment_stitch_v3.common import write_json, write_rows as write_table

timestamp = partial(iso_timestamp, "Asia/Shanghai")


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


