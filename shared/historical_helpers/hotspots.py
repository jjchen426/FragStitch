"""Select three observed hydrophobic TIP atoms per direct-generation target."""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import numpy as np

from experiment_paths import REPO as ROOT
BENCHMARK = ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
sys.path.insert(0, str(BENCHMARK))
from benchmark_common import heavy_atoms, retained_indices
from structure_io import BACKBONE, STANDARD_AA3_TO_AA1, backbone_residues, read_structure

TARGETS = tuple("5gu4 1czy 1ywo 3obq 6e5x 6h7b 4lzf 1f47 5j3q 2vzg 3plu 2cny "
                "4r5i 3emw 2xcb 5wfv 4m5s 1rxz 5d94 5v3r 5ei3 6g5g 5fml".split())
SOURCE_MAPPING = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/hotspots_mapping.csv"
CUTOFF_A = 4.5


def observed_heavy_atoms(residue):
    """Keep the historical highest-occupancy conformer only when observed and finite."""
    return {name: atom for name, atom in heavy_atoms(residue).items()
            if atom.occ > 0 and np.isfinite([atom.pos.x, atom.pos.y, atom.pos.z]).all()}


def rank_residue(row, residue, peptide_xyz, peptide_residue_ids):
    """Return residue/atom contact metrics, or None for an ineligible residue."""
    if (str(row["retained"]).lower() != "true" or not float(row["sasa_A2"]) > 0
            or row["amino_acid"] not in "VILMFWY"):
        return None
    atoms = observed_heavy_atoms(residue)
    sidechain = [name for name in atoms if name not in (*BACKBONE, "OXT")]
    if not sidechain:
        return None
    xyz = np.asarray([[atoms[name].pos.x, atoms[name].pos.y, atoms[name].pos.z]
                      for name in sidechain])
    distances = np.linalg.norm(xyz[:, None] - peptide_xyz[None], axis=-1)
    contacts = distances <= CUTOFF_A
    if not contacts.any():
        return None
    candidates = []
    for i, name in enumerate(sidechain):
        if row["hotspot_rule"] == "TIP" and name in row["hotspot_atoms"].split(",") and contacts[i].any():
            candidates.append((int(contacts[i].sum()), float(distances[i].min()), name))
    candidates.sort(key=lambda value: (-value[0], value[1], value[2]))
    return {**row, "sidechain_peptide_atom_pairs": int(contacts.sum()),
            "contacted_peptide_residues": len(set(peptide_residue_ids[contacts.any(axis=0)].tolist())),
            "sidechain_min_distance_A": float(distances.min()),
            "selected_atom": candidates[0][2] if candidates else "",
            "selected_atom_peptide_contacts": candidates[0][0] if candidates else 0,
            "selected_atom_min_distance_A": candidates[0][1] if candidates else None}


def residue_rank(row):
    return (-row["sidechain_peptide_atom_pairs"], -row["contacted_peptide_residues"],
            row["sidechain_min_distance_A"], int(row["internal_residue"]))


def select_hotspots(mapping_path=SOURCE_MAPPING, targets=TARGETS):
    """Return three ranked rows per target, preserving target order and source indices."""
    mapping_path = Path(mapping_path).resolve()
    with mapping_path.open(newline="") as handle:
        mapping = list(csv.DictReader(handle))
    selected = []
    for target in targets:
        rows = [row for row in mapping if row["complex_id"] == target]
        if not rows:
            raise ValueError(f"No hotspot mapping for {target}")
        source = rows[0]
        model = read_structure(source["pdb_path"])[0]
        receptor = backbone_residues(model[source["receptor_chain"]])
        peptide = backbone_residues(model[source["peptide_chain"]])
        peptide_atoms = [(i, atom) for i, residue in enumerate(peptide)
                         for atom in observed_heavy_atoms(residue).values()]
        if not peptide_atoms:
            raise ValueError(f"No observed peptide heavy atoms for {target}")
        peptide_xyz = np.asarray([[a.pos.x, a.pos.y, a.pos.z] for _, a in peptide_atoms])
        peptide_ids = np.asarray([i for i, _ in peptide_atoms])
        keep = retained_indices(source)
        if len(receptor) != int(source["source_receptor_length"]):
            raise ValueError(f"Source receptor length mismatch for {target}")
        candidates = []
        for row in rows:
            index = int(row["internal_residue"]) - 1
            residue = receptor[index]
            if (residue.name != row["residue_name"] or residue.seqid.num != int(row["source_residue"])
                    or str(residue.seqid.icode).strip() != row["source_insertion_code"]):
                raise ValueError(f"Source residue identity mismatch for {target}:{index + 1}")
            ranked = rank_residue(row, residue, peptide_xyz, peptide_ids)
            if ranked is not None:
                candidates.append(ranked)
        candidates.sort(key=residue_rank)
        if len(candidates) < 3:
            raise ValueError(f"Expected three hydrophobic hotspots for {target}, found {len(candidates)}")
        for rank, row in enumerate(candidates[:3], 1):
            if not row["selected_atom"]:
                raise ValueError(f"No observed contacting historical TIP atom for {target}:{row['hotspot_id']}")
            index = int(row["internal_residue"]) - 1
            if index not in keep or keep.index(index) + 1 != int(row["retained_residue"]):
                raise ValueError(f"Retained residue mapping mismatch for {target}:{index + 1}")
            for field, suffix in (("receptor_pdb", "pdb"), ("receptor_cif", "cif")):
                row[f"historical_{field}"] = row[field]
                current = Path(row[field])
                if not current.is_file():
                    current = mapping_path.parent / f"{target}.{suffix}"
                if not current.is_file():
                    raise FileNotFoundError(current)
                row[field] = str(current.resolve())
            row.update(selection_rank=rank, eligible_residue_count=len(candidates),
                       historical_hotspot_atoms=row["hotspot_atoms"], hotspot_atoms=row["selected_atom"],
                       input_chain="A", retained_output_chain="A",
                       retained_output_residue=int(row["retained_residue"]),
                       source_mapping=str(mapping_path), contact_cutoff_A=CUTOFF_A,
                       native_peptide_length=len(peptide),
                       native_peptide_sequence="".join(STANDARD_AA3_TO_AA1[r.name] for r in peptide))
            selected.append(row)
    return selected
