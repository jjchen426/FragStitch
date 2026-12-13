"""Prepare receptor structures, hotspot mappings and native reference windows."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import gemmi
import numpy as np

from benchmark_common import (AMINO_ACIDS, TIP_ATOMS, _read_structure, _residues,
                    get_peptide_length, heavy_atoms, heavy_xyz, make_mmcif_document,
                    write_csv, write_yaml)
from receptor_inputs import crop_receptor, receptor_sasa


def write_receptor(residues, pdb_path, cif_path):
    """Normalize observed residues to A1..N without filling missing sidechains."""
    structure, model, chain = gemmi.Structure(), gemmi.Model("1"), gemmi.Chain("A")
    for number, original in enumerate(residues, 1):
        residue = gemmi.Residue()
        residue.name, residue.seqid = original.name, gemmi.SeqId(number, " ")
        residue.het_flag, residue.subchain = "A", "A"
        residue.entity_type = gemmi.EntityType.Polymer
        for atom in heavy_atoms(original).values():
            copied = atom.clone()
            copied.altloc = "\0"
            residue.add_atom(copied)
        chain.add_residue(residue)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    structure.entities[0].name = "1"
    structure.entities[0].full_sequence = [r.name for r in residues]
    structure.assign_label_seq_id()
    structure.write_pdb(str(pdb_path))
    make_mmcif_document(structure).write_file(str(cif_path))


def prepare_complex(task):
    path, output, config = task
    path, output = Path(path), Path(output)
    model = _read_structure(path)[0]
    chains = [c for c in model if _residues(c)]
    peptide = _residues(model["L"])
    receptors = [c for c in chains if c.name != "L"]
    if len(receptors) != 1:
        raise ValueError(f"{path}: expected peptide L and one receptor chain")
    receptor_chain = receptors[0].name
    receptor = _residues(receptors[0])
    cid = path.stem.lower()
    inputs = Path(config["inputs_dir"]) if config.get("inputs_dir") else output / "_work/inputs"
    pdb_path, cif_path = inputs / f"{cid}.pdb", inputs / f"{cid}.cif"
    write_receptor(receptor, pdb_path, cif_path)
    sasa = receptor_sasa(path, [receptor_chain], config)
    peptide_xyz, receptor_xyz = heavy_xyz(peptide), heavy_xyz(receptor)
    distances = np.asarray([float(np.sqrt(np.min(np.sum(
        (heavy_xyz([residue])[:, None] - peptide_xyz[None]) ** 2, axis=-1)))) for residue in receptor])
    keep, crop = crop_receptor(cid, [(receptor_chain, residue) for residue in receptor], distances, config)
    sequence = "".join(AMINO_ACIDS[r.name] for r, selected in zip(receptor, keep) if selected)
    sites, mapping, retained_number = [], [], 0
    for number, (residue, distance) in enumerate(zip(receptor, distances), 1):
        retained_number += int(keep[number - 1])
        aa, insertion = AMINO_ACIDS[residue.name], str(residue.seqid.icode).strip()
        rule = {"G": "ALL", "P": "ALL", "A": "CB"}.get(aa, "TIP")
        atoms = TIP_ATOMS[aa] if rule == "TIP" else rule
        absent = [] if atoms == "ALL" else [a for a in atoms.split(",") if a not in heavy_atoms(residue)]
        row = {
            "complex_id": cid, "pdb_path": str(path), "receptor_chain": receptor_chain,
            "peptide_chain": "L", "receptor_sequence": sequence,
            "receptor_length": crop["receptor_length"],
            "source_receptor_length": len(receptor), "retained_ranges": crop["retained_ranges"],
            "retained": bool(keep[number - 1]),
            "retained_residue": retained_number if keep[number - 1] else "",
            "receptor_pdb": str(pdb_path), "receptor_cif": str(cif_path),
            "hotspot_id": f"A{number}", "internal_residue": number,
            "source_residue": residue.seqid.num, "source_insertion_code": insertion,
            "residue_name": residue.name, "amino_acid": aa, "distance_A": float(distance),
            "sasa_A2": sasa[(receptor_chain, residue.seqid.num, insertion)], "hotspot_rule": rule,
            "hotspot_atoms": atoms, "missing_hotspot_atoms": ";".join(absent),
        }
        if not config.get("inputs_dir"):
            row["run_root"] = str(output)
        mapping.append(row)
        if (keep[number - 1] and distance <= float(config["hotspot_distance_max_A"])
                and (not config.get("require_positive_receptor_sasa", True) or row["sasa_A2"] > 0)):
            sites.append(row)
    interface = {i for i, residue in enumerate(peptide) if np.min(np.sum(
        (heavy_xyz([residue])[:, None] - receptor_xyz[None]) ** 2, axis=-1)) < float(config.get("native_interface_cutoff_A", 5.0)) ** 2}
    windows = [{"complex_id": cid, "window_id": f"{cid}:L5:start{start + 1}",
                "start_index": start + 1, "end_index": start + 5, "length": 5,
                "sequence": "".join(AMINO_ACIDS[r.name] for r in peptide[start:start + 5])}
               for start in range(len(peptide) - 4) if interface.intersection(range(start, start + 5))]
    return sites, mapping, windows, crop


def prepare_hotspots(pdb_list, output_dir, *, settings):
    """Build model-independent inputs once; peptide-length annotations are prepared by each model."""
    config = dict(settings)
    output = Path(output_dir).resolve()
    get_peptide_length(config)
    pdb_list = Path(pdb_list).resolve()
    paths = [(pdb_list.parent / line.strip()).resolve() for line in pdb_list.read_text().splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if len({p.stem.lower() for p in paths}) != len(paths):
        raise ValueError("PDB list contains duplicate complex identifiers")
    inputs = Path(config["inputs_dir"]) if config.get("inputs_dir") else output / "_work/inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=config.get("workers", 4)) as pool:
        prepared = list(pool.map(prepare_complex, [(str(p), str(output), config) for p in paths]))
    sites = [r for case in prepared for r in case[0]]
    residues = [r for case in prepared for r in case[1]]
    windows = [r for case in prepared for r in case[2]]
    for name, rows in (("hotspots_mapping.csv", sites), ("residue_mapping.csv", residues),
                       ("native_windows.csv", windows)):
        write_csv(inputs / name, rows)
    write_csv(inputs / "crop_summary.csv", [case[3] for case in prepared])
    summary = {"complexes": len(paths), "hotspots": len(sites), "native_5mer_windows": len(windows),
               "planned_samples_per_model": len(sites) * config["samples_per_hotspot"],
               "samples_per_hotspot": config["samples_per_hotspot"],
               "missing_tip_sites": sum(bool(r["missing_hotspot_atoms"]) for r in sites),
               "hotspot_distance_max_A": config["hotspot_distance_max_A"],
               "cropped_complexes": sum(case[3]["cropped"] for case in prepared),
               "distance_eligible": sum(r["distance_A"] <= config["hotspot_distance_max_A"] for r in residues),
               "zero_sasa_excluded": sum(r["distance_A"] <= config["hotspot_distance_max_A"]
                                         and r["sasa_A2"] == 0 for r in residues)
                                     if config.get("require_positive_receptor_sasa", True) else 0}
    write_yaml(inputs / "preparation_summary.yaml", summary)
    return summary
