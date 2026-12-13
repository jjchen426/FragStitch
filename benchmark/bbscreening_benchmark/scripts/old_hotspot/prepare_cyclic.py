"""Prepare cyclic receptor inputs and bond-aware native reference mappings."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from benchmark_common import (AMINO_ACIDS, TIP_ATOMS, _read_structure, backbone,
                              heavy_atoms, heavy_xyz, make_mmcif_document, read_csv, write_csv, write_yaml)
from reference import native_runs, residues
from receptor_inputs import crop_receptor, receptor_sasa


def residue_label(residue):
    return str(residue.seqid.num) + str(residue.seqid.icode).strip()


def nearest_distances(query, target):
    tree = cKDTree(heavy_xyz(target))
    return np.asarray([tree.query(heavy_xyz([r]), workers=1)[0].min() for r in query])


def peptide_edges(peptide, closed):
    edges = [heavy_atoms(a)["C"].pos.dist(heavy_atoms(b)["N"].pos) <= 2.0
             for a, b in zip(peptide, peptide[1:])]
    closing_distance = heavy_atoms(peptide[-1])["C"].pos.dist(heavy_atoms(peptide[0])["N"].pos)
    if closed and closing_distance > 2.0:
        raise ValueError(f"Declared backbone closure has C-N distance {closing_distance:.3f} A")
    return edges + [bool(closed)], closing_distance


def write_structure(chains, path):
    structure = gemmi.Structure()
    model = gemmi.Model("1")
    for name, source in chains:
        chain = gemmi.Chain(name)
        for index, original in enumerate(source, 1):
            residue = gemmi.Residue()
            residue.name, residue.seqid = original.name, gemmi.SeqId(index, " ")
            residue.het_flag, residue.subchain = "A", name
            residue.entity_type = gemmi.EntityType.Polymer
            for atom in heavy_atoms(original).values():
                atom = atom.clone()
                atom.altloc = "\0"
                residue.add_atom(atom)
            chain.add_residue(residue)
        model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    for chain in structure[0]:
        structure.get_entity_of(chain.whole()).full_sequence = [r.name for r in chain]
    for index, entity in enumerate(structure.entities, 1):
        entity.name = str(index)
    structure.assign_label_seq_id()
    structure.write_pdb(str(path.with_suffix(".pdb")))
    make_mmcif_document(structure).write_file(str(path.with_suffix(".cif")))


def retained_segments(full, keep):
    segments, current = [], []
    for index, ((chain, residue), selected) in enumerate(zip(full, keep)):
        continuous = bool(current) and current[-1][0] == index - 1 and full[index - 1][0] == chain
        if continuous:
            continuous = heavy_atoms(full[index - 1][1])["C"].pos.dist(heavy_atoms(residue)["N"].pos) <= 2.0
        if not selected or not continuous:
            if current:
                segments.append(current)
                current = []
        if selected:
            current.append((index, residue))
    if current:
        segments.append(current)
    return segments


def full_receptor_sasa(job):
    path, chains, settings = job
    return receptor_sasa(path, chains, settings)


def load_complex(member, chain_rows, exported):
    pdb = member["pdb_id"]
    protein_path = exported / pdb / f"{pdb}_protein.pdb"
    peptide_path = exported / pdb / f"{pdb}_CP.pdb"
    protein = _read_structure(protein_path)[0]
    peptide_model = _read_structure(peptide_path)[0]
    peptide_chain = peptide_model[member["peptide_chain"]]
    peptide = [r for r in peptide_chain if not r.is_water()]
    if len(residues(peptide_chain)) != len(peptide):
        raise ValueError(f"{pdb}: peptide has a residue without N/CA/C/O")
    full = [(c["chain_id"], r) for c in chain_rows[pdb] if c["role"] == "receptor"
            for r in protein[c["chain_id"]]
            if not r.is_water() and (r.name in AMINO_ACIDS or r.het_flag == "A")]
    expected = sum(int(c["observed_length"]) for c in chain_rows[pdb] if c["role"] == "receptor")
    if len(full) != expected or len(peptide) != int(member["peptide_length"]):
        raise ValueError(f"{pdb}: observed residue counts differ from saved grouping")
    distances = nearest_distances(peptide, [r for _, r in full])
    return full, peptide, distances, protein_path, peptide_path


def prepare_hotspots(pdb_list, output_dir, *, settings):
    """Prepare the selected cyclic cohort from its source list and resolved dataset settings."""
    config = dict(settings)
    inputs = Path(config["inputs_dir"])
    inputs.mkdir(parents=True, exist_ok=True)
    dataset = Path(config["dataset"]["source_dir"])
    exported = Path(config["dataset"]["representatives_dir"])
    members = read_csv(dataset / "homology/results/members.csv")
    chains = defaultdict(list)
    for row in read_csv(dataset / "homology/results/chains.csv"):
        chains[row["pdb_id"]].append(row)
    selected = config["selection"]["representatives"]
    pdb_list = Path(pdb_list).resolve()
    listed = [(pdb_list.parent / line.strip()).resolve() for line in pdb_list.read_text().splitlines()
              if line.strip() and not line.lstrip().startswith("#")]
    expected = [(exported / pdb / f"{pdb}_protein.pdb").resolve() for pdb in selected]
    if listed != expected:
        raise ValueError("Cyclic source list must match selected representative protein paths in order")
    selected_members = {row["pdb_id"]: row for row in members if row["is_representative"] == "True"}
    cutoff = float(config["hotspot_distance_max_A"])
    interface_cutoff = float(config["native_interface_cutoff_A"])
    loaded = {}
    for pdb in selected:
        member = selected_members[pdb]
        data = load_complex(member, chains, exported)
        loaded[pdb] = data
        length, contacts = len(data[1]), int(np.sum(data[2] <= cutoff))
        if not (length < config["selection"]["peptide_length_exclusive_max"]
                and contacts / length >= config["selection"]["peptide_contact_fraction_min"]):
            raise ValueError(f"Selected representative fails inclusion: {pdb}")
    sasa_jobs = [(loaded[pdb][3], list(dict.fromkeys(chain for chain, _ in loaded[pdb][0])), config)
                 for pdb in selected]
    workers = int(config.get("workers", 1))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            exposures = list(pool.map(full_receptor_sasa, sasa_jobs))
    else:
        exposures = list(map(full_receptor_sasa, sasa_jobs))
    rows, residue_rows, native_windows, selections, crop_rows = [], [], [], [], []
    for pdb, exposure in zip(selected, exposures):
        member = selected_members[pdb]
        cid = pdb.lower()
        full, peptide, distances, protein_path, peptide_path = loaded[pdb]
        target = [r for _, r in full]
        target_distances = nearest_distances(target, peptide)
        peptide_xyz = heavy_xyz(peptide)
        sasa = [exposure[(chain, residue.seqid.num, str(residue.seqid.icode).strip())]
                for chain, residue in full]
        keep, crop = crop_receptor(cid, full, target_distances, config)
        segments = retained_segments(full, keep)
        work = inputs / cid
        work.mkdir(exist_ok=True)
        sequence = "".join(AMINO_ACIDS[r.name] for (_, r), retained in zip(full, keep) if retained)
        definitions, mapping, model_chains = [], [], []
        alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXY"
        for chain_id, segment in zip(alphabet, segments):
            model_chains.append((chain_id, [r for _, r in segment]))
            definitions.append({"chain": chain_id, "length": len(segment),
                                "source_chain": full[segment[0][0]][0],
                                "source_start": residue_label(segment[0][1]),
                                "source_end": residue_label(segment[-1][1])})
            for number, (index, residue) in enumerate(segment, 1):
                mapping.append({"source_index": index + 1, "source_chain": full[index][0],
                                "source_residue": residue.seqid.num,
                                "source_insertion_code": str(residue.seqid.icode).strip(),
                                "resname": residue.name, "input_chain": chain_id, "input_residue": number,
                                "distance_A": float(target_distances[index]), "sasa_A2": sasa[index]})
        if len(segments) > len(alphabet):
            raise ValueError(f"{pdb}: too many input segments")
        write_structure(model_chains, work / "receptor")
        write_csv(work / "residue_mapping.csv", mapping)
        residue_rows.extend({"complex_id": cid, **row} for row in mapping)
        original_chains = [(chain, [r for c, r in full if c == chain]) for chain in dict.fromkeys(c for c, _ in full)]
        if "Z" in dict(original_chains):
            raise ValueError("Reference peptide chain Z collides with a receptor chain")
        write_structure(original_chains + [("Z", peptide)], work / "reference")
        metadata = json.loads((dataset / pdb / f"{pdb}.json").read_text())
        closed = "BB" in metadata["cyclic_peptide"]["cyclization_type"].split("+")
        edges, closing_distance = peptide_edges(peptide, closed)
        peptide_records = [{"complex_id": cid, "native_index": index + 1,
                            "chain": member["peptide_chain"], "source_residue": r.seqid.num,
                            "source_insertion_code": str(r.seqid.icode).strip(), "resname": r.name,
                            "amino_acid": gemmi.find_tabulated_residue(r.name).one_letter_code.upper(),
                            "distance_A": float(distances[index]), "is_interface": bool(distances[index] <= interface_cutoff)}
                           for index, r in enumerate(peptide)]
        reference = {"pdb_id": pdb, "segments": definitions, "peptide_records": peptide_records,
                     "peptide_edges": edges, "backbone_cyclic": closed,
                     "closure_CN_distance_A": closing_distance,
                     "source_protein": str(protein_path), "source_peptide": str(peptide_path)}
        (work / "reference.json").write_text(json.dumps(reference, indent=2))
        np.savez(work / "reference.npz", receptor=backbone([r for (_, r), chosen in zip(full, keep) if chosen]),
                 peptide=backbone(peptide))
        retained_lookup = {(r["source_chain"], str(r["source_residue"]) + r["source_insertion_code"]): r for r in mapping}
        for key, mapped in retained_lookup.items():
            index = mapped["source_index"] - 1
            if target_distances[index] > cutoff or (config["require_positive_receptor_sasa"] and sasa[index] <= 0):
                continue
            residue = full[index][1]
            aa = AMINO_ACIDS[residue.name]
            rule = {"G": "ALL", "P": "ALL", "A": "CB"}.get(aa, "TIP")
            atoms = TIP_ATOMS[aa] if rule == "TIP" else rule
            row = {"complex_id": cid, "group_id": member["group_id"],
                   "pdb_path": str(work / "reference.pdb"), "receptor_chain": original_chains[0][0],
                   "peptide_chain": "Z", "reference_json": str(work / "reference.json"),
                   "reference_npz": str(work / "reference.npz"), "receptor_sequence": sequence,
                   "receptor_length": sum(keep), "source_receptor_length": len(full),
                   "receptor_pdb": str(work / "receptor.pdb"), "receptor_cif": str(work / "receptor.cif"),
                   "residue_mapping": str(work / "residue_mapping.csv"), "segments_json": json.dumps(definitions),
                   "hotspot_id": f"{key[0]}{key[1].replace('-', 'm')}", "source_chain": key[0],
                   "source_residue": key[1], "amino_acid": aa, "internal_residue": mapped["input_residue"],
                   "input_chain": mapped["input_chain"], "hotspot_atoms": atoms, "hotspot_rule": rule,
                   "distance_A": float(target_distances[index]), "sasa_A2": sasa[index],
                   "missing_hotspot_atoms": "" if atoms == "ALL" else ";".join(a for a in atoms.split(",") if a not in heavy_atoms(residue))}
            rows.append(row)
        for indices in native_runs(len(peptide), edges, 5):
            if any(peptide_records[i]["is_interface"] for i in indices):
                native_windows.append({"complex_id": cid, "window_id": f"{cid}_w{indices[0] + 1}",
                                       "indices": ";".join(str(i) for i in indices),
                                       "wraps": indices[-1] < indices[0]})
        allowed = set(crop["allowed_spatial_exceptions"].split(";"))
        near_removed = []
        for index, ((chain, residue), chosen) in enumerate(zip(full, keep)):
            if not chosen and target_distances[index] < config["crop"]["spatial_buffer_A"]:
                label = f"{chain}:{residue_label(residue)}"
                near_removed.append(label)
                crop_rows.append({"pdb_id": pdb, "chain": chain, "residue": residue_label(residue),
                                  "resname": residue.name, "distance_A": float(target_distances[index]),
                                  "allowed_exception": label in allowed})
        selections.append({"pdb_id": pdb, "group_id": member["group_id"], "peptide_length": len(peptide),
                           "contact_residues": int(np.sum(distances <= cutoff)), "contact_fraction": float(np.mean(distances <= cutoff)),
                           "native_interface_residues": sum(record["is_interface"] for record in peptide_records),
                           "source_receptor_length": len(full), "retained_receptor_length": sum(keep),
                           "retained_regions": ";".join(f"{d['source_chain']}:{d['source_start']}-{d['source_end']}" for d in definitions),
                           "input_segments": len(definitions), "cropped": bool(np.any(~keep)),
                           "hotspots": sum(row["complex_id"] == cid for row in rows),
                           "zero_sasa_contact_residues": int(sum(target_distances[index] <= cutoff and sasa[index] <= 0
                                                                  for index in range(len(full)))),
                           "removed_within_spatial_buffer": ";".join(near_removed),
                           "minimum_sequence_buffer": crop["minimum_sequence_buffer"],
                           "backbone_cyclic": closed})
    write_csv(inputs / "residue_mapping.csv", residue_rows)
    for name, records in (("hotspots_mapping.csv", rows), ("native_windows.csv", native_windows),
                          ("selection.csv", selections)):
        write_csv(inputs / name, records)
    crop_fields = ["pdb_id", "chain", "residue", "resname", "distance_A", "allowed_exception"]
    write_csv(inputs / "crop_near_residues.csv", crop_rows, crop_fields)
    summary = {"targets": len(selections), "cropped_targets": sum(s["cropped"] for s in selections),
               "hotspots": len(rows), "samples_per_model": len(rows) * config["samples_per_hotspot"],
               "samples_selected_models": len(rows) * config["samples_per_hotspot"] * len(config["models"]),
               "selected_models": config["models"], "native_windows": len(native_windows),
               "native_interface_residues": sum(s["native_interface_residues"] for s in selections),
               "zero_sasa_contact_residues": sum(s["zero_sasa_contact_residues"] for s in selections),
               "backbone_cyclic_targets": sum(s["backbone_cyclic"] for s in selections)}
    write_yaml(inputs / "summary.yaml", summary)
    return inputs / "hotspots_mapping.csv"
