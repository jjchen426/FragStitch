"""Filter the linear cohort using the cyclic dataset's receptor grouping rules."""

from collections import Counter
import csv
from datetime import datetime
import gzip
from itertools import combinations
import json
import os
from pathlib import Path
import sys
from zoneinfo import ZoneInfo

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "dataset/cyclic_targets/homology"))
sys.path.insert(0, str(ROOT / "screening_model/esmfold2-fast"))
sys.path.insert(0, str(ROOT / "doc/project/AFscreening/reports/data/20260923_pepset_representative_selection"))
from group_homologs import group_targets, make_comparer, metadata_match, target_relation, write_csv
from common import BACKBONE_ATOMS, read_native_complex, sequence
from check_structures import chain_qc


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def cif_metadata(path, pdb_id):
    cif = MMCIF2Dict(str(path))
    accessions = {}
    for entity_id, database, accession in zip(cif.get("_struct_ref.entity_id", []),
                                               cif.get("_struct_ref.db_name", []),
                                               cif.get("_struct_ref.pdbx_db_accession", [])):
        if database.upper() in {"UNP", "UNIPROT"} and accession not in {"?", "."}:
            accessions.setdefault(entity_id, set()).add(accession)
    entities = []
    for entity_id, full_sequence, chains in zip(cif["_entity_poly.entity_id"],
                                               cif["_entity_poly.pdbx_seq_one_letter_code_can"],
                                               cif["_entity_poly.pdbx_strand_id"]):
        entities.append({"rcsb_id": f"{pdb_id.upper()}_{entity_id}",
                         "entity_poly": {"pdbx_seq_one_letter_code_can": "".join(full_sequence.split())},
                         "rcsb_polymer_entity_container_identifiers": {
                             "auth_asym_ids": chains.split(","),
                             "uniprot_ids": sorted(accessions.get(entity_id, []))}})
    resolutions = [float(value) for value in cif.get("_refine.ls_d_res_high", [])
                   if value not in {"?", "."}]
    if not resolutions:
        resolutions = [float(value) for value in cif.get("_reflns.d_resolution_high", [])
                       if value not in {"?", "."}]
    return {"experimental_method": ";".join(cif.get("_exptl.method", [])),
            "resolution_A": min(resolutions) if resolutions else None, "entities": entities}


def cached_metadata(entry):
    entities = entry["polymer_entities"]
    for entity in entities:
        identifiers = entity["rcsb_polymer_entity_container_identifiers"]
        identifiers["uniprot_ids"] = sorted({item["database_accession"] for item in
                                              identifiers.get("reference_sequence_identifiers") or []
                                              if item["database_name"] == "UniProt"})
    resolutions = entry["rcsb_entry_info"].get("resolution_combined") or []
    return {"experimental_method": ";".join(item["method"] for item in entry["exptl"]),
            "resolution_A": min(resolutions) if resolutions else None, "entities": entities}


def exclusion_reasons(row, selection):
    reasons = []
    if row["experimental_method"] != selection["experimental_method"]:
        reasons.append("not_xray")
    resolution = row["resolution_A"]
    if resolution is None or not 0 < resolution < selection["resolution_exclusive_max_A"]:
        reasons.append("resolution_not_better_than_limit")
    if row["peptide_length"] > selection["peptide_length_max"]:
        reasons.append("peptide_too_long")
    if "C" in row["peptide_sequence"] or "C" in row["peptide_entity_sequence"]:
        reasons.append("peptide_contains_cys")
    return reasons


def load_inputs(config, homology, compare):
    legacy = {row["complex_id"]: row for row in read_rows(ROOT / config["legacy_cases"])}
    supplements = {row["complex_id"]: row for row in read_rows(ROOT / config["supplement_metadata"])}
    supplement_status = {row["complex_id"]: row for row in read_rows(ROOT / config["supplement_selection"])}
    entries = {entry["rcsb_id"].lower(): entry for entry in
               json.loads((ROOT / config["cached_metadata"]).read_text())["data"]["entries"]}
    targets, rows = {}, {}
    sources = sorted((ROOT / config["source_dir"]).glob("*.pdb"))
    source_ids = [path.stem.rsplit("_", 1)[-1].lower() for path in sources]
    if len(source_ids) != len(set(source_ids)) or set(source_ids) != set(legacy):
        raise ValueError("Source structures must contain each historical input exactly once")
    for index, (path, pdb_id) in enumerate(zip(sources, source_ids), 1):
        old = legacy[pdb_id]
        receptor_chain, receptor, peptide = read_native_complex(path, config["peptide_chain"])
        rec_seq, pep_seq = sequence(receptor), sequence(peptide)
        if (rec_seq, pep_seq) != (old["receptor_sequence"], old["peptide_sequence"]):
            raise ValueError(f"Source sequences changed: {pdb_id}")
        supplement = supplements.get(pdb_id)
        if supplement:
            source_metadata = Path(supplement["original_cif"])
            metadata = cif_metadata(source_metadata, pdb_id)
            peptide_entity = supplement["original_peptide_entity_id"]
            recorded_peptide_entity = supplement["original_peptide_full_sequence"]
        else:
            source_metadata = ROOT / config["cached_metadata"]
            metadata = cached_metadata(entries[pdb_id])
            peptide_entity = old["peptide_entity"]
            recorded_peptide_entity = old["peptide_entity_sequence"]
        entities = {entity["rcsb_id"]: entity for entity in metadata["entities"]}
        full_peptide = "".join(entities[peptide_entity]["entity_poly"]["pdbx_seq_one_letter_code_can"].split())
        if full_peptide != recorded_peptide_entity:
            raise ValueError(f"Peptide entity changed from the verified mapping: {pdb_id}")
        entity, canonical, mapping, _ = metadata_match(
            pdb_id, receptor_chain, rec_seq, metadata["entities"], compare, homology)
        uniprot_ids = entity["rcsb_polymer_entity_container_identifiers"]["uniprot_ids"]
        rec_qc, pep_qc = chain_qc(receptor), chain_qc(peptide)
        backbone_complete = sum(all(atom in residue.atoms for atom in BACKBONE_ATOMS) for residue in receptor)
        terminal_distance = (float(np.linalg.norm(peptide[-1].atoms["C"] - peptide[0].atoms["N"]))
                             if "C" in peptide[-1].atoms and "N" in peptide[0].atoms else None)
        chain = {"chain_id": receptor_chain, "role": "receptor", "sequence": rec_seq,
                 "uniprot_ids": uniprot_ids}
        targets[pdb_id] = {"chains": [chain], "resolution_A": metadata["resolution_A"],
                           "backbone_completeness": backbone_complete / len(receptor),
                           "minimum_coordinate_coverage": mapping["coverage_b"]}
        previous_status = "original_67" if old["cohort"] == "primary" else supplement_status[pdb_id]["status"]
        row = {"pdb_id": pdb_id, "source_structure": os.path.relpath(path, ROOT / config["output_dir"]),
               "metadata_source": str(source_metadata.relative_to(ROOT)),
               "experimental_method": metadata["experimental_method"], "resolution_A": metadata["resolution_A"],
               "receptor_chain": receptor_chain, "receptor_entity": entity["rcsb_id"],
               "receptor_uniprot": ";".join(uniprot_ids), "receptor_length": len(receptor),
               "receptor_sequence": rec_seq, "receptor_entity_length": len(canonical),
               "receptor_entity_identity": mapping["identity"],
               "receptor_entity_observed_coverage": mapping["coverage_a"],
               "receptor_backbone_completeness": backbone_complete / len(receptor),
               "receptor_entity_coordinate_coverage": mapping["coverage_b"],
               "peptide_chain": config["peptide_chain"], "peptide_length": len(peptide),
               "peptide_sequence": pep_seq, "peptide_entity": peptide_entity,
               "peptide_entity_sequence": full_peptide, "observed_peptide_contains_cys": "C" in pep_seq,
               "peptide_entity_contains_cys": "C" in full_peptide,
               "receptor_backbone_continuous": rec_qc["continuous"],
               "peptide_backbone_continuous": pep_qc["continuous"],
               "receptor_bad_cn_count": rec_qc["n_breaks"], "peptide_bad_cn_count": pep_qc["n_breaks"],
               "receptor_internal_bond_errors": len(rec_qc["internal_bond_errors"]),
               "peptide_internal_bond_errors": len(pep_qc["internal_bond_errors"]),
               "receptor_missing_backbone_atoms": ";".join(rec_qc["missing_backbone_atoms"]),
               "peptide_missing_backbone_atoms": ";".join(pep_qc["missing_backbone_atoms"]),
               "peptide_terminal_cn_distance_A": terminal_distance,
               "af3_any_pass": old["af3_any_pass"] == "True", "previous_status": previous_status,
               "provenance_warning": supplement["provenance_warning"] if supplement else ""}
        row["exclusion_reasons"] = ";".join(exclusion_reasons(row, config["selection"]))
        row["eligible"] = not row["exclusion_reasons"]
        rows[pdb_id] = row
        if index % 25 == 0 or index == len(sources):
            print(f"Inspected {index}/{len(sources)} complexes", flush=True)
    return targets, rows


def run():
    config = json.loads((HERE / "config.json").read_text())
    if config["selection"]["peptide_cys_scope"] != "full_entity":
        raise ValueError("The selected Cys definition requires the complete peptide entity")
    homology = json.loads((ROOT / config["homology_config"]).read_text())
    output = ROOT / config["output_dir"]
    output.mkdir(parents=True, exist_ok=True)
    started = datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()
    state = {"status": "running", "started_at": started, "stage": "input_inspection"}
    (output / "run.json").write_text(json.dumps(state, indent=2) + "\n")
    compare = make_comparer(homology["alignment"])
    try:
        targets, rows = load_inputs(config, homology, compare)
        edges = {}
        total_pairs = len(targets) * (len(targets) - 1) // 2
        for index, (a, b) in enumerate(combinations(sorted(targets), 2), 1):
            relation = target_relation(targets[a], targets[b], compare, homology)
            if relation is not None:
                edges[a, b] = relation
            if index % 2000 == 0 or index == total_pairs:
                print(f"Compared {index}/{total_pairs} receptor pairs", flush=True)
        groups = group_targets(targets, edges)
        group_rows, matches = [], []
        for group in groups:
            rep = group["representative_id"]
            group_rows.append({**group, "representative_eligible": rows[rep]["eligible"],
                               "eligible_members": [pdb for pdb in group["members"] if rows[pdb]["eligible"]],
                               "backbone_completeness": targets[rep]["backbone_completeness"],
                               "minimum_coordinate_coverage": targets[rep]["minimum_coordinate_coverage"],
                               "resolution_A": targets[rep]["resolution_A"]})
            for pdb in group["members"]:
                relation = target_relation(targets[pdb], targets[rep], compare, homology)
                assert relation is not None, (pdb, rep)
                rows[pdb].update(group_id=group["group_id"], representative_id=rep,
                                 is_representative=pdb == rep, selected=pdb == rep and rows[pdb]["eligible"])
                matches.append({"group_id": group["group_id"], "pdb_id": pdb, "representative_id": rep,
                                **{key: value for key, value in relation.items() if key != "chain_matches"}})
        representatives = {group["representative_id"] for group in groups}
        assert all(not {a, b}.issubset(representatives) for a, b in edges)
        all_rows = [rows[pdb] for pdb in sorted(rows)]
        selected = [row for row in all_rows if row["selected"]]
        eligible = [row for row in all_rows if row["eligible"]]
        old_ids = {row["pdb_id"] for row in all_rows if row["previous_status"] == "original_67"}
        selected_ids = {row["pdb_id"] for row in selected}
        summaries = {
            "input_complexes": len(rows), "compared_receptor_pairs": total_pairs,
            "matching_receptor_pairs": len(edges), "homology_groups": len(groups),
            "xray_complexes": sum(row["experimental_method"] == "X-RAY DIFFRACTION" for row in all_rows),
            "eligible_before_deduplication": len(eligible), "selected_complexes": len(selected),
            "nonrepresentative_eligible_complexes": len(eligible) - len(selected),
            "excluded_reason_counts": dict(Counter(reason for row in all_rows
                                                    for reason in row["exclusion_reasons"].split(";") if reason)),
            "selected_af3_pass": sum(row["af3_any_pass"] for row in selected),
            "selected_af3_not_pass": sum(not row["af3_any_pass"] for row in selected),
            "selected_receptor_discontinuous_or_abnormal": sum(not row["receptor_backbone_continuous"] for row in selected),
            "selected_peptide_discontinuous_or_abnormal": sum(not row["peptide_backbone_continuous"] for row in selected),
            "selected_previous_status": dict(Counter(row["previous_status"] for row in selected)),
            "retained_from_original_67": len(old_ids & selected_ids),
            "removed_from_original_67": sorted(old_ids - selected_ids),
            "added_to_original_67": sorted(selected_ids - old_ids),
            "selected_peptide_length_range": [min(row["peptide_length"] for row in selected), max(row["peptide_length"] for row in selected)],
            "selected_resolution_range_A": [min(row["resolution_A"] for row in selected), max(row["resolution_A"] for row in selected)],
            "selected_terminal_cn_at_most_2_A": [row["pdb_id"] for row in selected
                                                  if row["peptide_terminal_cn_distance_A"] is not None
                                                  and row["peptide_terminal_cn_distance_A"] <= 2],
            "eligible_members_with_ineligible_representative": [row for row in group_rows
                                                                if row["eligible_members"] and not row["representative_eligible"]],
        }
        for filename, data in (("all_complexes.csv", all_rows), ("eligible_complexes.csv", eligible),
                               ("selected_complexes.csv", selected), ("groups.csv", group_rows),
                               ("member_matches.csv", matches)):
            write_csv(output / filename, data)
        write_csv(output / "matching_target_pairs.csv", [
            {"pdb_a": a, "pdb_b": b, **{key: value for key, value in relation.items() if key != "chain_matches"}}
            for (a, b), relation in sorted(edges.items())],
            columns=["pdb_a", "pdb_b", "relation", "identity_min", "coverage_a_min", "coverage_b_min"])
        (output / "selected_pdb_paths.txt").write_text("".join(row["source_structure"] + "\n" for row in selected))
        (output / "receptor_sequences.fasta").write_text("".join(
            f">{row['pdb_id']}|{row['receptor_chain']}|{row['receptor_entity']}\n{row['receptor_sequence']}\n" for row in all_rows))
        settings = {**config, "homology": homology,
                    "selection_order": "group all source receptors using the cyclic rules, then filter representatives",
                    "af3_filter": False, "continuity_filter": False, "peptide_contact_fraction_filter": False}
        for filename, data in (("settings.json", settings), ("summary.json", summaries)):
            (output / filename).write_text(json.dumps(data, indent=2) + "\n")
        state.update(status="completed", stage="selection", finished_at=datetime.now(ZoneInfo("Asia/Shanghai")).isoformat())
        print(json.dumps(summaries, indent=2), flush=True)
    except Exception as error:
        state.update(status="failed", error=f"{type(error).__name__}: {error}")
        raise
    finally:
        (output / "run.json").write_text(json.dumps(state, indent=2) + "\n")


if __name__ == "__main__":
    run()
