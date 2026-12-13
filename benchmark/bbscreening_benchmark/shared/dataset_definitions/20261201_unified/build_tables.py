"""Build the unified inventory and filtered table from the original benchmark inputs."""

from collections import Counter, defaultdict
import csv
from datetime import datetime
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
from zoneinfo import ZoneInfo

from Bio.Data.PDBData import protein_letters_3to1_extended

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(HERE.parents[2] / "scripts/benchmark_model"))
sys.path.insert(0, str(ROOT / "dataset/cyclic_targets/homology"))
from prepare_cyclic import nearest_distances
from benchmark_common import heavy_atoms, read_structure
from group_homologs import make_comparer, target_relation
from rules import annotate_groups, components, contact_summary, same_uniprot


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def amino_residues(chain):
    return [residue for residue in chain if not residue.is_water()
            and (residue.name in protein_letters_3to1_extended or residue.het_flag == "A")]


def collect_case(record_id, source_dataset, pdb_id, peptide_type, receptor_path, peptide_path,
                 peptide_chain, chain_metadata, metadata, criteria, output_dir):
    receptor_model = read_structure(receptor_path)[0]
    peptide_model = receptor_model if peptide_path == receptor_path else read_structure(peptide_path)[0]
    peptide = [residue for residue in peptide_model[peptide_chain] if not residue.is_water()]
    if len(peptide) != int(metadata["peptide_length"]):
        raise ValueError(f"Observed peptide length differs from saved metadata: {record_id}")
    all_receptor, chains = [], []
    complete, observed = 0, 0
    for item in chain_metadata:
        residues = amino_residues(receptor_model[item["chain_id"]])
        sequence = "".join(protein_letters_3to1_extended.get(residue.name, "X") for residue in residues)
        if sequence != item["sequence"]:
            raise ValueError(f"Observed receptor sequence differs: {record_id}:{item['chain_id']}")
        all_receptor.extend(residues)
        ca_residues = [residue for residue in residues
                       if "CA" in heavy_atoms(residue) and heavy_atoms(residue)["CA"].occ > 0]
        ca_sequence = "".join(protein_letters_3to1_extended.get(residue.name, "X") for residue in ca_residues)
        xyz = [[heavy_atoms(residue)["CA"].pos.x, heavy_atoms(residue)["CA"].pos.y,
                heavy_atoms(residue)["CA"].pos.z] for residue in ca_residues]
        if len(xyz) < 3:
            raise ValueError(f"Too few observed receptor CA atoms for TM-align: {record_id}")
        complete += sum(all(atom in heavy_atoms(residue) for atom in ("N", "CA", "C", "O")) for residue in residues)
        observed += len(residues)
        chains.append({"chain_id": item["chain_id"], "role": "receptor", "sequence": sequence,
                       "ca_sequence": ca_sequence, "xyz": xyz, "uniprot_ids": item["uniprot_ids"]})
    distances = nearest_distances(peptide, all_receptor)
    contact_count, contact_fraction, contact_pass = contact_summary(
        distances, criteria["contact_distance_exclusive_max_A"], criteria["cyclic_contact_fraction_min"])
    peptide_sequence = "".join(protein_letters_3to1_extended.get(residue.name, "X") for residue in peptide)
    row = {"record_id": record_id, "source_dataset": source_dataset, "pdb_id": pdb_id.upper(),
           "experimental_method": metadata["experimental_method"],
           "resolution_A": float(metadata["resolution_A"]) if metadata["resolution_A"] else None,
           "peptide_type": peptide_type, "peptide_chain": peptide_chain,
           "peptide_length": len(peptide), "peptide_sequence": peptide_sequence,
           "contact_residues_lt5A": contact_count, "peptide_contact_fraction_lt5A": contact_fraction,
           "contact_80pct_lt5A": contact_pass,
           "observed_peptide_contains_cys": "C" in peptide_sequence,
           "full_peptide_entity_contains_cys": metadata.get("full_peptide_entity_contains_cys", ""),
           "receptor_chains": ";".join(item["chain_id"] for item in chains),
           "receptor_uniprot_ids": ";".join(sorted({value for item in chains for value in item["uniprot_ids"]})),
           "receptor_length": observed, "receptor_backbone_completeness": complete / observed,
           "receptor_coordinate_coverage": min(float(item["coordinate_coverage"]) for item in chain_metadata),
           "cyclization_type": metadata.get("cyclization_type", ""),
           "source_receptor_path": os.path.relpath(receptor_path, output_dir),
           "source_peptide_path": os.path.relpath(peptide_path, output_dir),
           "metadata_source": metadata["metadata_source"],
           "previous_selected": metadata["previous_selected"],
           "af3_any_pass": metadata.get("af3_any_pass", ""),
           "provenance_warning": metadata.get("provenance_warning", "")}
    return row, {"record_id": record_id, "peptide_type": peptide_type, "chains": chains}, [
        {"record_id": record_id, "peptide_chain": peptide_chain,
         "residue_id": str(residue.seqid), "residue_name": residue.name,
         "minimum_receptor_distance_A": float(distance),
         "contact_lt5A": bool(distance < criteria["contact_distance_exclusive_max_A"])}
        for residue, distance in zip(peptide, distances)]


def prepare(config):
    output = ROOT / config["output_dir"]
    rows, structures, residue_rows = [], [], []
    linear_parent = (ROOT / config["linear_table"]).parent
    for old in read_csv(ROOT / config["linear_table"]):
        path = (linear_parent / old["source_structure"]).resolve()
        chain_metadata = [{"chain_id": old["receptor_chain"], "sequence": old["receptor_sequence"],
                           "uniprot_ids": old["receptor_uniprot"].split(";") if old["receptor_uniprot"] else [],
                           "coordinate_coverage": old["receptor_entity_coordinate_coverage"]}]
        metadata = {**old, "full_peptide_entity_contains_cys": old["peptide_entity_contains_cys"] == "True",
                    "previous_selected": old["selected"] == "True", "af3_any_pass": old["af3_any_pass"] == "True"}
        result = collect_case("linear_" + old["pdb_id"].upper(), "PepSet_dimer", old["pdb_id"], "linear",
                              path, path, old["peptide_chain"], chain_metadata, metadata, config["criteria"], output)
        rows.append(result[0]); structures.append(result[1]); residue_rows.extend(result[2])
    cyclic_dataset = ROOT / "dataset/cyclic_targets"
    previous = {row["pdb_id"] for row in read_csv(ROOT / config["cyclic_previous_selection"])}
    cyclic_chains = defaultdict(list)
    for row in read_csv(ROOT / config["cyclic_chains"]):
        if row["role"] == "receptor":
            cyclic_chains[row["pdb_id"]].append({"chain_id": row["chain_id"], "sequence": row["sequence"],
                                                "uniprot_ids": row["uniprot_ids"].split(";") if row["uniprot_ids"] else [],
                                                "coordinate_coverage": row["entity_coordinate_coverage"]})
    for old in read_csv(ROOT / config["cyclic_members"]):
        metadata = {**old, "metadata_source": "dataset/cyclic_targets/homology/rcsb_metadata.json",
                    "previous_selected": old["pdb_id"] in previous}
        result = collect_case("cyclic_" + old["pdb_id"], "cyclic_targets", old["pdb_id"], "cyclic",
                              cyclic_dataset / old["protein_path"], cyclic_dataset / old["peptide_path"],
                              old["peptide_chain"], cyclic_chains[old["pdb_id"]], metadata, config["criteria"], output)
        rows.append(result[0]); structures.append(result[1]); residue_rows.extend(result[2])
    return rows, structures, residue_rows


def sequence_edges(structures, config):
    compare = make_comparer(config["alignment"])
    criteria = config["criteria"]
    parameters = {"identity_threshold": criteria["sequence_identity_min"],
                  "coverage_threshold": criteria["sequence_coverage_min"]}
    edges = []
    pairs = [(a, b) for a, b in combinations(structures, 2) if a["peptide_type"] == b["peptide_type"]]
    count = len(pairs)
    for index, (a, b) in enumerate(pairs, 1):
        uniprot_match = same_uniprot(a, b)
        relation = target_relation(a, b, compare, parameters)
        if uniprot_match or relation:
            edges.append({"record_a": a["record_id"], "record_b": b["record_id"],
                          "basis": ";".join(name for name, match in (("same_uniprot", uniprot_match),
                                                                     ("sequence_ge90", bool(relation))) if match),
                          "sequence_identity": relation["identity_min"] if relation else "",
                          "sequence_coverage_a": relation["coverage_a_min"] if relation else "",
                          "sequence_coverage_b": relation["coverage_b_min"] if relation else "",
                          "tm_score": ""})
        if index % 5000 == 0 or index == count:
            print(f"Sequence comparisons {index}/{count}", flush=True)
    return edges


def save_selection(rows, edges, config, initial_group_count):
    output, run = ROOT / config["output_dir"], ROOT / config["run_dir"]
    filtered = annotate_groups(rows, edges, config["criteria"])
    write_csv(output / "filtered.csv", filtered)
    selected = [row for row in filtered if row["selected"]]
    structural_edge_count = sum(edge["basis"] == "structure_tm_gt0.5" for edge in edges)
    summary = {"input_records": len(rows), "source_counts": dict(Counter(row["peptide_type"] for row in rows)),
               "grouping_scope": "within_peptide_type", "representative_scope": config["representative_scope"],
               "initial_uniprot_sequence_groups": initial_group_count,
               "receptor_groups": len({row["group_id"] for row in filtered}),
               "receptor_groups_by_type": {
                   kind: len({row["group_id"] for row in filtered if row["peptide_type"] == kind})
                   for kind in ("linear", "cyclic")},
               "hard_filter_pass": dict(Counter(row["peptide_type"] for row in filtered if row["passes_hard_filters"])),
               "selected": dict(Counter(row["peptide_type"] for row in selected)),
               "selected_records": [row["record_id"] for row in selected],
               "sequence_uniprot_edges": len(edges) - structural_edge_count, "structural_edges": structural_edge_count}
    (run / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (run / "settings.json").write_text(json.dumps(config, indent=2) + "\n")
    return summary


def main():
    config = json.loads((HERE / "config.json").read_text())
    output, run = ROOT / config["output_dir"], ROOT / config["run_dir"]
    run.mkdir(parents=True, exist_ok=True)
    state = {"status": "running", "stage": "contacts",
             "started_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()}
    def save_state():
        (run / "run.json").write_text(json.dumps(state, indent=2) + "\n")
    save_state()
    try:
        rows, structures, residue_rows = prepare(config)
        assert len({row["record_id"] for row in rows}) == len(rows)
        write_csv(output / "all.csv", rows)
        write_csv(run / "peptide_residue_contacts.csv", residue_rows)
        print(f"Inventory saved: {len(rows)} records", flush=True)
        state["stage"] = "sequence_grouping"; save_state()
        edges = sequence_edges(structures, config)
        initial_groups = components([row["record_id"] for row in rows], edges)
        labels = {record_id: index for index, group in enumerate(initial_groups) for record_id in group}
        prepared = {"config": config, "structures": structures, "initial_components": labels}
        (run / "prepared.json").write_text(json.dumps(prepared) + "\n")
        write_csv(run / "sequence_uniprot_edges.csv", edges)
        state["stage"] = "structure_grouping"; save_state()
        subprocess.run([config["structural_python"], "-B", str(HERE / "compare_receptors.py"),
                        str(run / "prepared.json")], check=True)
        structural_edges = read_csv(run / "structural_edges.csv")
        for edge in structural_edges:
            edge["tm_score"] = float(edge["tm_score"])
        edges.extend(structural_edges)
        write_csv(run / "group_edges.csv", edges, columns=["record_a", "record_b", "basis", "sequence_identity",
                                                          "sequence_coverage_a", "sequence_coverage_b", "tm_score"])
        summary = save_selection(rows, edges, config, len(initial_groups))
        state.update(status="completed", stage="tables", finished_at=datetime.now(ZoneInfo("Asia/Shanghai")).isoformat())
        print(json.dumps(summary, indent=2), flush=True)
    except BaseException as error:
        state.update(status="failed", error=f"{type(error).__name__}: {error}")
        raise
    finally:
        save_state()


if __name__ == "__main__":
    main()
