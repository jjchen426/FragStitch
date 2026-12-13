"""Recompute cyclic peptide inclusion for the existing homology representatives."""

import json
import sys
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT / "dataset/cyclic_targets/hotspots"))
from analyze_hotspots import coordinates, heavy_atoms, load_complexes, read_csv, residue_id, write_csv


def exclusion_reasons(method, resolution, length, contacts, selection):
    if length < 1 or not 0 <= contacts <= length:
        raise ValueError("Invalid observed peptide or contact count")
    reasons = []
    if method != selection["experimental_method"]:
        reasons.append("not_xray")
    if resolution is None or not 0 < resolution < selection["resolution_exclusive_max_A"]:
        reasons.append("resolution_not_better_than_limit")
    if length > selection["peptide_length_max"]:
        reasons.append("peptide_too_long")
    if contacts / length < selection["peptide_contact_fraction_min"]:
        reasons.append("insufficient_peptide_contact_fraction")
    return reasons


def run():
    config = json.loads((HERE / "config.json").read_text())
    selection = config["selection"]
    dataset = ROOT / config["dataset"]
    output = ROOT / config["output_dir"]
    started = datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()
    complexes = load_complexes(dataset)
    legacy = {row["pdb_id"]: row for row in read_csv(ROOT / config["legacy_selection"])}
    rows, residue_rows = [], []
    for pdb_id, data in complexes.items():
        member = data["member"]
        if member["is_representative"] != "True":
            continue
        receptor_atoms = [atom for chain in data["chains"].values() if chain["role"] == "receptor"
                          for residue in chain["residues"] for atom in heavy_atoms(residue)]
        tree = cKDTree(coordinates(receptor_atoms))
        peptide = data["peptide_residues"]
        if len(peptide) != int(member["peptide_length"]):
            raise ValueError(f"Observed peptide length differs from grouping: {pdb_id}")
        contacts = 0
        for residue in peptide:
            distance = float(tree.query(coordinates(heavy_atoms(residue)), workers=1)[0].min())
            contact = distance <= selection["contact_distance_max_A"]
            contacts += int(contact)
            residue_rows.append({"pdb_id": pdb_id, "peptide_chain": member["peptide_chain"],
                                 "residue_id": residue_id(residue), "residue_name": residue.resname,
                                 "minimum_receptor_distance_A": distance, "contact": contact})
        resolution = float(member["resolution_A"]) if member["resolution_A"] else None
        reasons = exclusion_reasons(member["experimental_method"], resolution, len(peptide), contacts, selection)
        rows.append({"group_id": member["group_id"], "pdb_id": pdb_id,
                     "experimental_method": member["experimental_method"], "resolution_A": resolution,
                     "peptide_length": len(peptide), "contact_residues": contacts,
                     "contact_fraction": contacts / len(peptide), "legacy_selected": pdb_id in legacy,
                     "selected": not reasons, "exclusion_reasons": ";".join(reasons),
                     "protein_path": member["protein_path"], "peptide_path": member["peptide_path"]})

    # The saved cohort checks that the independent structure parser preserves historical contacts.
    by_id = {row["pdb_id"]: row for row in rows}
    for pdb_id, old in legacy.items():
        assert by_id[pdb_id]["peptide_length"] == int(old["peptide_length"]), pdb_id
        assert by_id[pdb_id]["contact_residues"] == int(old["contact_residues"]), pdb_id
    old_recomputed = {row["pdb_id"] for row in rows
                      if row["peptide_length"] < 20 and row["contact_fraction"] >= 0.8}
    assert old_recomputed == set(legacy), (old_recomputed - set(legacy), set(legacy) - old_recomputed)

    selected = [row for row in rows if row["selected"]]
    selected_ids = {row["pdb_id"] for row in selected}
    stages = [
        {"stage": "input_complexes", "count": len(complexes)},
        {"stage": "existing_homology_representatives", "count": len(rows)},
        {"stage": "observed_peptide_length_at_most_20", "count": sum(row["peptide_length"] <= 20 for row in rows)},
        {"stage": "length_and_contact_fraction", "count": sum(row["peptide_length"] <= 20 and row["contact_fraction"] >= 0.8 for row in rows)},
        {"stage": "all_current_criteria", "count": len(selected)},
    ]
    summary = {"stages": stages, "removed_from_legacy": sorted(set(legacy) - selected_ids),
               "added_to_legacy": sorted(selected_ids - set(legacy)), "selected_pdb_ids": sorted(selected_ids),
               "representatives_at_length_20": [row["pdb_id"] for row in rows if row["peptide_length"] == 20],
               "legacy_contact_counts_verified": len(legacy)}
    metadata = json.loads((dataset / "homology/rcsb_metadata.json").read_text())
    settings = {**config, "metadata_date": metadata["retrieved_date"],
                "homology": json.loads((dataset / "homology/config.json").read_text()),
                "receptor_scope": "all observed residues of original receptor-role chains before cropping",
                "representative_policy": "reuse saved representatives; no regrouping or substitution"}
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "representatives.csv", rows)
    write_csv(output / "selected_complexes.csv", selected)
    write_csv(output / "peptide_residue_contacts.csv", residue_rows)
    write_csv(output / "filter_counts.csv", stages)
    for filename, value in (("summary.json", summary), ("settings.json", settings),
                            ("run.json", {"status": "completed", "started_at": started,
                                          "finished_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat()})):
        (output / filename).write_text(json.dumps(value, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    run()
