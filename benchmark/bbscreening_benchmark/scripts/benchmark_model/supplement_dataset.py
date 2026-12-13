"""Export additional PepSet complexes, without selecting on AF3 success."""

import gzip
import json
from pathlib import Path
import shutil

import gemmi
import numpy as np
import yaml

import select_dataset as selection

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
RUN = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset"
FINAL = RUN / "results/dataset_supplement"
# Longest needed CA-to-heavy-atom path; Pro uses a conservative ring path.
ATOM_PATHS = dict(A=2, C=2, D=3, E=4, F=5, G=2, H=4, I=3, K=5, L=3,
                  M=4, N=3, P=3, Q=4, R=6, S=2, T=2, V=2, W=6, Y=6)


def missing_distance_lower_bound(sequence, left_distance, right_distance, bond_limit=2.0):
    """Bound every missing heavy atom using paths from observed flanking C/N."""
    n = len(sequence)
    return min(max(left_distance - bond_limit * (3 * j - 1 + ATOM_PATHS[aa]),
                   right_distance - bond_limit * (3 * (n + 1 - j) - 1 + ATOM_PATHS[aa]))
               for j, aa in enumerate(sequence, 1))


def inspect_gaps(case, metadata, config):
    chain, receptor, peptide = selection.read_native_complex(Path(case["source_structure"]), "L")
    block = gemmi.cif.read_file(metadata["original_cif"]).sole_block()
    raw_chain = gemmi.make_structure_from_block(block)[0][chain]
    raw = {(r.seqid.num, r.seqid.icode.strip()): r for r in raw_chain
           if r.label_seq is not None}
    mapped = [raw[(r.resseq, r.icode)] for r in receptor]
    labels = [r.label_seq for r in mapped]
    if any(b <= a for a, b in zip(labels, labels[1:])):
        raise ValueError(f"{case['complex_id']}: receptor sequence mapping is not monotonic")
    subchains = {r.subchain for r in mapped}
    if len(subchains) != 1:
        raise ValueError(f"{case['complex_id']}: receptor spans multiple polymer instances")
    asym = block.get_mmcif_category("_struct_asym.")
    entity = dict(zip(asym["id"], asym["entity_id"]))[mapped[0].subchain]
    poly = block.get_mmcif_category("_entity_poly.")
    sequences = dict(zip(poly["entity_id"], poly["pdbx_seq_one_letter_code_can"]))
    full_sequence = "".join(sequences[entity].split())
    observed = {r.label_seq for r in raw_chain if r.label_seq is not None
                and any(a.occ > 0 for a in r)}
    peptide_xyz = selection.heavy_atom_coordinates(peptide)
    distance = lambda xyz: float(np.linalg.norm(peptide_xyz - xyz, axis=1).min())
    gaps = []
    for left, right, a, b in zip(receptor, receptor[1:], labels, labels[1:]):
        if b == a + 1:
            continue
        missing = full_sequence[a:b - 1]
        left_c, right_n = left.atoms["C"], right.atoms["N"]
        dc, dn = distance(left_c), distance(right_n)
        flank = min(float(np.linalg.norm(selection.heavy_atom_coordinates([r])[:, None]
                                         - peptide_xyz[None], axis=-1).min())
                    for r in (left, right))
        separation = float(np.linalg.norm(left_c - right_n))
        n = b - a - 1
        lower = ""
        if any(pos in observed for pos in range(a + 1, b)):
            status = "pending_source_omission"
        elif len(missing) != n or any(aa not in ATOM_PATHS for aa in missing):
            status = "pending_nonstandard_gap"
        elif separation > config["max_covalent_bond_A"] * (3 * n + 1):
            status = "pending_incompatible_endpoints"
        else:
            lower = missing_distance_lower_bound(missing, dc, dn, config["max_covalent_bond_A"])
            if lower > config["internal_missing_exclusion_radius_A"]:
                status = "outside_8A_by_covalent_bound"
            elif flank <= config["internal_missing_exclusion_radius_A"]:
                status = "pending_near_interface"
            else:
                status = "pending_unknown_position"
        gaps.append({"complex_id": case["complex_id"], "receptor_chain": chain,
                     "left_residue": selection.label(left), "right_residue": selection.label(right),
                     "missing_label_start": a + 1, "missing_label_end": b - 1,
                     "missing_count": n, "missing_sequence": missing,
                     "nearest_flank_heavy_atom_A": flank, "left_C_distance_A": dc,
                     "right_N_distance_A": dn, "endpoint_separation_A": separation,
                     "missing_heavy_atom_distance_lower_bound_A": lower, "status": status})
    return gaps


def copy_identical(source, destination):
    """Preserve user-owned files and the exact supplied complex coordinates."""
    if destination.exists():
        if destination.read_bytes() != source.read_bytes():
            raise FileExistsError(f"Existing file differs from source: {destination}")
    else:
        shutil.copy2(source, destination)
    if destination.read_bytes() != source.read_bytes():
        raise IOError(f"Copy differs from source: {destination}")


def main():
    config_path = HERE.parents[1] / "shared/dataset_definitions/20261116_linear/dataset_config.yaml"
    config = yaml.safe_load(config_path.read_text())["dataset_supplement"]
    destination = (config_path.parent / config["output_dir"]).resolve()
    cases = {r["complex_id"]: r for r in selection.read_csv(RUN / "results/dataset_cases.csv")}
    metadata = selection.read_csv(RUN / "results/dataset_supplement_metadata.csv")
    original = {r["complex_id"] for r in selection.read_csv(
        RUN / "results/dataset_selection/selected_complexes.csv")}
    results, gaps = [], []
    for record in metadata:
        cid = record["complex_id"]
        if cid in original:
            raise ValueError(f"Original cohort is present in supplement metadata: {cid}")
        case = cases[cid]
        row = {"complex_id": cid, "receptor_chain": case["receptor_chain"],
               "receptor_length": int(case["receptor_length"]),
               "peptide_length": int(case["peptide_length"]),
               "af3_any_pass": record["af3_any_pass"], "status": "excluded",
               "reason": record["exclusion"], "internal_missing_segments": 0,
               "internal_missing_residues": 0, "source_structure": record["source_structure"],
               "original_cif": record["original_cif"], "exported_pdb": "",
               "receptor_bad_cn": case["receptor_bad_cn"],
               "provenance_warning": record["provenance_warning"]}
        if record["basic_eligible"] == "True":
            found = inspect_gaps(case, record, config)
            gaps.extend(found)
            row["internal_missing_segments"] = len(found)
            row["internal_missing_residues"] = sum(g["missing_count"] for g in found)
            pending = sorted({g["status"] for g in found if g["status"] != "outside_8A_by_covalent_bound"})
            row["status"] = "pending" if pending else "selected"
            row["reason"] = ";".join(pending) if pending else (
                "internal_gaps_proven_outside_8A" if found else "no_internal_unresolved_residues")
        results.append(row)
    results.sort(key=lambda r: (r["receptor_length"], r["complex_id"]))
    selected = [r for r in results if r["status"] == "selected"]
    destination.mkdir(parents=True, exist_ok=True)
    for row in selected:
        path = destination / f"{row['receptor_length']:04d}_{row['complex_id']}.pdb"
        copy_identical(Path(row["source_structure"]), path)
        row["exported_pdb"] = str(path)
    result_dir = RUN / "results/dataset_supplement"
    result_dir.mkdir(parents=True, exist_ok=True)
    FINAL.mkdir(parents=True, exist_ok=True)
    for name, rows in [("selection.csv", results), ("missing_segments.csv", gaps)]:
        path = result_dir / name
        selection.write_csv(path, rows)
        shutil.copy2(path, destination / name)
        with (FINAL / (name + ".gz")).open("wb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as out:
                out.write(path.read_bytes())
    summary = {"original_complexes": len(original), "candidate_complexes": len(results),
               "basic_eligible": sum(r["basic_eligible"] == "True" for r in metadata),
               "supplement_selected": len(selected),
               "combined_complexes": len(original) + len(selected),
               "selected_af3_pass": sum(r["af3_any_pass"] == "True" for r in selected),
               "selected_af3_not_pass": sum(r["af3_any_pass"] != "True" for r in selected),
               "selected_with_internal_gaps": sum(r["internal_missing_segments"] > 0 for r in selected),
               "pending": sum(r["status"] == "pending" for r in results),
               "excluded": sum(r["status"] == "excluded" for r in results),
               "allow_unobserved_termini": True, **config, "output_dir": str(destination)}
    for folder in (result_dir, FINAL, destination):
        (folder / "summary.yaml").write_text(yaml.safe_dump(summary, sort_keys=False))
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
