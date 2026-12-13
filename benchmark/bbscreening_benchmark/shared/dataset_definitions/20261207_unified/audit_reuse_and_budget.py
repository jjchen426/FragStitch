"""Verify per-model x representative x hotspot reuse equivalence and compute exact Merlin recompute budget."""

from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import sys

from Bio.Data.PDBData import protein_letters_3to1_extended
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))
from benchmark_common import STANDARD_AA3_TO_AA1, backbone_residues, heavy_atoms, heavy_xyz, read_structure
from prepare_cyclic import nearest_distances
from receptor_inputs import receptor_sasa

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns or list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def bb_complete(residue):
    ha = heavy_atoms(residue)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def compute_hotspots_for_rep(rep):
    """Compute full-length uncropped hotspot count (<=5.0 A heavy-atom and SASA>0)."""
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    pep_chain = rep["peptide_chain"]

    rec_model = read_structure(rec_path)[0]
    pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
    pep_res = [r for r in pep_model[pep_chain] if not r.is_water()]

    clean_items = []
    for cid in rec_chains:
        for r in rec_model[cid]:
            if r.is_water() or not (r.name in protein_letters_3to1_extended or r.het_flag == "A"):
                continue
            if bb_complete(r) and r.name in STANDARD_AA3_TO_AA1:
                clean_items.append((cid, r))

    sasa = receptor_sasa(rec_path, rec_chains, SASA_CFG)
    dists = nearest_distances([r for _, r in clean_items], pep_res)

    hot_keys = []
    dist_only_count = 0
    zero_sasa_count = 0
    for (cid, r), d in zip(clean_items, dists):
        if float(d) <= 5.0:
            dist_only_count += 1
            icode = str(r.seqid.icode).strip()
            sv = sasa[(cid, r.seqid.num, icode)]
            if sv > 0:
                hot_keys.append((cid, str(r.seqid.num) + icode))
            else:
                zero_sasa_count += 1

    return {
        "record_id": rep["record_id"],
        "fresh_hotspot_count": len(hot_keys),
        "fresh_dist_le5_count": dist_only_count,
        "fresh_zero_sasa_count": zero_sasa_count,
        "fresh_hotspot_keys": sorted(hot_keys),
    }


def main():
    reps = read_csv(OUT_DIR / "representatives_final.csv")
    print(f"[audit_reuse] Computing exact full-length hotspots for {len(reps)} final representatives...", flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        hot_results = {r["record_id"]: r for r in pool.map(compute_hotspots_for_rep, reps)}

    # Load historical hotspot mappings & 3-model comparison provenance
    lin_hr = defaultdict(list)
    for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv"):
        lin_hr[r["complex_id"].upper()].append(r)
    lin_h4 = defaultdict(list)
    for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/hotspots_mapping.csv"):
        lin_h4[r["complex_id"].upper()].append(r)
    cyc_hr = defaultdict(list)
    for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/hotspots_mapping.csv"):
        cyc_hr[r["complex_id"].upper()].append(r)
    cyc_h4 = defaultdict(list)
    for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_sidechain_fixed_cyclic/inputs/hotspots_mapping.csv"):
        cyc_h4[r["complex_id"].upper()].append(r)

    comp_meta = {}
    for kind in ("linear", "cyclic"):
        d = json.loads((ROOT / f"runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/{kind}/metadata.json").read_text())
        comp_meta[kind] = {arm: {p["target"].upper(): p for p in info["provenance"]} for arm, info in d["arms"].items()}

    out_rows = []
    merlin_rows = []
    summary = {
        "linear": defaultdict(int),
        "cyclic": defaultdict(int),
        "total": defaultdict(int),
    }

    for rep in reps:
        rid = rep["record_id"]
        ptype = rep["peptide_type"]
        pdb = rep["pdb_id"].upper()
        hist = rep["historical_status"]
        hr = hot_results[rid]
        n_hot = hr["fresh_hotspot_count"]
        fresh_keys = hr["fresh_hotspot_keys"]

        reuse_verified = False
        reuse_notes = []
        arm_statuses = {}

        if hist == "OLD_FL":
            # 1. Verify exact coordinate match against historical prepared receptor PDB
            src_m = read_structure(ROOT / rep["source_receptor_path"])[0]
            if ptype == "linear":
                src_rec = backbone_residues(src_m[rep["receptor_chains"]])
                inp_pdb = ROOT / f"runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/{pdb.lower()}.pdb"
                inp_rec = backbone_residues(read_structure(inp_pdb)[0]["A"])
                h_rfd_rows = lin_hr[pdb]
                h_rfd4_rows = lin_h4[pdb]
                rfd_keys = sorted((r["receptor_chain"], str(r["source_residue"]) + r["source_insertion_code"].strip()) for r in h_rfd_rows)
                rfd4_keys = sorted((r["receptor_chain"], str(r["source_residue"]) + r["source_insertion_code"].strip()) for r in h_rfd4_rows)
                raw_dirs = {
                    "RFD": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd/20261116_linear_5mer/results/{pdb.lower()}",
                    "RFD4_k16": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_5mer_bb_ca_tsr_k16/results/{pdb.lower()}",
                    "BoltzGen": ROOT / f"runs/rfdscreening/bbscreening_benchmark/boltzgen/20261116_linear_5mer/results/{pdb.lower()}",
                }
            else:
                src_rec = []
                for cid in rep["receptor_chains"].split(";"):
                    src_rec.extend([r for r in src_m[cid] if not r.is_water() and (r.name in protein_letters_3to1_extended or r.het_flag == "A")])
                inp_pdb = ROOT / f"runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/{pdb.lower()}/receptor.pdb"
                inp_m = read_structure(inp_pdb)[0]
                inp_rec = [r for ch in inp_m for r in backbone_residues(ch)]
                h_rfd_rows = cyc_hr[pdb]
                h_rfd4_rows = cyc_h4[pdb]
                rfd_keys = sorted((r["source_chain"], str(r["source_residue"]).strip()) for r in h_rfd_rows)
                rfd4_keys = sorted((r["source_chain"], str(r["source_residue"]).strip()) for r in h_rfd4_rows)
                raw_dirs = {
                    "RFD": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd/20261117_cyclic_5mer/results/{pdb.lower()}",
                    "RFD4_k16": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16/results/{pdb.lower()}",
                    "BoltzGen": ROOT / f"runs/rfdscreening/bbscreening_benchmark/boltzgen/20261117_cyclic_5mer/results/{pdb.lower()}",
                }

            coord_diff = float(np.max(np.abs(heavy_xyz(src_rec) - heavy_xyz(inp_rec)))) if len(src_rec) == len(inp_rec) else 999.0
            if coord_diff > 1e-3:
                reuse_notes.append(f"coord_diff={coord_diff:.4f}")
            if rfd_keys != fresh_keys:
                reuse_notes.append(f"rfd_hot_diff({len(rfd_keys)}vs{len(fresh_keys)})")
            if rfd4_keys != fresh_keys:
                reuse_notes.append(f"rfd4_hot_diff({len(rfd4_keys)}vs{len(fresh_keys)})")
            if int(rep["receptor_internal_breaks"]) > 0 and ptype == "linear":
                reuse_notes.append("linear_internal_breaks")

            rfd_hids = sorted(r["hotspot_id"] for r in h_rfd_rows)
            for arm in ("RFD", "RFD4_k16", "BoltzGen"):
                prov = comp_meta[ptype][arm].get(pdb)
                if not prov:
                    reuse_notes.append(f"{arm}:no_prov")
                    arm_statuses[arm] = "MISSING"
                    continue
                npz_p = Path(prov["original_npz"])
                if not npz_p.exists():
                    reuse_notes.append(f"{arm}:no_npz")
                    arm_statuses[arm] = "MISSING_NPZ"
                    continue
                if not raw_dirs[arm].exists():
                    reuse_notes.append(f"{arm}:no_raw_dir")
                z = np.load(npz_p, allow_pickle=True)
                z_hids = sorted(str(x) for x in z["hotspot_id"])
                shape_ok = (z["rmsd_A"].shape[0] == len(rfd_hids) and z["rmsd_A"].shape[1] == 100)
                n_total_slots = int(z["status"].size)
                n_ok = int(np.sum(z["status"] == "ok"))
                n_geom_pass = int(np.sum(z["geometry_status"] == "passed")) if "geometry_status" in z.files else -1
                if z_hids != rfd_hids or not shape_ok:
                    reuse_notes.append(f"{arm}:npz_mismatch")
                    arm_statuses[arm] = "MISMATCH"
                else:
                    arm_statuses[arm] = f"OK({n_ok}/{n_total_slots},geom={n_geom_pass})"

            reuse_verified = (len(reuse_notes) == 0)
        else:
            reuse_notes.append(f"needs_full_length_compute({hist})")

        action = "REUSE_ALL_3_MODELS" if reuse_verified else "MERLIN_COMPUTE_ALL_3_MODELS"
        rec_len = int(rep["receptor_length_clean"])
        needs_seg = (ptype == "linear" and int(rep["receptor_internal_breaks"]) > 0)
        needs_bb_clean = (float(rep["receptor_backbone_completeness"]) < 1.0)
        is_large = (rec_len >= 500)

        row = {
            "group_id": rep["group_id"],
            "group_size": rep["group_size"],
            "record_id": rid,
            "peptide_type": ptype,
            "pdb_id": pdb,
            "resolution_A": rep["resolution_A"],
            "receptor_chains": rep["receptor_chains"],
            "receptor_length_clean": rec_len,
            "receptor_backbone_completeness": rep["receptor_backbone_completeness"],
            "receptor_coordinate_coverage_min": rep["receptor_coordinate_coverage_min"],
            "receptor_internal_breaks": rep["receptor_internal_breaks"],
            "binding_mode": rep["binding_mode"],
            "peptide_length": rep["peptide_length"],
            "contact_residues_lt5A": rep["contact_residues_lt5A"],
            "valid_5mer_windows": rep["valid_5mer_windows"],
            "hotspots": n_hot,
            "samples_per_model": n_hot * 100,
            "samples_3_models": n_hot * 300,
            "historical_status": hist,
            "reuse_verified": reuse_verified,
            "action": action,
            "rfd_status": arm_statuses.get("RFD", ""),
            "rfd4_k16_status": arm_statuses.get("RFD4_k16", ""),
            "boltzgen_status": arm_statuses.get("BoltzGen", ""),
            "reuse_notes": ";".join(reuse_notes),
            "needs_linear_segmentation": needs_seg,
            "needs_bb_cleanup": needs_bb_clean,
            "large_receptor_ge_500aa": is_large,
            "homopolymer_flag": rep["homopolymer_flag"],
        }
        out_rows.append(row)
        if not reuse_verified:
            merlin_rows.append(row)

        for bucket in (ptype, "total"):
            summary[bucket]["groups"] += 1
            summary[bucket]["total_hotspots"] += n_hot
            if reuse_verified:
                summary[bucket]["reused_targets"] += 1
                summary[bucket]["reused_hotspots"] += n_hot
            else:
                summary[bucket]["recompute_targets"] += 1
                summary[bucket]["recompute_hotspots"] += n_hot
                summary[bucket][f"recompute_{hist.lower()}_targets"] += 1
                summary[bucket][f"recompute_{hist.lower()}_hotspots"] += n_hot
                if needs_seg:
                    summary[bucket]["recompute_with_breaks_targets"] += 1
                if is_large:
                    summary[bucket]["recompute_large_ge500_targets"] += 1

    write_csv(OUT_DIR / "reuse_and_budget_final.csv", out_rows)
    merlin_rows.sort(key=lambda r: (r["peptide_type"], r["historical_status"], r["pdb_id"]))
    write_csv(OUT_DIR / "merlin_recompute_plan.csv", merlin_rows)
    clean_summary = {k: dict(v) for k, v in summary.items()}
    (OUT_DIR / "budget_summary.json").write_text(json.dumps(clean_summary, indent=2) + "\n")

    print("\n=== REUSE & MERLIN BUDGET SUMMARY ===")
    print(json.dumps(clean_summary, indent=2))
    print("\n=== ANY OLD_FL REUSE VERIFICATION FAILURES ===")
    fails = [r for r in out_rows if r["historical_status"] == "OLD_FL" and not r["reuse_verified"]]
    print(f"OLD_FL reuse failures: {len(fails)}")
    for f in fails:
        print("  FAIL:", f["record_id"], f["reuse_notes"])
    print("\n=== LARGE RECEPTORS (>= 500 aa) IN FINAL REPRESENTATIVES ===")
    for r in out_rows:
        if r["large_receptor_ge_500aa"]:
            print(f"  {r['record_id']}: L={r['receptor_length_clean']}aa, hotspots={r['hotspots']}, hist={r['historical_status']}, breaks={r['receptor_internal_breaks']}")


if __name__ == "__main__":
    main()
