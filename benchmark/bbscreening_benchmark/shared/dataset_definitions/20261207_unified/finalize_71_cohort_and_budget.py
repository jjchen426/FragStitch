"""Finalize <=500 aa pre-sampling filter, locked 71-target cohort (50 linear + 21 cyclic), reuse audit, and 32xA800 budget."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import random
import sys

from Bio.Data.PDBData import protein_letters_3to1_extended
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))

from benchmark_common import (
    STANDARD_AA3_TO_AA1,
    backbone_residues,
    choose_hotspot_atoms,
    heavy_atoms,
    heavy_xyz,
    read_structure,
)
from prepare_cyclic import nearest_distances
from receptor_inputs import receptor_sasa

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
REP_CSV = OUT_DIR / "representatives_final.csv"
BUDGET_CSV = OUT_DIR / "reuse_and_budget_final.csv"

SEED = 1729
MAX_POST_CROP_LEN = 500
TARGET_LINEAR_N = 50
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}
HYDROPHOBIC = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}

STRATA_KEYS = [
    ("5-8", "<=300"),
    ("5-8", ">300"),
    ("9-12", "<=300"),
    ("9-12", ">300"),
    ("13-16", "<=300"),
    ("13-16", ">300"),
    ("17-20", "<=300"),
    ("17-20", ">300"),
]

# Explicit cropping rules for the two clean inter-domain hinge exceptions (all other <=500 aa stay full-length;
# all uncroppable >500 aa are excluded pre-sampling).
HINGE_CROPS = {
    "linear_6G5G": {
        "action": "HINGE_CROP_GT500",
        "retained_intervals": [("B", 864, 1291)],
        "domain_source": "Pfam PF07953 + PF07951 / InterPro IPR013320 + IPR013104 (intact H_C = H_CN + H_CC receptor-binding module)",
        "rationale": "Cut at verified translocation/binding hinge I864 (B:864-1291, 428 aa); avoids exposing H_CN-H_CC packing face (cross Ca<=8A=27, <4.5A res pairs=40, exposed hydrophobic=7, minD to peptide=39.28 A, minD to H5=31.66 A, 0/73 prot12 lost).",
    },
    "cyclic_3G5Y": {
        "action": "FAB_ELBOW_CROP_FV",
        "retained_intervals": [("A", 1, 106), ("B", 1, 115)],
        "domain_source": "CATH 2.60.40.10 Fab variable domains Fv (VL A:1-106 + VH B:1-115); exact match to existing cyclic benchmark Fv input",
        "rationale": "Cut at Fab elbow linker between Fv (VL+VH, 221 aa) and constant domains (CL+CH1); cross Ca<=8A=19, <4.5A res pairs=21, exposed hydrophobic=7, minD to peptide=30.04 A, minD to H5=24.43 A, 0/74 prot12 lost; enables 100% reuse of existing 3-model 5-mer & RFD4 3-10mer outputs.",
    },
}

EXCLUDED_GT500_NOTES = {
    "linear_2P1O": "571 aa TIR1 F-box/LRR auxin receptor: single indivisible LRR horseshoe ring (CATH 3.80.10.10, B:46-578 = 533 aa > 500 aa) with <=12 A contacts spanning B:74-555.",
    "linear_3PE4": "695 aa O-GlcNAc transferase: all 5 CATH domains contain direct <=5 A hotspots (1/9/12/3/6 hotspots); uncroppable.",
    "linear_6EJ7": "706 aa Xylosyltransferase 1: <=12 A contacts span A:261-749 across N-term + Branch (PF02485) + Xylo_C (PF12529); keeping <=500 aa forces cutting through Xylo_C core (215 Ca / 261 <4.5A pairs, 40 hydrophobic, 8.45 A from H5).",
    "linear_5E33": "725 aa DPP3 closed clamshell peptidase (PF03571): <=12 A contacts span A:13-674 across both lobes (min single cut = 93 Ca contacts); uncroppable.",
    "linear_4HOM": "902 aa Aminopeptidase N: all 4 CATH domains contain direct <=5 A hotspots (2/30/1/6 hotspots) enclosing the catalytic cavity; uncroppable.",
    "cyclic_4OU3": "902 aa Aminopeptidase N: Domains I, II, IV contain <=12 A contacts (minD 3.15/2.40/7.40 A) and Domain III bridges II-IV with 165 Ca contacts; uncroppable.",
}


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns or list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def pep_len_bin(length: int) -> str:
    if 5 <= length <= 8:
        return "5-8"
    if 9 <= length <= 12:
        return "9-12"
    if 13 <= length <= 16:
        return "13-16"
    if 17 <= length <= 20:
        return "17-20"
    raise ValueError(f"Unexpected peptide length: {length}")


def rec_len_bin(length: int) -> str:
    return "<=300" if length <= 300 else ">300"


def bb_complete(r) -> bool:
    ha = heavy_atoms(r)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def load_rep_clean(rep):
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    rec_model = read_structure(rec_path)[0]
    pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
    pep_res = [r for r in pep_model[rep["peptide_chain"]] if not r.is_water()]
    clean_items = []
    for cid in rec_chains:
        for r in rec_model[cid]:
            if r.is_water() or not (r.name in protein_letters_3to1_extended or r.het_flag == "A"):
                continue
            if bb_complete(r) and r.name in STANDARD_AA3_TO_AA1:
                clean_items.append((cid, r))
    dists = nearest_distances([r for _, r in clean_items], pep_res)
    sasa = receptor_sasa(rec_path, rec_chains, SASA_CFG)
    hot5_mask = np.array([
        (d <= 5.0 and sasa[(cid, r.seqid.num, str(r.seqid.icode).strip())] > 0)
        for (cid, r), d in zip(clean_items, dists)
    ], dtype=bool)
    return clean_items, pep_res, dists, sasa, hot5_mask


def compute_crop_metrics(clean_items, keep_mask: np.ndarray, dists: np.ndarray, hot5_mask: np.ndarray) -> dict:
    ca_xyz = np.asarray([
        [heavy_atoms(r)["CA"].pos.x, heavy_atoms(r)["CA"].pos.y, heavy_atoms(r)["CA"].pos.z]
        for _, r in clean_items
    ])
    kept_idx = np.flatnonzero(keep_mask)
    drop_idx = np.flatnonzero(~keep_mask)
    d_ca = np.linalg.norm(ca_xyz[kept_idx][:, None, :] - ca_xyz[drop_idx][None, :, :], axis=-1)

    ca_pairs = 0
    for ii, ki in enumerate(kept_idx):
        ck = clean_items[ki][0]
        for jj, dj in enumerate(drop_idx):
            if d_ca[ii, jj] <= 8.0:
                if ck == clean_items[dj][0] and abs(int(ki) - int(dj)) <= 4:
                    continue
                ca_pairs += 1

    h_xyz_list = [heavy_xyz([r]) for _, r in clean_items]
    ha_res_pairs = 0
    ha_touch_kept = set()
    for ii, ki in enumerate(kept_idx):
        ck = clean_items[ki][0]
        xk = h_xyz_list[ki]
        for jj in np.flatnonzero(d_ca[ii] <= 15.0):
            dj = int(drop_idx[jj])
            if ck == clean_items[dj][0] and abs(int(ki) - dj) <= 2:
                continue
            dd = np.linalg.norm(xk[:, None, :] - h_xyz_list[dj][None, :, :], axis=-1)
            if np.any(dd < 4.5):
                ha_res_pairs += 1
                ha_touch_kept.add(int(ki))

    exposed_hydro = sum(1 for ki in ha_touch_kept if clean_items[ki][1].name in HYDROPHOBIC)
    hot_xyz = np.vstack([h_xyz_list[i] for i in np.flatnonzero(hot5_mask)])
    drop_xyz = np.vstack([h_xyz_list[i] for i in drop_idx])
    min_drop_h5 = float(cKDTree(hot_xyz).query(drop_xyz, workers=1)[0].min())

    return {
        "kept": int(len(kept_idx)),
        "dropped": int(len(drop_idx)),
        "lost_12A": int(np.sum(dists[drop_idx] <= 12.0)),
        "lost_5A": int(np.sum(dists[drop_idx] <= 5.0)),
        "kept_hot5": int(np.sum(hot5_mask & keep_mask)),
        "total_hot5": int(np.sum(hot5_mask)),
        "cross_ca_le8A": ca_pairs,
        "cross_ha_lt4p5A_res": ha_res_pairs,
        "exposed_hydrophobic": exposed_hydro,
        "min_drop_to_pep_A": round(float(dists[drop_idx].min()), 2),
        "min_drop_to_H5_A": round(min_drop_h5, 2),
    }


def allocate_hamilton_quotas(pop_counts: dict[tuple[str, str], int], target_n: int) -> dict[tuple[str, str], int]:
    total = sum(pop_counts.values())
    exact = {k: target_n * pop_counts[k] / total for k in STRATA_KEYS}
    quotas = {k: math.floor(exact[k]) for k in STRATA_KEYS}
    rem = target_n - sum(quotas.values())
    # Largest fractional remainder, tie-break deterministically by STRATA_KEYS order
    order = sorted(range(len(STRATA_KEYS)), key=lambda idx: (-(exact[STRATA_KEYS[idx]] - quotas[STRATA_KEYS[idx]]), idx))
    for idx in order[:rem]:
        quotas[STRATA_KEYS[idx]] += 1
    assert sum(quotas.values()) == target_n
    for k in STRATA_KEYS:
        assert quotas[k] <= pop_counts[k]
    return quotas


def verify_target_reuse_full(rep, retained_intervals, expected_hotspots: int, comp_meta: dict, hist_maps: dict) -> tuple[bool, bool, str]:
    """Verify exact 3-model 5-mer AND RFD4 3-10mer disk reuse for OLD_FL or 3G5Y Fv."""
    ptype = rep["peptide_type"]
    pdb = rep["pdb_id"].upper()
    pdb_l = pdb.lower()
    rid = rep["record_id"]

    clean_items, pep_res, dists, sasa, hot5_mask = load_rep_clean(rep)
    if retained_intervals is None:
        keep = np.ones(len(clean_items), dtype=bool)
    else:
        keep = np.array([
            any(ch == ic and s <= int(r.seqid.num) <= e for ic, s, e in retained_intervals)
            for ch, r in clean_items
        ], dtype=bool)

    src_kept = [r for (_, r), k in zip(clean_items, keep) if k]
    pep_xyz = heavy_xyz(pep_res)
    fresh_keys = sorted((ch, str(r.seqid.num) + str(r.seqid.icode).strip()) for (ch, r), h in zip(clean_items, hot5_mask) if h)
    fresh_atoms = {
        (ch, str(r.seqid.num) + str(r.seqid.icode).strip()): choose_hotspot_atoms(r, pep_xyz, 5.0)
        for (ch, r), h in zip(clean_items, hot5_mask) if h
    }
    assert len(fresh_keys) == expected_hotspots, f"{rid}: hotspot count mismatch {len(fresh_keys)} vs {expected_hotspots}"

    notes = []
    if ptype == "linear":
        inp_pdb = ROOT / f"runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/{pdb_l}.pdb"
        inp_rec = backbone_residues(read_structure(inp_pdb)[0]["A"])
        h_rfd = hist_maps["lin_rfd"][pdb]
        h_rfd4 = hist_maps["lin_rfd4"][pdb]
        rfd_keys = sorted((r["receptor_chain"], str(r["source_residue"]) + r["source_insertion_code"].strip()) for r in h_rfd)
        rfd4_keys = sorted((r["receptor_chain"], str(r["source_residue"]) + r["source_insertion_code"].strip()) for r in h_rfd4)
        rfd4_atoms = {
            (r["receptor_chain"], str(r["source_residue"]) + r["source_insertion_code"].strip()): (r["hotspot_rule"], r["hotspot_atoms"])
            for r in h_rfd4
        }
        raw_dirs = {
            "RFD": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd/20261116_linear_5mer/results/{pdb_l}",
            "RFD4_k16": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_5mer_bb_ca_tsr_k16/results/{pdb_l}",
            "BoltzGen": ROOT / f"runs/rfdscreening/bbscreening_benchmark/boltzgen/20261116_linear_5mer/results/{pdb_l}",
        }
    else:
        inp_pdb = ROOT / f"runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/{pdb_l}/receptor.pdb"
        inp_m = read_structure(inp_pdb)[0]
        inp_rec = [r for ch in inp_m for r in backbone_residues(ch)]
        h_rfd = hist_maps["cyc_rfd"][pdb]
        h_rfd4 = hist_maps["cyc_rfd4"][pdb]
        rfd_keys = sorted((r["source_chain"], str(r["source_residue"]).strip()) for r in h_rfd)
        rfd4_keys = sorted((r["source_chain"], str(r["source_residue"]).strip()) for r in h_rfd4)
        rfd4_atoms = {
            (r["source_chain"], str(r["source_residue"]).strip()): (r["hotspot_rule"], r["hotspot_atoms"])
            for r in h_rfd4
        }
        raw_dirs = {
            "RFD": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd/20261117_cyclic_5mer/results/{pdb_l}",
            "RFD4_k16": ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16/results/{pdb_l}",
            "BoltzGen": ROOT / f"runs/rfdscreening/bbscreening_benchmark/boltzgen/20261117_cyclic_5mer/results/{pdb_l}",
        }

    coord_diff = float(np.max(np.abs(heavy_xyz(src_kept) - heavy_xyz(inp_rec)))) if len(src_kept) == len(inp_rec) else 999.0
    if coord_diff > 1e-3:
        notes.append(f"coord_diff={coord_diff:.4f}")
    if rfd_keys != fresh_keys:
        notes.append("rfd_hot_keys_diff")
    if rfd4_keys != fresh_keys:
        notes.append("rfd4_hot_keys_diff")
    if rfd4_atoms != fresh_atoms:
        notes.append("rfd4_hot_atoms_diff")

    rfd_hids = sorted(r["hotspot_id"] for r in h_rfd)
    for arm in ("RFD", "RFD4_k16", "BoltzGen"):
        prov = comp_meta[ptype][arm].get(pdb)
        if not prov:
            notes.append(f"{arm}:no_prov")
            continue
        npz_p = Path(prov["original_npz"])
        if not npz_p.exists() or not raw_dirs[arm].exists():
            notes.append(f"{arm}:missing_disk")
            continue
        z = np.load(npz_p, allow_pickle=True)
        z_hids = sorted(str(x) for x in z["hotspot_id"])
        if z_hids != rfd_hids or z["rmsd_A"].shape[:2] != (len(rfd_hids), 100):
            notes.append(f"{arm}:npz_mismatch")

    reuse_5mer = (len(notes) == 0)

    # Check RFD4 3-10mer all 8 lengths
    len_detail = []
    reuse_3_10 = reuse_5mer
    for L in range(3, 11):
        date_tag = "20261122" if L <= 8 else "20261126"
        res_dir = ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/{date_tag}_{ptype}_{L}mer_bb_ca_tsr_k16/results/{pdb_l}"
        files = list(res_dir.rglob("*_generated.cif*")) if res_dir.exists() else []
        exp = expected_hotspots * 100
        if len(files) == exp:
            len_detail.append(f"{L}m:OK({len(files)})")
        else:
            len_detail.append(f"{L}m:FAIL({len(files)}/{exp})")
            reuse_3_10 = False

    detail_str = ";".join(len_detail) if not notes else f"ERR:{';'.join(notes)}|" + ";".join(len_detail)
    return reuse_5mer, reuse_3_10, detail_str


def est_rfd4_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    factor = 1.15 if L_rec >= 600 else 1.0
    return n_hot * (0.50 + 1.00 * factor * (L_tot / 100.0) ** 2)


def est_bg_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    factor = 1.15 if L_rec >= 600 else 1.0
    return n_hot * (0.30 + 0.55 * factor * (L_tot / 100.0) ** 2)


def est_rfd1_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    factor = 1.15 if L_rec >= 500 else 1.0
    return n_hot * (12.0 + 15.5 * factor * (L_tot / 100.0) ** 2)


def main():
    rep_bytes = REP_CSV.read_bytes()
    rep_sha256 = hashlib.sha256(rep_bytes).hexdigest()
    reps = read_csv(REP_CSV)
    budget_map = {r["record_id"]: r for r in read_csv(BUDGET_CSV)}
    assert len(reps) == 114

    # 1. Verify crop plans and post-crop lengths across ALL 114 groups
    audit_rows = []
    post_info = {}
    for rep in reps:
        rid = rep["record_id"]
        L_pre = int(rep["receptor_length_clean"])
        n_hot = int(budget_map[rid]["hotspots"])

        if rid in HINGE_CROPS:
            cfg = HINGE_CROPS[rid]
            clean_items, pep_res, dists, sasa, hot5_mask = load_rep_clean(rep)
            intervals = cfg["retained_intervals"]
            keep = np.array([
                any(ch == ic and s <= int(r.seqid.num) <= e for ic, s, e in intervals)
                for ch, r in clean_items
            ], dtype=bool)
            m = compute_crop_metrics(clean_items, keep, dists, hot5_mask)
            assert m["lost_12A"] == 0 and m["lost_5A"] == 0 and m["kept_hot5"] == n_hot
            L_post = m["kept"]
            eligible = L_post <= MAX_POST_CROP_LEN
            ret_str = ";".join(f"{ic}:{s}-{e}" for ic, s, e in intervals)
            post_info[rid] = {
                "L_pre": L_pre,
                "L_post": L_post,
                "eligible": eligible,
                "action": cfg["action"],
                "retained_regions": ret_str,
                "retained_intervals": intervals,
                "hotspots": n_hot,
            }
            audit_rows.append({
                "record_id": rid,
                "pdb_id": rep["pdb_id"],
                "peptide_type": rep["peptide_type"],
                "length_pre_crop": L_pre,
                "length_post_crop": L_post,
                "eligible_le500": eligible,
                "action": cfg["action"],
                "retained_regions": ret_str,
                "lost_12A": m["lost_12A"],
                "cross_ca_le8A": m["cross_ca_le8A"],
                "cross_ha_lt4p5A_res": m["cross_ha_lt4p5A_res"],
                "exposed_hydrophobic": m["exposed_hydrophobic"],
                "min_drop_to_pep_A": m["min_drop_to_pep_A"],
                "min_drop_to_H5_A": m["min_drop_to_H5_A"],
                "hotspots_5A": n_hot,
                "rationale": cfg["rationale"],
            })
        elif L_pre > MAX_POST_CROP_LEN:
            assert rid in EXCLUDED_GT500_NOTES, f"Unexpected >500 aa target without decision: {rid}"
            post_info[rid] = {
                "L_pre": L_pre,
                "L_post": L_pre,
                "eligible": False,
                "action": "EXCLUDED_GT500_UNCROPPABLE",
                "retained_regions": "",
                "retained_intervals": None,
                "hotspots": n_hot,
            }
            audit_rows.append({
                "record_id": rid,
                "pdb_id": rep["pdb_id"],
                "peptide_type": rep["peptide_type"],
                "length_pre_crop": L_pre,
                "length_post_crop": L_pre,
                "eligible_le500": False,
                "action": "EXCLUDED_GT500_UNCROPPABLE",
                "retained_regions": "",
                "lost_12A": 0,
                "cross_ca_le8A": "",
                "cross_ha_lt4p5A_res": "",
                "exposed_hydrophobic": "",
                "min_drop_to_pep_A": "",
                "min_drop_to_H5_A": "",
                "hotspots_5A": n_hot,
                "rationale": EXCLUDED_GT500_NOTES[rid],
            })
        else:
            post_info[rid] = {
                "L_pre": L_pre,
                "L_post": L_pre,
                "eligible": True,
                "action": "KEEP_FULL_LE500",
                "retained_regions": "FULL",
                "retained_intervals": None,
                "hotspots": n_hot,
            }

    write_csv(OUT_DIR / "gt500_and_fab_crop_audit.csv", audit_rows)

    # 2. Pre-sampling eligible pools
    linear_all = [r for r in reps if r["peptide_type"] == "linear"]
    cyclic_all = [r for r in reps if r["peptide_type"] == "cyclic"]
    linear_elig = [r for r in linear_all if post_info[r["record_id"]]["eligible"]]
    linear_excl = [r for r in linear_all if not post_info[r["record_id"]]["eligible"]]
    cyclic_elig = [r for r in cyclic_all if post_info[r["record_id"]]["eligible"]]
    cyclic_excl = [r for r in cyclic_all if not post_info[r["record_id"]]["eligible"]]

    assert len(linear_elig) == 87 and len(linear_excl) == 5
    assert len(cyclic_elig) == 21 and len(cyclic_excl) == 1

    # Verify pre-crop vs post-crop <=300/>300 bin identity for all 87 eligible linear targets
    for r in linear_elig:
        pi = post_info[r["record_id"]]
        assert rec_len_bin(pi["L_pre"]) == rec_len_bin(pi["L_post"]), f"Bin changed for {r['record_id']}"

    strata_bins = defaultdict(list)
    for r in linear_elig:
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(post_info[r["record_id"]]["L_post"])
        strata_bins[(pb, rb)].append(r)

    pop_counts = {k: len(strata_bins[k]) for k in STRATA_KEYS}
    quotas = allocate_hamilton_quotas(pop_counts, TARGET_LINEAR_N)

    # 3. Deterministic stratified draw (seed = 1729, sorted by group_id ascending)
    rng = random.Random(SEED)
    primary_linear_ids = set()
    strata_report = []
    for k in STRATA_KEYS:
        pb, rb = k
        members = sorted(strata_bins[k], key=lambda x: x["group_id"])
        q = quotas[k]
        chosen = rng.sample(members, q)
        chosen_ids = {c["record_id"] for c in chosen}
        primary_linear_ids.update(chosen_ids)
        strata_report.append({
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "eligible_N": len(members),
            "target_n": q,
            "expected_exact": round(TARGET_LINEAR_N * len(members) / len(linear_elig), 4),
            "sampled_record_ids": [c["record_id"] for c in sorted(chosen, key=lambda x: x["group_id"])],
            "held_out_record_ids": [m["record_id"] for m in members if m["record_id"] not in chosen_ids],
        })
    assert len(primary_linear_ids) == 50

    # Build linear_92_split_v2_le500.csv and primary_71_cohort.csv
    linear_split_rows = []
    primary_71_rows = []
    for r in sorted(linear_all, key=lambda x: x["group_id"]):
        rid = r["record_id"]
        pi = post_info[rid]
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(pi["L_post"])
        if not pi["eligible"]:
            split = "excluded_gt500"
        elif rid in primary_linear_ids:
            split = "primary"
        else:
            split = "held_out"
        row = {
            **r,
            "length_pre_crop": pi["L_pre"],
            "length_post_crop": pi["L_post"],
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "stratum": f"{pb}|{rb}",
            "split": split,
            "hotspots_5A": pi["hotspots"],
        }
        linear_split_rows.append(row)
        if split == "primary":
            primary_71_rows.append(row)

    for r in sorted(cyclic_elig, key=lambda x: x["group_id"]):
        rid = r["record_id"]
        pi = post_info[rid]
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(pi["L_post"])
        primary_71_rows.append({
            **r,
            "length_pre_crop": pi["L_pre"],
            "length_post_crop": pi["L_post"],
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "stratum": f"{pb}|{rb}",
            "split": "primary",
            "hotspots_5A": pi["hotspots"],
        })

    assert len(primary_71_rows) == 71
    write_csv(OUT_DIR / "linear_92_split_v2_le500.csv", linear_split_rows)
    write_csv(OUT_DIR / "primary_71_cohort.csv", primary_71_rows)

    # 4. Cross-type UniProt / family overlap check inside the 71-target cohort
    lin_u = defaultdict(list)
    cyc_u = defaultdict(list)
    for r in primary_71_rows:
        uids = [u.strip() for u in r["receptor_uniprot_ids"].split(";") if u.strip()]
        for u in uids:
            (lin_u if r["peptide_type"] == "linear" else cyc_u)[u].append(r["record_id"])
    cross_overlaps = []
    for u in sorted(set(lin_u) & set(cyc_u)):
        cross_overlaps.append({"uniprot": u, "linear": lin_u[u], "cyclic": cyc_u[u]})

    # 5. Load historical provenance & verify 100% disk reuse for ALL OLD_FL + cyclic_3G5Y in primary 71
    hist_maps = {
        "lin_rfd": defaultdict(list),
        "lin_rfd4": defaultdict(list),
        "cyc_rfd": defaultdict(list),
        "cyc_rfd4": defaultdict(list),
    }
    for row in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv"):
        hist_maps["lin_rfd"][row["complex_id"].upper()].append(row)
    for row in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/hotspots_mapping.csv"):
        hist_maps["lin_rfd4"][row["complex_id"].upper()].append(row)
    for row in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/hotspots_mapping.csv"):
        hist_maps["cyc_rfd"][row["complex_id"].upper()].append(row)
    for row in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_sidechain_fixed_cyclic/inputs/hotspots_mapping.csv"):
        hist_maps["cyc_rfd4"][row["complex_id"].upper()].append(row)

    comp_meta = {}
    for kind in ("linear", "cyclic"):
        d = json.loads((ROOT / f"runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/{kind}/metadata.json").read_text())
        comp_meta[kind] = {arm: {p["target"].upper(): p for p in info["provenance"]} for arm, info in d["arms"].items()}

    budget_rows = []
    reuse_failures = []
    for r in primary_71_rows:
        rid = r["record_id"]
        pi = post_info[rid]
        hist = r["historical_status"]
        n_hot = pi["hotspots"]
        L_post = pi["L_post"]

        reuse_candidate = (hist == "OLD_FL") or (rid == "cyclic_3G5Y")
        if reuse_candidate:
            reuse_5m, reuse_3_10, detail = verify_target_reuse_full(
                r, pi["retained_intervals"], n_hot, comp_meta, hist_maps
            )
            if not (reuse_5m and reuse_3_10):
                reuse_failures.append({"record_id": rid, "reuse_5mer": reuse_5m, "reuse_3_10mer": reuse_3_10, "detail": detail})
        else:
            reuse_5m, reuse_3_10, detail = False, False, ""

        need_5m = not reuse_5m
        need_3_10 = not reuse_3_10
        rfd4_5m_h = est_rfd4_a800_min(L_post, n_hot, 5) / 60.0 if need_5m else 0.0
        bg_5m_h = est_bg_a800_min(L_post, n_hot, 5) / 60.0 if need_5m else 0.0
        rfd1_5m_h = est_rfd1_a800_min(L_post, n_hot, 5) / 60.0 if need_5m else 0.0
        rfd4_all8_h = (
            sum(est_rfd4_a800_min(L_post, n_hot, lp) for lp in range(3, 11)) / 60.0
            if need_3_10 else 0.0
        )

        budget_rows.append({
            "group_id": r["group_id"],
            "record_id": rid,
            "pdb_id": r["pdb_id"],
            "peptide_type": r["peptide_type"],
            "resolution_A": r["resolution_A"],
            "receptor_chains": r["receptor_chains"],
            "binding_mode": r["binding_mode"],
            "peptide_length": r["peptide_length"],
            "length_pre_crop": pi["L_pre"],
            "length_post_crop": L_post,
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "n_breaks": r["receptor_internal_breaks"],
            "needs_bb_cleanup": float(r["receptor_backbone_completeness"]) < 1.0,
            "homopolymer_flag": r["homopolymer_flag"],
            "hotspots_5A": n_hot,
            "historical_status": hist,
            "reuse_3model_5mer": reuse_5m,
            "reuse_rfd4_3_10mer": reuse_3_10,
            "reuse_check_detail": detail,
            "est_rfd4_5mer_a800h": round(rfd4_5m_h, 2),
            "est_bg_5mer_a800h": round(bg_5m_h, 2),
            "est_rfd1_5mer_a800h": round(rfd1_5m_h, 2),
            "est_rfd4_3_10mer_a800h": round(rfd4_all8_h, 2),
        })

    write_csv(OUT_DIR / "primary_71_reuse_and_budget.csv", budget_rows)

    def agg(rows, label):
        rfd4_5 = sum(x["est_rfd4_5mer_a800h"] for x in rows)
        bg_5 = sum(x["est_bg_5mer_a800h"] for x in rows)
        rfd1_5 = sum(x["est_rfd1_5mer_a800h"] for x in rows)
        rfd4_8 = sum(x["est_rfd4_3_10mer_a800h"] for x in rows)
        return {
            "label": label,
            "targets": len(rows),
            "hotspots_total": sum(x["hotspots_5A"] for x in rows),
            "reused_5mer_targets": sum(1 for x in rows if x["reuse_3model_5mer"]),
            "reused_5mer_hotspots": sum(x["hotspots_5A"] for x in rows if x["reuse_3model_5mer"]),
            "reused_rfd4_3_10_targets": sum(1 for x in rows if x["reuse_rfd4_3_10mer"]),
            "recompute_targets": sum(1 for x in rows if not x["reuse_3model_5mer"]),
            "recompute_hotspots": sum(x["hotspots_5A"] for x in rows if not x["reuse_3model_5mer"]),
            "recompute_with_breaks": sum(1 for x in rows if (not x["reuse_3model_5mer"]) and int(x["n_breaks"]) > 0),
            "recompute_gt300aa": sum(1 for x in rows if (not x["reuse_3model_5mer"]) and int(x["length_post_crop"]) > 300),
            "max_length_post_crop": max(int(x["length_post_crop"]) for x in rows),
            "a800h_rfd4_5mer": round(rfd4_5, 1),
            "a800h_bg_5mer": round(bg_5, 1),
            "a800h_rfd1_5mer": round(rfd1_5, 1),
            "a800h_rfd4_3_10mer_all8": round(rfd4_8, 1),
            "a800h_rfd4_7extra_lengths": round(rfd4_8 - rfd4_5, 1),
            "a800h_all_combined": round(bg_5 + rfd1_5 + rfd4_8, 1),
            "wall32_rfd4_5mer_h": round(rfd4_5 / 28.0, 1),
            "wall32_bg_5mer_h": round(bg_5 / 28.0, 1),
            "wall32_rfd1_5mer_days": round(rfd1_5 / (29.0 * 24.0), 2),
            "wall32_rfd4_3_10mer_days": round(rfd4_8 / (28.0 * 24.0), 2),
            "wall32_all_combined_days": round((bg_5 + rfd1_5 + rfd4_8) / (28.5 * 24.0), 2),
        }

    lin_b = [x for x in budget_rows if x["peptide_type"] == "linear"]
    cyc_b = [x for x in budget_rows if x["peptide_type"] == "cyclic"]

    def describe_split(rows):
        return {
            "count": len(rows),
            "old_fl": sum(1 for r in rows if r["historical_status"] == "OLD_FL"),
            "old_crop": sum(1 for r in rows if r["historical_status"] == "OLD_CROP"),
            "new": sum(1 for r in rows if r["historical_status"] == "NEW"),
            "with_internal_breaks": sum(1 for r in rows if int(r["receptor_internal_breaks"]) > 0),
            "homopolymer_flagged": [r["pdb_id"] for r in rows if r["homopolymer_flag"]],
            "gt_300aa_post_crop": sum(1 for r in rows if int(r["length_post_crop"]) > 300),
            "max_post_crop_aa": max(int(r["length_post_crop"]) for r in rows) if rows else 0,
            "hotspots_5A_sum": sum(int(r["hotspots_5A"]) for r in rows),
            "peptide_bins": dict(Counter(r["peptide_length_bin"] for r in rows)),
        }

    lin_prim = [r for r in linear_split_rows if r["split"] == "primary"]
    lin_hold = [r for r in linear_split_rows if r["split"] == "held_out"]
    lin_excl_rows = [r for r in linear_split_rows if r["split"] == "excluded_gt500"]
    cyc_prim = [r for r in primary_71_rows if r["peptide_type"] == "cyclic"]

    manifest = {
        "parent_table": str(REP_CSV.relative_to(ROOT)),
        "parent_table_sha256": rep_sha256,
        "python_version": platform.python_version(),
        "rng_algorithm": "random.Random(seed).sample(sorted_members, quota) [MT19937, without replacement]",
        "seed": SEED,
        "post_crop_length_cap_aa": MAX_POST_CROP_LEN,
        "hinge_crops": {k: {"action": v["action"], "retained_regions": post_info[k]["retained_regions"], "length_pre_crop": post_info[k]["L_pre"], "length_post_crop": post_info[k]["L_post"]} for k, v in HINGE_CROPS.items()},
        "excluded_gt500_linear": [r["record_id"] for r in lin_excl_rows],
        "excluded_gt500_cyclic": [r["record_id"] for r in cyclic_excl],
        "eligible_pool_counts": {"linear": len(linear_elig), "cyclic": len(cyclic_elig), "total": len(linear_elig) + len(cyclic_elig)},
        "quota_rounding_rule": "Hamilton largest-remainder method; tie-break by STRATA_KEYS order",
        "sort_key_within_stratum": "group_id ascending",
        "strata_report": strata_report,
        "primary_cohort_counts": {
            "linear_groups": len(lin_prim),
            "cyclic_groups": len(cyc_prim),
            "total_complex_groups": len(primary_71_rows),
            "cross_type_uniprot_overlaps": cross_overlaps,
            "deduplicated_cross_type_families": len(primary_71_rows) - len(cross_overlaps),
        },
        "balance_summary": {
            "linear_primary_50": describe_split(lin_prim),
            "linear_held_out_37": describe_split(lin_hold),
            "linear_excluded_gt500_5": describe_split(lin_excl_rows),
            "cyclic_primary_21": describe_split(cyc_prim),
        },
    }
    (OUT_DIR / "cohort_71_sampling_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")

    budget_summary = {
        "linear_50": agg(lin_b, "linear_50"),
        "cyclic_21": agg(cyc_b, "cyclic_21"),
        "primary_71_total": agg(budget_rows, "primary_71_total"),
        "reused_targets_list": {
            "linear": [x["pdb_id"] for x in lin_b if x["reuse_3model_5mer"]],
            "cyclic": [f"{x['pdb_id']}({x['crop_action']})" for x in cyc_b if x["reuse_3model_5mer"]],
        },
        "reuse_failures": reuse_failures,
        "cross_type_uniprot_overlaps": cross_overlaps,
        "deduplicated_cross_type_families": len(primary_71_rows) - len(cross_overlaps),
    }
    (OUT_DIR / "primary_71_budget_summary.json").write_text(json.dumps(budget_summary, indent=2, ensure_ascii=False) + "\n")

    print("=== STRATA QUOTAS (87 ELIGIBLE LINEAR -> 50) ===")
    for sr in strata_report:
        print(f"  {sr['peptide_length_bin']:5s} | {sr['receptor_length_bin']:5s} : eligible={sr['eligible_N']:2d}, exact={sr['expected_exact']:6.3f} -> n={sr['target_n']:2d}")
    print("\n=== PRIMARY 71 COHORT SUMMARY ===")
    print(json.dumps(manifest["primary_cohort_counts"], indent=2, ensure_ascii=False))
    print("\n=== BALANCE SUMMARY ===")
    print(json.dumps(manifest["balance_summary"], indent=2, ensure_ascii=False))
    print("\n=== BUDGET & REUSE SUMMARY ===")
    print(json.dumps(budget_summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
