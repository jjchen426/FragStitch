"""Verify domain crop zero-loss constraints, 5-mer & RFD4 3-10mer reuse for primary 72 cohort, and exact 32xA800 budget."""

from __future__ import annotations

from collections import defaultdict
import csv
import json
from pathlib import Path
import sys

from Bio.Data.PDBData import protein_letters_3to1_extended
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))

from benchmark_common import STANDARD_AA3_TO_AA1, heavy_atoms, read_structure
from prepare_cyclic import nearest_distances
from receptor_inputs import receptor_sasa

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}

# Locked domain crop plan for all 18 >300 aa targets in primary 72 cohort.
# Format: record_id -> {action, retained_ranges (list of (chain, start_auth, end_auth) inclusive, or None for full),
#                       domain_source, rationale}
DOMAIN_CROP_PLAN = {
    "linear_6G5G": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("B", 1075, 1291)],
        "domain_source": "Pfam PF07951 (Toxin_R_bind_C) / InterPro IPR013104 (H_CC beta-trefoil)",
        "rationale": "Retain intact C-terminal receptor-binding domain H_CC (B:1075-1291, 217 aa); drop distal H_N + H_CN domains (minD=25.79 A, 0/73 prot12 lost).",
    },
    "cyclic_3G5Y": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("A", 1, 107), ("B", 1, 116)],
        "domain_source": "CATH 2.60.40.10 (3g5yA01 VL 1-107, 3g5yB01 VH 1-116)",
        "rationale": "Retain intact Fab variable domains VL+VH (223 aa); drop constant domains CL+CH1 (minD=30.04 A, cross Ca<=8A only 5/9).",
    },
    "linear_4PD1": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("A", 321, 341), ("A", 498, 736)],
        "domain_source": "CATH 3.40.980.10 (321-341,498-655) + 2.40.340.10 (656-736)",
        "rationale": "Retain two peptide-contacting Gephyrin E-domain CATH folds (248 aa); drop contiguous distal subdomains 342-497 (CATH 3.90.105.10 + 2.170.190.11, minD=15.02 A, cross Ca<=8A=26).",
    },
    "cyclic_5GRD": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("A", 1, 181), ("B", 275, 373)],
        "domain_source": "CATH 3.30.500.10 (5grdA01 MHC alpha1-alpha2 1-181) + 2.60.40.10 (5grdB00 beta2m)",
        "rationale": "Retain MHC alpha1-alpha2 groove (181 aa) + beta2m (99 aa, contains B:330 at 10.88 A and B:334 at 9.11 A <=12 A); drop alpha3 domain A:182-274 (minD=15.40 A, cross Ca<=8A=5 on chain A).",
    },
    "linear_4A2A": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("A", 7, 84), ("A", 172, 390)],
        "domain_source": "CATH 3.30.420.40 + 3.90.640.10; drop autonomous inserted domain 1C CATH 3.30.1490.110 / Pfam PF02491 (85-171)",
        "rationale": "Drop inserted bacterial SHS2 domain 1C (A:85-171, 87 aa, minD=15.23 A, cross Ca<=8A=39); retain intact ATPase core + peptide-binding subdomain 2 (285 aa, 100% of 69 prot12).",
    },
    "cyclic_5JZU": {
        "action": "DOMAIN_CROP",
        "retained_intervals": [("A", 95, 429)],
        "domain_source": "InterPro IPR011990 (proximal TPR 100-225) + CATH 2.60.120.330 (oxygenase 234-429); drop distal TPR PF13432 / IPR011990 (1-94)",
        "rationale": "Drop N-terminal distal TPR repeat A:1-94 (94 aa, cross Ca<=8A=11, minD=15.29 A); retain proximal TPR + catalytic domain A:95-429 (335 aa, 100% of 165 prot12).",
    },
    "cyclic_3WNF": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 3.30.420.10 (homodimer of two single-domain 152-153 aa integrase cores)",
        "rationale": "Cross-homodimer interface; both single-domain chains directly contact peptide (A: 8 hotspots, B: 7 hotspots).",
    },
    "linear_4C5A": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "InterPro IPR005905 (compact 306 aa D-Ala-D-Ala ligase globular fold)",
        "rationale": "Only 306 aa; both N-term (1-84) and C-term (85-110,184-306) domains have <=12 A contacts and middle subdomain (111-183) is tightly packed (50 Ca contacts).",
    },
    "linear_5ONP": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 3.10.170.10 (6-154) + 1.10.390.10 (155-315) Thermolysin",
        "rationale": "Both CATH domains directly contact peptide (12 and 8 5A hotspots); stays full-length 316 aa and preserves OLD_FL reuse.",
    },
    "cyclic_4IB5": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 3.30.200.20 (N-lobe 25-115) + 1.10.510.10 (C-lobe+N-tail 7-24,116-331) CK2alpha kinase core",
        "rationale": "Tightly coupled 331 aa protein kinase catalytic core (54-94 cross-lobe Ca<=8A contacts; N-tail 7-24 packs directly onto N-lobe); kept intact to preserve kinase fold.",
    },
    "linear_2FGR": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 2.40.160.10 (single 332 aa 16-stranded beta-barrel porin)",
        "rationale": "Indivisible single beta-barrel domain (min cut = 136 Ca contacts).",
    },
    "linear_2R7G": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 1.10.472.10 (Rb A-box 380-563 + B-box 564-785)",
        "rationale": "Both cyclin-like boxes directly contact peptide (19 and 8 5A hotspots).",
    },
    "cyclic_5CO5": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 2.70.170.10 (AChBP homodimer, two single-domain 206-207 aa subunits)",
        "rationale": "Cross-homodimer pocket; both single-domain subunits directly bind peptide (D: 17 hotspots, I: 14 hotspots).",
    },
    "linear_4GQ6": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "Pfam PF05053 / InterPro IPR007747 (single 467 aa Menin alpha-helical scaffold)",
        "rationale": "Single continuous scaffold wrapping peptide across A:38-423 (139 prot12).",
    },
    "linear_3PE4": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 5 domains (1.25.40.10 x2 + 3.40.50.11380 + 3.30.720.150 + 3.40.50.2000) O-GlcNAc transferase",
        "rationale": "All 5 CATH domains have direct <=5 A hotspots (1, 9, 12, 3, 6 hotspots respectively); none can be removed.",
    },
    "linear_5E33": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "Pfam PF03571 / InterPro IPR039461 (M49 clamshell peptidase DPP3)",
        "rationale": "Closed clamshell enclosing buried peptide with <=12 A contacts spanning A:13-674 (min cut = 93 Ca contacts).",
    },
    "linear_4HOM": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 4 domains (2.60.40.1730 + 1.10.390.10 + 2.60.40.1910 + 1.25.50.20) Aminopeptidase N",
        "rationale": "All 4 CATH domains have direct <=5 A hotspots (2, 30, 1, 6 hotspots) enclosing the internal catalytic cavity.",
    },
    "cyclic_4OU3": {
        "action": "KEEP_FULL",
        "retained_intervals": None,
        "domain_source": "CATH 4 domains (2.60.40.1730 + 1.10.390.10 + 2.60.40.1910 + 1.25.50.20) Aminopeptidase N",
        "rationale": "Domains I, II, IV all contain <=12 A protected residues (minD=3.15, 2.40, 7.40 A); Domain III bridges II-IV with 165 Ca contacts, so intact 902 aa fold is preserved.",
    },
}


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows, columns=None):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns or list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def bb_complete(r):
    ha = heavy_atoms(r)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def check_rfd4_3_10mer_reuse(ptype: str, pdb_id: str, expected_hotspots: int) -> tuple[bool, dict]:
    """Verify whether all 8 RFD4 lengths (3..10 mer) exist with exact 100*expected_hotspots samples on disk."""
    pdb_lower = pdb_id.lower()
    per_len = {}
    all_ok = True
    for L in range(3, 11):
        date_tag = "20261122" if L <= 8 else "20261126"
        run_dir = ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/{date_tag}_{ptype}_{L}mer_bb_ca_tsr_k16"
        res_dir = run_dir / "results" / pdb_lower
        if not res_dir.exists():
            per_len[L] = "missing_dir"
            all_ok = False
            continue
        files = list(res_dir.rglob("*_generated.cif*"))
        expected = expected_hotspots * 100
        if len(files) == expected:
            per_len[L] = f"OK({len(files)})"
        else:
            per_len[L] = f"COUNT_MISMATCH({len(files)}/{expected})"
            all_ok = False
    return all_ok, per_len


def est_rfd4_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    # Calibrated directly against 8xA800-SXM4-80GB 20261126 linear+cyclic 10-mer logs:
    # t(L) = 0.50 + 1.00 * (L/100)^2 A800-min/hotspot; +15% batch-reduction penalty for L >= 600
    factor = 1.15 if L_rec >= 600 else 1.0
    return n_hot * (0.50 + 1.00 * factor * (L_tot / 100.0) ** 2)


def est_bg_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    factor = 1.15 if L_rec >= 600 else 1.0
    return n_hot * (0.30 + 0.55 * factor * (L_tot / 100.0) ** 2)


def est_rfd1_a800_min(L_rec: int, n_hot: int, L_pep: int = 5) -> float:
    L_tot = L_rec + L_pep
    # Calibrated against 20261117 cyclic 588 hotspots = 908 GPU-h (with gpu_packing):
    # t(L) = 12.0 + 15.5 * (L/100)^2 A800-min/hotspot; +15% loss of packing at L >= 500
    factor = 1.15 if L_rec >= 500 else 1.0
    return n_hot * (12.0 + 15.5 * factor * (L_tot / 100.0) ** 2)


def main():
    primary = read_csv(OUT_DIR / "primary_72_cohort.csv")
    assert len(primary) == 72

    crop_audit_rows = []
    budget_rows = []

    for r in primary:
        rid = r["record_id"]
        ptype = r["peptide_type"]
        pdb = r["pdb_id"].upper()
        L_pre = int(r["receptor_length_clean"])
        n_hot = int(r["hotspots_5A_pre_crop"])
        hist = r["historical_status"]

        if L_pre > 300:
            plan = DOMAIN_CROP_PLAN[rid]
            rec_path = ROOT / r["source_receptor_path"]
            pep_path = ROOT / r["source_peptide_path"]
            rec_chains = r["receptor_chains"].split(";")
            rec_model = read_structure(rec_path)[0]
            pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
            pep_res = [res for res in pep_model[r["peptide_chain"]] if not res.is_water()]

            clean_items = []
            for cid in rec_chains:
                for res in rec_model[cid]:
                    if res.is_water() or not (res.name in protein_letters_3to1_extended or res.het_flag == "A"):
                        continue
                    if bb_complete(res) and res.name in STANDARD_AA3_TO_AA1:
                        clean_items.append((cid, res))

            dists = nearest_distances([res for _, res in clean_items], pep_res)
            sasa = receptor_sasa(rec_path, rec_chains, SASA_CFG)

            if plan["retained_intervals"] is None:
                keep = np.ones(len(clean_items), dtype=bool)
                retained_str = ";".join(
                    f"{c}:{clean_items[i0][1].seqid.num}-{clean_items[i1][1].seqid.num}"
                    for c in rec_chains
                    for i0, i1 in [(
                        next(i for i, (ch, _) in enumerate(clean_items) if ch == c),
                        len(clean_items) - 1 - next(i for i, (ch, _) in enumerate(reversed(clean_items)) if ch == c),
                    )]
                )
            else:
                intervals = plan["retained_intervals"]
                keep = np.array([
                    any(ch == ic and s <= int(res.seqid.num) <= e for ic, s, e in intervals)
                    for ch, res in clean_items
                ], dtype=bool)
                retained_str = ";".join(f"{ic}:{s}-{e}" for ic, s, e in intervals)

            L_post = int(keep.sum())
            lost_12 = int(np.sum((~keep) & (dists <= 12.0)))
            lost_5 = int(np.sum((~keep) & (dists <= 5.0)))
            min_del_d = round(float(dists[~keep].min()), 2) if np.any(~keep) else None
            # Re-verify SASA>0 & <=5A hotspots inside kept region
            kept_hot5 = sum(
                1 for (ch, res), d, k in zip(clean_items, dists, keep)
                if k and d <= 5.0 and sasa[(ch, res.seqid.num, str(res.seqid.icode).strip())] > 0
            )
            assert lost_12 == 0, f"{rid}: lost {lost_12} residues within 12 A!"
            assert lost_5 == 0, f"{rid}: lost {lost_5} residues within 5 A!"
            assert kept_hot5 == n_hot, f"{rid}: kept_hot5={kept_hot5} != n_hot={n_hot}"

            crop_audit_rows.append({
                "record_id": rid,
                "pdb_id": pdb,
                "peptide_type": ptype,
                "receptor_chains": r["receptor_chains"],
                "binding_mode": r["binding_mode"],
                "historical_status": hist,
                "length_pre_crop": L_pre,
                "length_post_crop": L_post,
                "length_saved": L_pre - L_post,
                "action": plan["action"],
                "retained_regions": retained_str,
                "min_deleted_dist_A": "" if min_del_d is None else min_del_d,
                "lost_within_12A": lost_12,
                "hotspots_5A": kept_hot5,
                "domain_source": plan["domain_source"],
                "rationale": plan["rationale"],
            })
        else:
            L_post = L_pre
            plan = {"action": "NO_CROP_LE300", "retained_intervals": None}

        # Check reuse for OLD_FL targets (must be uncropped!)
        reuse_5mer = False
        reuse_rfd4_3_10 = False
        rfd4_3_10_detail = ""
        if hist == "OLD_FL" and r["reuse_verified_5A_full_length"] == "True" and L_post == L_pre:
            reuse_5mer = True
            reuse_rfd4_3_10, detail = check_rfd4_3_10mer_reuse(ptype, pdb, n_hot)
            rfd4_3_10_detail = ";".join(f"{k}m:{v}" for k, v in detail.items())

        need_compute = not reuse_5mer
        need_rfd4_3_10_compute = not reuse_rfd4_3_10

        rfd4_5m_h = est_rfd4_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        bg_5m_h = est_bg_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        rfd1_5m_h = est_rfd1_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        rfd4_all8_h = (
            sum(est_rfd4_a800_min(L_post, n_hot, lp) for lp in range(3, 11)) / 60.0
            if need_rfd4_3_10_compute else 0.0
        )

        budget_rows.append({
            "group_id": r["group_id"],
            "record_id": rid,
            "pdb_id": pdb,
            "peptide_type": ptype,
            "resolution_A": r["resolution_A"],
            "receptor_chains": r["receptor_chains"],
            "peptide_length": r["peptide_length"],
            "length_pre_crop": L_pre,
            "length_post_crop": L_post,
            "crop_action": plan["action"],
            "n_breaks": r["receptor_internal_breaks"],
            "hotspots_5A": n_hot,
            "historical_status": hist,
            "reuse_3model_5mer": reuse_5mer,
            "reuse_rfd4_3_10mer": reuse_rfd4_3_10,
            "rfd4_3_10mer_check": rfd4_3_10_detail,
            "est_rfd4_5mer_a800h": round(rfd4_5m_h, 2),
            "est_bg_5mer_a800h": round(bg_5m_h, 2),
            "est_rfd1_5mer_a800h": round(rfd1_5m_h, 2),
            "est_rfd4_3_10mer_a800h": round(rfd4_all8_h, 2),
        })

    crop_audit_rows.sort(key=lambda x: (0 if x["action"] == "DOMAIN_CROP" else 1, -x["length_pre_crop"], x["record_id"]))
    write_csv(OUT_DIR / "domain_crop_plan_18_targets.csv", crop_audit_rows)
    write_csv(OUT_DIR / "primary_72_reuse_and_budget.csv", budget_rows)

    # Aggregate summary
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
            "a800h_rfd4_5mer": round(rfd4_5, 1),
            "a800h_bg_5mer": round(bg_5, 1),
            "a800h_rfd1_5mer": round(rfd1_5, 1),
            "a800h_rfd4_3_10mer_all8": round(rfd4_8, 1),
            "a800h_rfd4_7extra_lengths": round(rfd4_8 - rfd4_5, 1),
            "a800h_all_combined": round(bg_5 + rfd1_5 + rfd4_8, 1),
            # 32 x A800 wall hours assuming 88% parallel efficiency (~28.2 effective GPUs)
            "wall32_rfd4_5mer_h": round(rfd4_5 / 28.0, 1),
            "wall32_bg_5mer_h": round(bg_5 / 28.0, 1),
            "wall32_rfd1_5mer_days": round(rfd1_5 / (29.0 * 24.0), 2),
            "wall32_rfd4_3_10mer_days": round(rfd4_8 / (28.0 * 24.0), 2),
            "wall32_all_combined_days": round((bg_5 + rfd1_5 + rfd4_8) / (28.5 * 24.0), 2),
        }

    lin_rows = [x for x in budget_rows if x["peptide_type"] == "linear"]
    cyc_rows = [x for x in budget_rows if x["peptide_type"] == "cyclic"]
    giant4 = [x for x in budget_rows if x["length_post_crop"] >= 600]
    non_giant = [x for x in budget_rows if x["length_post_crop"] < 600]

    summary = {
        "linear_50": agg(lin_rows, "linear_50"),
        "cyclic_22": agg(cyc_rows, "cyclic_22"),
        "primary_72_total": agg(budget_rows, "primary_72_total"),
        "breakdown_4_giant_ge600aa": agg(giant4, "4_giant_ge600aa (3PE4,5E33,4HOM,4OU3)"),
        "breakdown_68_under_500aa": agg(non_giant, "68_targets_under_500aa"),
        "rfd4_3_10_reuse_failures": [
            {"record_id": x["record_id"], "check": x["rfd4_3_10mer_check"]}
            for x in budget_rows if x["reuse_3model_5mer"] and not x["reuse_rfd4_3_10mer"]
        ],
    }
    (OUT_DIR / "primary_72_budget_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
