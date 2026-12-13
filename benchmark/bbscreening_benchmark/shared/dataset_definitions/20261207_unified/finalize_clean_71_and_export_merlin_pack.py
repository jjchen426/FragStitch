"""Finalize Astra-reviewed structural exclusions (A+B+C<8A), resample 76->50 linear + 21 cyclic = 71 targets,
verify 100% disk reuse & 32xA800 Merlin budget, and export the self-contained UNCROPPED CIF dataset pack.

Run with chembio python:
  /home/junjiechen/miniforge3/envs/chembio/bin/python -u finalize_clean_71_and_export_merlin_pack.py
"""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import platform
import random
import shutil
import subprocess
import sys

from Bio.Data.PDBData import protein_letters_3to1_extended
import gemmi
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
BENCH_SCRIPTS = ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
sys.path.insert(0, str(BENCH_SCRIPTS))
sys.path.insert(0, str(HERE))

from benchmark_common import (
    STANDARD_AA3_TO_AA1,
    backbone_residues,
    choose_hotspot_atoms,
    heavy_atoms,
    heavy_xyz,
    make_mmcif_document,
    read_structure,
)
from prepare_cyclic import nearest_distances, peptide_edges, residue_label
from receptor_inputs import receptor_sasa
from reference import native_runs
import finalize_71_cohort_and_budget as f71

DEDUP_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
PACK_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261208_unified_71_merlin_pack"
RCSB_CACHE = DEDUP_DIR / "rcsb_cif_cache"
EXISTING_RCSB_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/_work/dataset_supplement/rcsb_cif"
CACERT = "/home/junjiechen/miniforge3/envs/chembio/ssl/cacert.pem"

SEED = 1729
MAX_POST_CROP_LEN = 500
TARGET_LINEAR_N = 50
BREAK_EXCLUDE_DIST_A = 8.0
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}

# Astra-confirmed structural-biology pre-sampling hard exclusions (A + B + C<8.0A).
# Class C (<8.0 A internal breaks) is ALSO computed programmatically and asserted to match.
EXCL_CLASS_A = {
    "linear_4C5A": "Class_A_covalent_expression_tag: ENLYFQGA is receptor N-term TEV cleavage expression tag (-7..0) covalently bonded to A:MET1.N (1.336 A peptide bond); not an independent peptide ligand.",
}

EXCL_CLASS_B = {
    "linear_5EFI": "Class_B_stripped_covalent_anchor: mouse CD1d + p99p lipopeptide; peptide C:LYS7 covalently attached to stripped C16 palmitoyl lipid (PLM, 1.4 A, 17 heavy atoms) anchoring in lipid groove; obligate beta-2m subunit (99 aa) also stripped.",
    "linear_4X3O": "Class_B_stripped_covalent_anchor: Sirt2 + 5-mer PKKTG; peptide C:LYS9 covalently attached to stripped 49-atom myristoyl-ADPR intermediate (3Y0, 1.3 A) driving recognition.",
    "linear_5GGP": "Class_B_stripped_covalent_anchor: POMGnT1 lectin domain + 5-mer TPTPV; peptide C:THR4 covalently attached to stripped O-mannosyl-GlcNAc glycan (MAN-NAG, 1.4 A) driving recognition.",
    "linear_5WYI": "Class_B_stripped_covalent_anchor: Yaf9 YEATS domain + H3K122suc; peptide E:LYS1 covalently succinylated (SIN, 1.4 A, stripped); also has 24-aa missing receptor loop B:119-144 at 4.04 A from peptide.",
    "linear_5N22": "Class_B_stripped_covalent_anchor: xEco2 acetyltransferase + K106-CoA conjugate; peptide E:LYS106 covalently linked to stripped 52-atom CoA bisubstrate (8HB, 1.4 A); also has 9-aa missing receptor loop A:611-621 at 2.88 A from peptide.",
}

# Diagnostic tags for retained targets (Astra-confirmed: keep in eligible pool and stratify in reporting).
DIAGNOSTIC_TAGS_MANUAL = {
    "linear_2CCH": ["class_D_missing_partner:CDK2_missing_and_Nterm_gammaATP_probe_in_deposited_entry(12/12_pep_res_contact_CyclinA2_2.8-4.2A)"],
    "linear_5NJC": ["class_D_missing_partner:TldE_PmbA_heterodimer_partner_missing(6/6_pep_res_contact_TldD_2.8-3.8A)"],
    "linear_1YFN": ["class_D_composite_interface:primary_chainA_24_contacts_secondary_chainC_10_contacts_in_deposited_entry"],
    "linear_4NUU": ["class_D_composite_interface:primary_chainA_16_contacts_secondary_chainB_5_contacts_in_deposited_entry"],
    "linear_6F0W": ["class_C_distal_break_9p8A", "nonstd_rec_CSO235_and_nearby_noncovalent_OGA_Mn_3p6_4p5A"],
    "linear_1YY6": ["class_C_distal_break_9p8A"],
    "cyclic_5H5Q": ["distal_incomplete_backbone:A:CYS73_missing_O_24p29A_from_pep(kept_in_CIF_filtered_at_model_prep)"],
    "cyclic_5XN3": ["distal_incomplete_backbone:A:GLY221_missing_C_O_38p06A_from_pep(kept_in_CIF_filtered_at_model_prep)"],
    "cyclic_3G5Y": ["fab_elbow_fv_crop_reused:A:1-106;B:1-115(221aa_reused_from_disk;archived_CIF_is_uncropped_429aa)"],
    "linear_6G5G": ["hinge_crop_gt500:B:864-1291(428aa_intact_HC_module)"],
}

DISTAL_INCOMPLETE_MAP = {
    "cyclic_5H5Q": "A:CYS73(missing=O,dist_to_pep=24.29A)",
    "cyclic_5XN3": "A:GLY221(missing=C,O,dist_to_pep=38.06A)",
}


def inspect_internal_breaks(rep) -> list[dict]:
    """Detect C(i)-N(i+1) > 2.0 A breaks on backbone-complete standard receptor residues and measure
    unrounded minimum heavy-atom distance from visible break-flanking residues (res_i, res_{i+1}) to native peptide."""
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    pep_chain = rep["peptide_chain"]

    rec_m = read_structure(rec_path)[0]
    pep_m = rec_m if pep_path == rec_path else read_structure(pep_path)[0]
    pep_res = [r for r in pep_m[pep_chain] if not r.is_water() and r.name in STANDARD_AA3_TO_AA1]
    pep_xyz = heavy_xyz(pep_res)

    clean_rec = []
    for cid in rec_chains:
        for res in rec_m[cid]:
            if res.is_water() or res.name not in STANDARD_AA3_TO_AA1:
                continue
            ha = heavy_atoms(res)
            if all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O")):
                clean_rec.append((cid, res))

    breaks = []
    for i in range(len(clean_rec) - 1):
        c1, r1 = clean_rec[i]
        c2, r2 = clean_rec[i + 1]
        if c1 != c2:
            continue
        cn = float(heavy_atoms(r1)["C"].pos.dist(heavy_atoms(r2)["N"].pos))
        if cn > 2.0:
            flank_xyz = heavy_xyz([r1, r2])
            min_d = float(np.sqrt(np.min(np.sum((flank_xyz[:, None] - pep_xyz[None]) ** 2, axis=-1))))
            seq_gap = max(0, int(r2.seqid.num) - int(r1.seqid.num) - 1)
            breaks.append({
                "chain": c1,
                "left": f"{r1.name}{residue_label(r1)}",
                "right": f"{r2.name}{residue_label(r2)}",
                "cn_A": cn,
                "seq_gap": seq_gap,
                "flank_heavy_min_dist_A": min_d,
            })
    return breaks


def ensure_rcsb_cif(pdb_id: str) -> Path:
    RCSB_CACHE.mkdir(parents=True, exist_ok=True)
    dst = RCSB_CACHE / f"{pdb_id.lower()}.cif"
    if dst.exists() and dst.stat().st_size > 1000:
        return dst
    local_src = EXISTING_RCSB_DIR / f"{pdb_id.lower()}.cif"
    if local_src.exists() and local_src.stat().st_size > 1000:
        dst.write_bytes(local_src.read_bytes())
        return dst
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz"
    res = subprocess.run(["curl", "--cacert", CACERT, "-fsSL", url], capture_output=True, timeout=60, check=True)
    dst.write_bytes(gzip.decompress(res.stdout))
    return dst


def export_uncropped_complex_cif(rep, out_cif: Path) -> dict:
    """Build and write a 100% UNCROPPED mmCIF from exact benchmark source coordinates (zero cropping,
    preserving original author chain IDs, residue numbers, insertion codes, all non-water residues,
    and viewer/AtomWorks-readable _chem_comp.type via mmcif.make_mmcif_document)."""
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    pep_chain = rep["peptide_chain"]
    if pep_chain in set(rec_chains):
        raise ValueError(f"{rep['record_id']}: peptide chain {pep_chain} collides with receptor chains {rec_chains}")

    rec_st = read_structure(rec_path)
    rec_model = rec_st[0]
    pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]

    out_st = gemmi.Structure()
    out_st.name = rep["pdb_id"].upper()
    out_st.cell = rec_st.cell
    out_st.spacegroup_hm = rec_st.spacegroup_hm
    out_model = gemmi.Model("1")

    chain_residue_counts = {}
    all_chain_specs = [(cid, rec_model[cid]) for cid in rec_chains] + [(pep_chain, pep_model[pep_chain])]
    for cid, src_chain in all_chain_specs:
        new_chain = gemmi.Chain(cid)
        kept_res = 0
        for res in src_chain:
            if res.is_water():
                continue
            new_res = gemmi.Residue()
            new_res.name = res.name
            new_res.seqid = res.seqid
            new_res.subchain = cid
            new_res.het_flag = "A"
            new_res.entity_type = gemmi.EntityType.Polymer
            # Preserve all distinct (atom.name, atom.altloc) records (including legitimate A/B altlocs),
            # while deduplicating malformed identical (name, altloc) duplicates such as 5XN3 A:LEU23 CD2.
            seen_key = {}
            ordered_keys = []
            for atom in res:
                key = (atom.name, atom.altloc)
                if key not in seen_key:
                    seen_key[key] = atom.clone()
                    ordered_keys.append(key)
                elif atom.occ > seen_key[key].occ:
                    seen_key[key] = atom.clone()
            for key in ordered_keys:
                new_res.add_atom(seen_key[key])
            new_chain.add_residue(new_res)
            kept_res += 1
        out_model.add_chain(new_chain)
        chain_residue_counts[cid] = kept_res

    out_st.add_model(out_model)
    out_st.setup_entities()
    for ch in out_st[0]:
        ent = out_st.get_entity_of(ch.whole())
        if ent is not None:
            ent.full_sequence = [r.name for r in ch]
    for idx, ent in enumerate(out_st.entities, 1):
        ent.name = str(idx)
    out_st.assign_label_seq_id()

    out_cif.parent.mkdir(parents=True, exist_ok=True)
    make_mmcif_document(out_st).write_file(str(out_cif))

    # Immediate read-back coordinate verification (< 1e-3 A)
    reloaded = read_structure(out_cif)[0]
    max_diff = 0.0
    for cid, src_chain in all_chain_specs:
        src_res = [r for r in src_chain if not r.is_water()]
        dst_res = [r for r in reloaded[cid] if not r.is_water()]
        assert len(src_res) == len(dst_res), f"{rep['record_id']} chain {cid}: len mismatch {len(src_res)} vs {len(dst_res)}"
        for r1, r2 in zip(src_res, dst_res):
            assert r1.name == r2.name and r1.seqid == r2.seqid, f"{rep['record_id']} {cid}: residue id mismatch"
            a1 = heavy_atoms(r1)
            a2 = heavy_atoms(r2)
            assert set(a1.keys()) == set(a2.keys()), f"{rep['record_id']} {cid} {r1.seqid}: atom set mismatch"
            for an in a1:
                max_diff = max(max_diff, float(a1[an].pos.dist(a2[an].pos)))
    assert max_diff < 1e-3, f"{rep['record_id']}: CIF round-trip coord diff {max_diff:.6f} A"
    return {
        "chain_residue_counts": chain_residue_counts,
        "roundtrip_max_diff_A": round(max_diff, 6),
    }


def check_raw_rcsb_parity(rep, raw_cif: Path) -> str:
    """Record whether benchmark coordinates match raw RCSB CIF directly (<0.01 A) or reflect cyclic_targets curation."""
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    pep_chain = rep["peptide_chain"]

    pm_rec = read_structure(rec_path)[0]
    pm_pep = pm_rec if pep_path == rec_path else read_structure(pep_path)[0]
    cm = read_structure(raw_cif)[0]

    rec_maxd = 0.0
    rec_matched = 0
    rec_total = 0
    for rc in rec_chains:
        p_cas = {(res.seqid.num, str(res.seqid.icode).strip()): res["CA"][0].pos for res in pm_rec[rc] if "CA" in res}
        rec_total += len(p_cas)
        if rc in [c.name for c in cm]:
            c_cas = {(res.seqid.num, str(res.seqid.icode).strip()): res["CA"][0].pos for res in cm[rc] if "CA" in res}
            for k, v in p_cas.items():
                if k in c_cas:
                    rec_matched += 1
                    rec_maxd = max(rec_maxd, float(v.dist(c_cas[k])))
    p_pep_cas = [res["CA"][0].pos for res in pm_pep[pep_chain] if "CA" in res]
    pep_maxd = 999.0
    pep_raw_chain = ""
    for c in cm:
        c_cas = [res["CA"][0].pos for res in c.get_polymer() if "CA" in res]
        if len(c_cas) >= len(p_pep_cas) and p_pep_cas:
            md = max(min(float(p.dist(q)) for q in c_cas) for p in p_pep_cas)
            if md < pep_maxd:
                pep_maxd = md
                pep_raw_chain = c.name

    if rec_matched == rec_total and rec_maxd < 0.01 and pep_maxd < 0.01:
        return f"exact_match(<0.01A,raw_pep_chain={pep_raw_chain})"
    return f"curated_source_differs_from_raw_rcsb(rec_match={rec_matched}/{rec_total},rec_maxCA={rec_maxd:.3f}A,raw_pep_chain={pep_raw_chain},pep_maxCA={pep_maxd:.3f}A)"


def segment_retained_receptor(clean_items, keep_mask: np.ndarray):
    """Split retained receptor residues into physical segments using chain boundary OR C(i)-N(i+1) > 2.0 A,
    identical to prepare_cyclic.retained_segments."""
    segments, current = [], []
    for idx, ((chain, res), selected) in enumerate(zip(clean_items, keep_mask)):
        continuous = bool(current) and current[-1][0] == idx - 1 and clean_items[idx - 1][0] == chain
        if continuous:
            cn = float(heavy_atoms(clean_items[idx - 1][1])["C"].pos.dist(heavy_atoms(res)["N"].pos))
            continuous = cn <= 2.0
        if not selected or not continuous:
            if current:
                segments.append(current)
                current = []
        if selected:
            current.append((idx, res))
    if current:
        segments.append(current)
    return segments


def main():
    rep_bytes = f71.REP_CSV.read_bytes()
    rep_sha256 = hashlib.sha256(rep_bytes).hexdigest()
    reps = f71.read_csv(f71.REP_CSV)
    budget_map = {r["record_id"]: r for r in f71.read_csv(f71.BUDGET_CSV)}
    assert len(reps) == 114, f"Expected 114 representatives, got {len(reps)}"

    # 1. Audit length cap (<=500 aa) + internal breaks + structural-biology exclusions across ALL 114 groups
    post_info = {}
    breaks_map = {}
    struct_excl_reason = {}
    struct_excl_class = {}

    for rep in reps:
        rid = rep["record_id"]
        L_pre = int(rep["receptor_length_clean"])
        n_hot = int(budget_map[rid]["hotspots"])
        breaks = inspect_internal_breaks(rep)
        breaks_map[rid] = breaks

        if rid in f71.HINGE_CROPS:
            cfg = f71.HINGE_CROPS[rid]
            clean_items, pep_res, dists, sasa, hot5_mask = f71.load_rep_clean(rep)
            intervals = cfg["retained_intervals"]
            keep = np.array([
                any(ch == ic and s <= int(r.seqid.num) <= e for ic, s, e in intervals)
                for ch, r in clean_items
            ], dtype=bool)
            m = f71.compute_crop_metrics(clean_items, keep, dists, hot5_mask)
            assert m["lost_12A"] == 0 and m["lost_5A"] == 0 and m["kept_hot5"] == n_hot
            L_post = m["kept"]
            eligible_le500 = L_post <= MAX_POST_CROP_LEN
            ret_str = ";".join(f"{ic}:{s}-{e}" for ic, s, e in intervals)
            post_info[rid] = {
                "L_pre": L_pre, "L_post": L_post, "eligible_le500": eligible_le500,
                "action": cfg["action"], "retained_regions": ret_str,
                "retained_intervals": intervals, "hotspots": n_hot,
            }
        elif L_pre > MAX_POST_CROP_LEN:
            assert rid in f71.EXCLUDED_GT500_NOTES
            post_info[rid] = {
                "L_pre": L_pre, "L_post": L_pre, "eligible_le500": False,
                "action": "EXCLUDED_GT500_UNCROPPABLE", "retained_regions": "",
                "retained_intervals": None, "hotspots": n_hot,
            }
        else:
            post_info[rid] = {
                "L_pre": L_pre, "L_post": L_pre, "eligible_le500": True,
                "action": "KEEP_FULL_LE500", "retained_regions": "FULL",
                "retained_intervals": None, "hotspots": n_hot,
            }

        # Apply Astra-confirmed structural exclusions on <=500 aa pool
        if post_info[rid]["eligible_le500"]:
            if rid in EXCL_CLASS_A:
                struct_excl_class[rid] = "excluded_struct_A_expression_tag"
                struct_excl_reason[rid] = EXCL_CLASS_A[rid]
            elif rid in EXCL_CLASS_B:
                struct_excl_class[rid] = "excluded_struct_B_stripped_covalent_anchor"
                struct_excl_reason[rid] = EXCL_CLASS_B[rid]
            else:
                near_b = [b for b in breaks if b["flank_heavy_min_dist_A"] < BREAK_EXCLUDE_DIST_A]
                if near_b:
                    desc = "; ".join(
                        f"{b['chain']}:{b['left']}-{b['right']}(CN={b['cn_A']:.2f}A,gap={b['seq_gap']}aa,minD={b['flank_heavy_min_dist_A']:.4f}A)"
                        for b in near_b
                    )
                    struct_excl_class[rid] = "excluded_struct_C_interface_break_lt8A"
                    struct_excl_reason[rid] = f"Class_C_break_lt8A: receptor internal chain break visible flanking residues <8.0 A from native peptide: {desc}."

    # Assert exact expected structural exclusion counts: 1 (A) + 5 (B) + 5 (C) = 11 linear, 0 cyclic
    lin_all = [r for r in reps if r["peptide_type"] == "linear"]
    cyc_all = [r for r in reps if r["peptide_type"] == "cyclic"]
    lin_le500 = [r for r in lin_all if post_info[r["record_id"]]["eligible_le500"]]
    cyc_le500 = [r for r in cyc_all if post_info[r["record_id"]]["eligible_le500"]]
    lin_clean_76 = [r for r in lin_le500 if r["record_id"] not in struct_excl_class]
    cyc_clean_21 = [r for r in cyc_le500 if r["record_id"] not in struct_excl_class]

    assert len(lin_le500) == 87 and len(cyc_le500) == 21
    assert len(lin_clean_76) == 76, f"Expected 76 clean eligible linear, got {len(lin_clean_76)}"
    assert len(cyc_clean_21) == 21, f"Expected 21 clean eligible cyclic, got {len(cyc_clean_21)}"
    assert set(struct_excl_class.keys()) == {
        "linear_4C5A", "linear_5EFI", "linear_4X3O", "linear_5GGP", "linear_5WYI", "linear_5N22",
        "linear_5T0K", "linear_2R7G", "linear_4ODK", "linear_3FP2", "linear_6FBK",
    }

    # 2. Stratified Hamilton allocation & locked seed=1729 draw (76 -> 50 linear)
    strata_bins = defaultdict(list)
    for r in lin_clean_76:
        pb = f71.pep_len_bin(int(r["peptide_length"]))
        rb = f71.rec_len_bin(post_info[r["record_id"]]["L_post"])
        strata_bins[(pb, rb)].append(r)
    pop_counts = {k: len(strata_bins[k]) for k in f71.STRATA_KEYS}
    quotas = f71.allocate_hamilton_quotas(pop_counts, TARGET_LINEAR_N)

    rng = random.Random(SEED)
    primary_lin_ids = set()
    strata_report = []
    for k in f71.STRATA_KEYS:
        pb, rb = k
        members = sorted(strata_bins[k], key=lambda x: x["group_id"])
        q = quotas[k]
        chosen = rng.sample(members, q)
        chosen_ids = {c["record_id"] for c in chosen}
        primary_lin_ids.update(chosen_ids)
        strata_report.append({
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "eligible_N": len(members),
            "target_n": q,
            "expected_exact": round(TARGET_LINEAR_N * len(members) / len(lin_clean_76), 4),
            "sampled_record_ids": [c["record_id"] for c in sorted(chosen, key=lambda x: x["group_id"])],
            "held_out_record_ids": [m["record_id"] for m in members if m["record_id"] not in chosen_ids],
        })
    assert len(primary_lin_ids) == 50

    # 3. Build selection_audit.csv (all 114 deduplicated representatives) & primary_71 list
    selection_audit_rows = []
    primary_71_reps = []
    for r in sorted(reps, key=lambda x: (0 if x["peptide_type"] == "linear" else 1, x["group_id"])):
        rid = r["record_id"]
        pi = post_info[rid]
        pb = f71.pep_len_bin(int(r["peptide_length"]))
        rb = f71.rec_len_bin(pi["L_post"])
        skey = (pb, rb)
        if not pi["eligible_le500"]:
            split = "excluded_gt500"
            excl_stage = "excluded_gt500"
            excl_reason = f71.EXCLUDED_GT500_NOTES[rid]
        elif rid in struct_excl_class:
            split = "excluded_structural"
            excl_stage = struct_excl_class[rid]
            excl_reason = struct_excl_reason[rid]
        elif r["peptide_type"] == "cyclic":
            split = "primary"
            excl_stage = "none"
            excl_reason = ""
        elif rid in primary_lin_ids:
            split = "primary"
            excl_stage = "none"
            excl_reason = ""
        else:
            split = "held_out"
            excl_stage = "none"
            excl_reason = ""

        dtags = list(DIAGNOSTIC_TAGS_MANUAL.get(rid, []))
        if r["homopolymer_flag"]:
            dtags.append(r["homopolymer_flag"])
        blist = breaks_map[rid]
        if blist and split in ("primary", "held_out"):
            b_summary = ";".join(
                f"{b['chain']}:{b['left']}-{b['right']}(CN={b['cn_A']:.2f}A,gap={b['seq_gap']}aa,minD={b['flank_heavy_min_dist_A']:.2f}A)"
                for b in blist
            )
            if not any(t.startswith("class_C_distal_break") for t in dtags):
                dtags.append(f"distal_breaks_ge8A:{len(blist)}")
        else:
            b_summary = ";".join(
                f"{b['chain']}:{b['left']}-{b['right']}(CN={b['cn_A']:.2f}A,gap={b['seq_gap']}aa,minD={b['flank_heavy_min_dist_A']:.2f}A)"
                for b in blist
            )

        selection_audit_rows.append({
            "target_id": rid,
            "group_id": r["group_id"],
            "group_size": r["group_size"],
            "pdb_id": r["pdb_id"],
            "peptide_type": r["peptide_type"],
            "resolution_A": r["resolution_A"],
            "receptor_chains": r["receptor_chains"],
            "receptor_uniprot_ids": r["receptor_uniprot_ids"],
            "peptide_chain": r["peptide_chain"],
            "peptide_length": r["peptide_length"],
            "peptide_sequence": r["peptide_sequence"],
            "length_pre_crop": pi["L_pre"],
            "length_post_crop": pi["L_post"],
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "hotspots_5A": pi["hotspots"],
            "historical_status": r["historical_status"],
            "eligible_le500": pi["eligible_le500"],
            "eligible_structural_clean": pi["eligible_le500"] and (rid not in struct_excl_class),
            "exclusion_stage": excl_stage,
            "exclusion_reason": excl_reason,
            "n_internal_breaks": len(blist),
            "internal_breaks_detail": b_summary,
            "diagnostic_tags": "; ".join(dtags),
            "stratum": f"{pb}|{rb}",
            "stratum_eligible_N": pop_counts[skey] if r["peptide_type"] == "linear" else "",
            "stratum_quota_n": quotas[skey] if r["peptide_type"] == "linear" else "",
            "split": split,
        })
        if split == "primary":
            primary_71_reps.append(r)

    assert len(primary_71_reps) == 71

    # 4. Cross-type UniProt overlap check on final 71 cohort
    lin_u, cyc_u = defaultdict(list), defaultdict(list)
    for r in primary_71_reps:
        for u in [u.strip() for u in r["receptor_uniprot_ids"].split(";") if u.strip()]:
            (lin_u if r["peptide_type"] == "linear" else cyc_u)[u].append(r["record_id"])
    cross_overlaps = [{"uniprot": u, "linear": lin_u[u], "cyclic": cyc_u[u]} for u in sorted(set(lin_u) & set(cyc_u))]

    # 5. Load historical provenance & verify 100% disk reuse across ALL reuse candidates in final 71
    hist_maps = {"lin_rfd": defaultdict(list), "lin_rfd4": defaultdict(list), "cyc_rfd": defaultdict(list), "cyc_rfd4": defaultdict(list)}
    for row in f71.read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv"):
        hist_maps["lin_rfd"][row["complex_id"].upper()].append(row)
    for row in f71.read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/hotspots_mapping.csv"):
        hist_maps["lin_rfd4"][row["complex_id"].upper()].append(row)
    for row in f71.read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/hotspots_mapping.csv"):
        hist_maps["cyc_rfd"][row["complex_id"].upper()].append(row)
    for row in f71.read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_sidechain_fixed_cyclic/inputs/hotspots_mapping.csv"):
        hist_maps["cyc_rfd4"][row["complex_id"].upper()].append(row)
    comp_meta = {}
    for kind in ("linear", "cyclic"):
        d = json.loads((ROOT / f"runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/{kind}/metadata.json").read_text())
        comp_meta[kind] = {arm: {p["target"].upper(): p for p in info["provenance"]} for arm, info in d["arms"].items()}

    # Clean PACK_DIR before fresh export
    if PACK_DIR.exists():
        shutil.rmtree(PACK_DIR)
    (PACK_DIR / "structures").mkdir(parents=True, exist_ok=True)
    (PACK_DIR / "raw_rcsb_cif").mkdir(parents=True, exist_ok=True)

    # 6. Export ALL 71 UNCROPPED CIFs + raw RCSB CIFs + exact reference hotspots/windows/work units
    manifest_rows = []
    hotspots_ref_rows = []
    windows_ref_rows = []
    work_unit_rows = []
    budget_rows = []
    reuse_failures = []
    boundary_lt_vs_le_diffs = []
    audit_by_id = {row["target_id"]: row for row in selection_audit_rows}

    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXY"
    for rep in primary_71_reps:
        rid = rep["record_id"]
        pid = rep["pdb_id"].upper()
        pid_l = pid.lower()
        ptype = rep["peptide_type"]
        pi = post_info[rid]
        n_hot = pi["hotspots"]
        L_pre = pi["L_pre"]
        L_post = pi["L_post"]
        hist = rep["historical_status"]
        blist = breaks_map[rid]

        # Export UNCROPPED benchmark complex CIF
        rel_struct_cif = f"structures/{rid}/{pid_l}.cif"
        cif_info = export_uncropped_complex_cif(rep, PACK_DIR / rel_struct_cif)

        # Copy cyclic cyclization metadata JSON if cyclic
        rel_cyc_json = ""
        cyclization_type = "LINEAR"
        backbone_cyclic = False
        closure_cn_A = ""
        if ptype == "cyclic":
            src_json = ROOT / f"dataset/cyclic_targets/{pid}/{pid}.json"
            assert src_json.exists(), f"Missing cyclic JSON: {src_json}"
            rel_cyc_json = f"structures/{rid}/{pid_l}.json"
            shutil.copy2(src_json, PACK_DIR / rel_cyc_json)
            cmeta = json.loads(src_json.read_text())
            cyclization_type = cmeta["cyclic_peptide"]["cyclization_type"]
            backbone_cyclic = "BB" in cyclization_type.split("+")

        # Fetch & archive untouched raw RCSB mmCIF
        raw_src = ensure_rcsb_cif(pid)
        rel_raw_cif = f"raw_rcsb_cif/{pid_l}.cif"
        shutil.copy2(raw_src, PACK_DIR / rel_raw_cif)
        raw_parity = check_raw_rcsb_parity(rep, raw_src)

        # Verify disk reuse (ONLY when OLD_FL with 0 breaks OR cyclic_3G5Y Fv)
        reuse_candidate = (hist == "OLD_FL" and len(blist) == 0) or (rid == "cyclic_3G5Y")
        if reuse_candidate:
            reuse_5m, reuse_3_10, reuse_det = f71.verify_target_reuse_full(
                rep, pi["retained_intervals"], n_hot, comp_meta, hist_maps
            )
            if not (reuse_5m and reuse_3_10):
                reuse_failures.append({"target_id": rid, "reuse_5m": reuse_5m, "reuse_3_10": reuse_3_10, "detail": reuse_det})
        else:
            reuse_5m, reuse_3_10, reuse_det = False, False, ""

        reuse_status = "reused_local_all4" if (reuse_5m and reuse_3_10) else "recompute_on_merlin"

        # Compute exact hotspots, physical segments (C-N <= 2.0 A), and native 5-mer windows on exported UNCROPPED CIF!
        # Read back from exported CIF to guarantee 100% consistency with packaged files.
        exp_cif_path = PACK_DIR / rel_struct_cif
        rec_chains = rep["receptor_chains"].split(";")
        pep_chain = rep["peptide_chain"]
        exp_m = read_structure(exp_cif_path)[0]
        pep_res = [r for r in exp_m[pep_chain] if not r.is_water() and r.name in STANDARD_AA3_TO_AA1]
        clean_items = []
        for cid in rec_chains:
            for r in exp_m[cid]:
                if r.is_water() or r.name not in STANDARD_AA3_TO_AA1:
                    continue
                if f71.bb_complete(r):
                    clean_items.append((cid, r))
        assert len(clean_items) == L_pre, f"{rid}: clean receptor len mismatch {len(clean_items)} vs {L_pre}"

        # SASA on complete uncropped receptor from exported CIF
        sasa = receptor_sasa(exp_cif_path, rec_chains, SASA_CFG)
        dists = nearest_distances([r for _, r in clean_items], pep_res)
        pep_dists = nearest_distances(pep_res, [r for _, r in clean_items])
        pep_xyz = heavy_xyz(pep_res)

        # Check <5.0 vs <=5.0 peptide boundary difference at full float precision
        lt5 = [i for i, d in enumerate(pep_dists) if float(d) < 5.0]
        le5 = [i for i, d in enumerate(pep_dists) if float(d) <= 5.0]
        if lt5 != le5:
            boundary_lt_vs_le_diffs.append({"target_id": rid, "lt5": lt5, "le5": le5})

        # Retain mask for model input (ALL 50 Merlin recompute targets are FULL; only reused cyclic_3G5Y is Fv)
        if pi["retained_intervals"] is None:
            keep = np.ones(len(clean_items), dtype=bool)
        else:
            keep = np.array([
                any(ch == ic and s <= int(r.seqid.num) <= e for ic, s, e in pi["retained_intervals"])
                for ch, r in clean_items
            ], dtype=bool)
        assert int(np.sum(keep)) == L_post

        segments = segment_retained_receptor(clean_items, keep)
        assert len(segments) <= len(alphabet)
        seg_defs = []
        idx_to_model = {}
        for seg_chain_id, seg in zip(alphabet, segments):
            seg_defs.append({
                "chain": seg_chain_id,
                "length": len(seg),
                "source_chain": clean_items[seg[0][0]][0],
                "source_start": residue_label(seg[0][1]),
                "source_end": residue_label(seg[-1][1]),
            })
            for pos_1, (orig_idx, _) in enumerate(seg, 1):
                idx_to_model[orig_idx] = (seg_chain_id, pos_1)
        seg_json = json.dumps(seg_defs)

        hot_order = 0
        for orig_idx, ((sc, res), dist_A) in enumerate(zip(clean_items, dists)):
            if not keep[orig_idx]:
                continue
            icode = str(res.seqid.icode).strip()
            sasa_val = float(sasa[(sc, res.seqid.num, icode)])
            if float(dist_A) <= 5.0 and sasa_val > 0.0:
                hot_order += 1
                rule, atoms = choose_hotspot_atoms(res, pep_xyz, 5.0)
                absent = [] if atoms == "ALL" else [a for a in atoms.split(",") if a not in heavy_atoms(res)]
                in_ch, in_pos = idx_to_model[orig_idx]
                hid = f"A{orig_idx + 1}" if (ptype == "linear" and len(segments) == 1) else f"{sc}{residue_label(res).replace('-', 'm')}"
                hotspots_ref_rows.append({
                    "target_id": rid,
                    "pdb_id": pid,
                    "peptide_type": ptype,
                    "hotspot_order": hot_order,
                    "hotspot_id": hid,
                    "source_chain": sc,
                    "source_residue": res.seqid.num,
                    "source_insertion_code": icode,
                    "residue_name": res.name,
                    "amino_acid": STANDARD_AA3_TO_AA1[res.name],
                    "distance_A": round(float(dist_A), 6),
                    "sasa_A2": round(sasa_val, 6),
                    "hotspot_rule": rule,
                    "hotspot_atoms": atoms,
                    "missing_hotspot_atoms": ";".join(absent),
                    "input_chain": in_ch,
                    "input_residue": in_pos,
                    "n_input_segments": len(segments),
                    "segments_json": seg_json,
                    "reuse_status": reuse_status,
                })
        assert hot_order == n_hot, f"{rid}: hotspot count on exported CIF {hot_order} != expected {n_hot}"

        # Native 5-mer windows (unified <= 5.0 A peptide interface denominator)
        edges, close_d = peptide_edges(pep_res, backbone_cyclic)
        if ptype == "cyclic":
            closure_cn_A = round(float(close_d), 3)
        iface_mask = [float(d) <= 5.0 for d in pep_dists]
        win_count = 0
        for indices in native_runs(len(pep_res), edges, 5):
            if any(iface_mask[i] for i in indices):
                win_count += 1
                windows_ref_rows.append({
                    "target_id": rid,
                    "pdb_id": pid,
                    "peptide_type": ptype,
                    "window_id": f"{rid}_w{indices[0] + 1}",
                    "indices_0based": ";".join(str(i) for i in indices),
                    "sequence": "".join(STANDARD_AA3_TO_AA1[pep_res[i].name] for i in indices),
                    "wraps_backbone_closure": bool(indices[-1] < indices[0]),
                })

        # Compute budget & work units (4 protocols)
        need_compute = not (reuse_5m and reuse_3_10)
        rfd4_5m_h = f71.est_rfd4_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        bg_5m_h = f71.est_bg_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        rfd1_5m_h = f71.est_rfd1_a800_min(L_post, n_hot, 5) / 60.0 if need_compute else 0.0
        rfd4_all8_h = sum(f71.est_rfd4_a800_min(L_post, n_hot, lp) for lp in range(3, 11)) / 60.0 if need_compute else 0.0

        local_reuse_paths = {
            "rfd4_5mer": f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_{ptype}_5mer_bb_ca_tsr_k16/results/{pid_l}",
            "boltzgen_5mer": f"runs/rfdscreening/bbscreening_benchmark/boltzgen/{'20261116' if ptype == 'linear' else '20261117'}_{ptype}_5mer/results/{pid_l}",
            "rfd1_5mer": f"runs/rfdscreening/bbscreening_benchmark/rfd/{'20261116' if ptype == 'linear' else '20261117'}_{ptype}_5mer/results/{pid_l}",
            "rfd4_3_10mer": f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_{ptype}_{{3..8}}mer_bb_ca_tsr_k16 + 20261126_{ptype}_{{9,10}}mer_bb_ca_tsr_k16 /results/{pid_l}",
        }
        proto_specs = [
            ("rfd4_5mer", 5, n_hot * 100, rfd4_5m_h, "seed=42;100/hot;receptor_coordinate_atoms=backbone;bb_ca_tsr_k=16;medium/front_loaded"),
            ("boltzgen_5mer", 5, n_hot * 100, bg_5m_h, "seed=42;100/hot;sampling_steps=500;recycling_steps=3"),
            ("rfd1_5mer", 5, n_hot * 100, rfd1_5m_h, "seed=42;100/hot;T=50;single_seed_stream_per_hotspot"),
            ("rfd4_3_10mer_7extra", "3,4,6,7,8,9,10", n_hot * 100 * 7, rfd4_all8_h - rfd4_5m_h, "seed=42;100/hot/length;7_non5mer_lengths_paired_with_rfd4_5mer"),
        ]
        for proto, plen, exp_samp, gpu_h, pnote in proto_specs:
            work_unit_rows.append({
                "target_id": rid,
                "pdb_id": pid,
                "peptide_type": ptype,
                "protocol": proto,
                "peptide_lengths": str(plen),
                "hotspots_5A": n_hot,
                "expected_samples": exp_samp,
                "receptor_length_model": L_post,
                "n_input_segments": len(segments),
                "action": "reused_local" if not need_compute else "recompute_on_merlin",
                "est_a800_gpu_hours": round(gpu_h, 2),
                "local_reuse_path": local_reuse_paths.get(proto.replace("_7extra", ""), "") if not need_compute else "",
                "protocol_params": pnote,
                "reason": "verified_0.000A_0breaks_exact_hotspots_100pct_samples" if not need_compute else f"merlin_full_length({hist})",
            })

        budget_rows.append({
            "group_id": rep["group_id"],
            "target_id": rid,
            "pdb_id": pid,
            "peptide_type": ptype,
            "resolution_A": rep["resolution_A"],
            "receptor_chains": rep["receptor_chains"],
            "binding_mode": rep["binding_mode"],
            "peptide_length": rep["peptide_length"],
            "length_pre_crop": L_pre,
            "length_post_crop": L_post,
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "n_breaks": len(blist),
            "n_input_segments": len(segments),
            "hotspots_5A": n_hot,
            "historical_status": hist,
            "reuse_3model_5mer": reuse_5m,
            "reuse_rfd4_3_10mer": reuse_3_10,
            "est_rfd4_5mer_a800h": round(rfd4_5m_h, 2),
            "est_bg_5mer_a800h": round(bg_5m_h, 2),
            "est_rfd1_5mer_a800h": round(rfd1_5m_h, 2),
            "est_rfd4_3_10mer_a800h": round(rfd4_all8_h, 2),
        })

        arow = audit_by_id[rid]
        manifest_rows.append({
            "target_id": rid,
            "group_id": rep["group_id"],
            "pdb_id": pid,
            "peptide_type": ptype,
            "cyclization_type": cyclization_type,
            "backbone_cyclic": backbone_cyclic,
            "closure_CN_distance_A": closure_cn_A,
            "resolution_A": rep["resolution_A"],
            "receptor_uniprot_ids": rep["receptor_uniprot_ids"],
            "receptor_chains": rep["receptor_chains"],
            "peptide_chain": pep_chain,
            "binding_mode": rep["binding_mode"],
            "peptide_length": rep["peptide_length"],
            "peptide_sequence": rep["peptide_sequence"],
            "native_interface_residues_le5A": int(sum(iface_mask)),
            "native_5mer_windows": win_count,
            "receptor_length_uncropped_all_res": sum(cif_info["chain_residue_counts"][c] for c in rec_chains),
            "receptor_length_clean_bb": L_pre,
            "receptor_length_model": L_post,
            "crop_action": pi["action"],
            "retained_regions": pi["retained_regions"],
            "n_internal_breaks": len(blist),
            "n_input_segments": len(segments),
            "segments_json": seg_json,
            "internal_breaks_detail": arow["internal_breaks_detail"],
            "distal_incomplete_backbone_residues": DISTAL_INCOMPLETE_MAP.get(rid, ""),
            "diagnostic_tags": arow["diagnostic_tags"],
            "stratum": arow["stratum"],
            "hotspots_5A": n_hot,
            "historical_status": hist,
            "reuse_status": reuse_status,
            "merlin_compute_required": need_compute,
            "uncropped_cif_relpath": rel_struct_cif,
            "cyclic_json_relpath": rel_cyc_json,
            "raw_rcsb_cif_relpath": rel_raw_cif,
            "raw_rcsb_coordinate_parity": raw_parity,
            "cif_roundtrip_max_diff_A": cif_info["roundtrip_max_diff_A"],
        })

    assert len(reuse_failures) == 0, f"Reuse failures detected: {reuse_failures}"
    assert len(boundary_lt_vs_le_diffs) == 0, f"5.0A boundary diffs detected: {boundary_lt_vs_le_diffs}"

    # Verify Merlin recompute targets require ZERO cropping!
    merlin_targets = [r["target_id"] for r in manifest_rows if r["merlin_compute_required"]]
    cropped_merlin = [r["target_id"] for r in manifest_rows if r["merlin_compute_required"] and r["crop_action"] != "KEEP_FULL_LE500"]
    assert len(cropped_merlin) == 0, f"Unexpected cropped Merlin targets: {cropped_merlin}"

    # 7. Write all tabular & YAML/JSON deliverables inside PACK_DIR AND mirror locked audit files in DEDUP_DIR
    f71.write_csv(PACK_DIR / "dataset_manifest.csv", manifest_rows)
    f71.write_csv(PACK_DIR / "selection_audit.csv", selection_audit_rows)
    f71.write_csv(PACK_DIR / "hotspots_mapping_reference.csv", hotspots_ref_rows)
    f71.write_csv(PACK_DIR / "native_windows_reference.csv", windows_ref_rows)
    f71.write_csv(PACK_DIR / "merlin_work_units.csv", work_unit_rows)
    (PACK_DIR / "merlin_recompute_targets.txt").write_text("\n".join(merlin_targets) + "\n", encoding="utf-8")

    # crop_config.yaml: single source of truth for runtime cropping
    crop_cfg = {
        "policy": {
            "max_post_crop_receptor_length_aa": 500,
            "uncropped_archive_cif": True,
            "spatial_buffer_A": 8.0,
            "min_sequence_buffer": 5,
            "sasa_computed_before_crop": True,
            "sasa_probe_radius_A": 1.4,
            "sasa_sphere_points": 100,
            "merlin_recompute_targets_requiring_crop": 0,
            "note": (
                "All 50 Merlin recompute targets (35 linear + 15 cyclic) use 100% FULL-LENGTH uncropped receptors (<=479 aa). "
                "The sole cropped target in the 71-target primary cohort is cyclic_3G5Y (Fab Fv A:1-106; B:1-115, 221 aa), "
                "which is 100% reused from verified local disk outputs across all 4 protocols. "
                "linear_6G5G (B:864-1291, 428 aa) was eligible in stratum 17-20|>300 (N=2) and landed in held_out under seed=1729."
            ),
        },
        "retained_regions_primary_reused": {
            "cyclic_3g5y": [
                ["A", "D1", "E106"],
                ["B", "D1", "A115"],
            ],
        },
        "retained_regions_merlin_recompute": {},
        "retained_regions_held_out_reference": {
            "linear_6g5g": [
                ["B", "I864", "E1291"],
            ],
        },
    }
    (PACK_DIR / "crop_config.yaml").write_text(
        yaml.safe_dump(crop_cfg, sort_keys=False, allow_unicode=True), encoding="utf-8"
    )

    # Aggregate budget summary
    def agg(rows, label):
        rfd4_5 = sum(x["est_rfd4_5mer_a800h"] for x in rows)
        bg_5 = sum(x["est_bg_5mer_a800h"] for x in rows)
        rfd1_5 = sum(x["est_rfd1_5mer_a800h"] for x in rows)
        rfd4_8 = sum(x["est_rfd4_3_10mer_a800h"] for x in rows)
        return {
            "label": label,
            "targets": len(rows),
            "hotspots_total": sum(x["hotspots_5A"] for x in rows),
            "reused_targets": sum(1 for x in rows if x["reuse_3model_5mer"] and x["reuse_rfd4_3_10mer"]),
            "reused_hotspots": sum(x["hotspots_5A"] for x in rows if x["reuse_3model_5mer"] and x["reuse_rfd4_3_10mer"]),
            "recompute_targets": sum(1 for x in rows if not (x["reuse_3model_5mer"] and x["reuse_rfd4_3_10mer"])),
            "recompute_hotspots": sum(x["hotspots_5A"] for x in rows if not (x["reuse_3model_5mer"] and x["reuse_rfd4_3_10mer"])),
            "recompute_with_breaks": sum(1 for x in rows if (not x["reuse_3model_5mer"]) and int(x["n_breaks"]) > 0),
            "recompute_gt300aa": sum(1 for x in rows if (not x["reuse_3model_5mer"]) and int(x["length_post_crop"]) > 300),
            "max_length_post_crop": max(int(x["length_post_crop"]) for x in rows),
            "a800h_rfd4_5mer": round(rfd4_5, 1),
            "a800h_bg_5mer": round(bg_5, 1),
            "a800h_rfd1_5mer": round(rfd1_5, 1),
            "a800h_3model_5mer_total": round(rfd4_5 + bg_5 + rfd1_5, 1),
            "a800h_rfd4_3_10mer_all8": round(rfd4_8, 1),
            "a800h_rfd4_7extra_lengths": round(rfd4_8 - rfd4_5, 1),
            "a800h_all_combined": round(bg_5 + rfd1_5 + rfd4_8, 1),
            "wall32_rfd4_5mer_h": round(rfd4_5 / 28.0, 1),
            "wall32_bg_5mer_h": round(bg_5 / 28.0, 1),
            "wall32_rfd1_5mer_days": round(rfd1_5 / (29.0 * 24.0), 2),
            "wall32_3model_5mer_days": round((rfd4_5 + bg_5 + rfd1_5) / (28.5 * 24.0), 2),
            "wall32_rfd4_3_10mer_days": round(rfd4_8 / (28.0 * 24.0), 2),
            "wall32_all_combined_days": round((bg_5 + rfd1_5 + rfd4_8) / (28.5 * 24.0), 2),
        }

    lin_b = [x for x in budget_rows if x["peptide_type"] == "linear"]
    cyc_b = [x for x in budget_rows if x["peptide_type"] == "cyclic"]

    sampling_manifest = {
        "schema_version": "20261208_v3_astra_cleaned",
        "parent_table": str(f71.REP_CSV.relative_to(ROOT)),
        "parent_table_sha256": rep_sha256,
        "python_version": platform.python_version(),
        "rng_algorithm": "random.Random(seed).sample(sorted_members, quota) [MT19937, without replacement]",
        "seed": SEED,
        "post_crop_length_cap_aa": MAX_POST_CROP_LEN,
        "structural_pre_exclusions": {
            "rule": "A (covalent expression tag) + B (stripped non-peptidic covalent anchor) + C (receptor internal break C-N>2.0A with visible flanking heavy-atom distance <8.0A to native peptide)",
            "class_A_expression_tag": sorted(EXCL_CLASS_A.keys()),
            "class_B_stripped_covalent_anchor": sorted(EXCL_CLASS_B.keys()),
            "class_C_interface_break_lt8A_only": sorted(k for k, v in struct_excl_class.items() if v == "excluded_struct_C_interface_break_lt8A"),
            "total_structural_excluded_linear": len(struct_excl_class),
            "total_structural_excluded_cyclic": 0,
        },
        "pool_flow": {
            "linear": {"raw": 170, "hard_filter": 124, "dedup_groups": 92, "le500_eligible": 87, "structural_clean": 76, "primary_sampled": 50, "held_out": 26},
            "cyclic": {"raw": 111, "hard_filter": 102, "dedup_groups": 22, "le500_eligible": 21, "structural_clean": 21, "primary_sampled": 21, "held_out": 0},
        },
        "quota_rounding_rule": "Hamilton largest-remainder method; tie-break by STRATA_KEYS order (no ties at cutoff for 76->50)",
        "sort_key_within_stratum": "group_id ascending",
        "strata_report": strata_report,
        "primary_cohort_counts": {
            "linear_groups": 50,
            "cyclic_groups": 21,
            "total_complex_groups": 71,
            "cross_type_uniprot_overlaps": cross_overlaps,
            "deduplicated_cross_type_families": 71 - len(cross_overlaps),
            "merlin_recompute_targets": len(merlin_targets),
            "merlin_recompute_cropped_targets": 0,
            "reused_local_targets": 71 - len(merlin_targets),
        },
        "peptide_5A_boundary_lt_vs_le_diffs": boundary_lt_vs_le_diffs,
    }
    budget_summary = {
        "linear_50": agg(lin_b, "linear_50"),
        "cyclic_21": agg(cyc_b, "cyclic_21"),
        "primary_71_total": agg(budget_rows, "primary_71_total"),
        "reused_targets_list": {
            "linear": [x["pdb_id"] for x in lin_b if x["reuse_3model_5mer"]],
            "cyclic": [f"{x['pdb_id']}({x['crop_action']})" for x in cyc_b if x["reuse_3model_5mer"]],
        },
        "merlin_recompute_list": {
            "linear": [x["pdb_id"] for x in lin_b if not x["reuse_3model_5mer"]],
            "cyclic": [x["pdb_id"] for x in cyc_b if not x["reuse_3model_5mer"]],
        },
        "reuse_failures": reuse_failures,
        "cross_type_uniprot_overlaps": cross_overlaps,
        "deduplicated_cross_type_families": 71 - len(cross_overlaps),
    }

    (PACK_DIR / "sampling_manifest.json").write_text(json.dumps(sampling_manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (PACK_DIR / "budget_summary.json").write_text(json.dumps(budget_summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Mirror clean v3 tables in DEDUP_DIR too for full traceability
    f71.write_csv(DEDUP_DIR / "selection_audit_114_v3_clean.csv", selection_audit_rows)
    f71.write_csv(DEDUP_DIR / "primary_71_cohort_v3_clean.csv", manifest_rows)
    f71.write_csv(DEDUP_DIR / "primary_71_reuse_and_budget_v3_clean.csv", budget_rows)
    (DEDUP_DIR / "cohort_71_sampling_manifest_v3_clean.json").write_text(
        json.dumps(sampling_manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (DEDUP_DIR / "primary_71_budget_summary_v3_clean.json").write_text(
        json.dumps(budget_summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Copy maintained scripts/benchmark_model (clean .py + README.md only, no __pycache__) + check_bundle.py
    dst_scripts = PACK_DIR / "scripts/benchmark_model"
    dst_scripts.mkdir(parents=True, exist_ok=True)
    for f in sorted(BENCH_SCRIPTS.iterdir()):
        if f.is_file() and f.suffix in (".py", ".md", ".yaml", ".yml"):
            shutil.copy2(f, dst_scripts / f.name)
    shutil.copy2(HERE / "check_bundle.py", PACK_DIR / "check_bundle.py")

    print("=== EXPORT COMPLETE ===")
    print(f"PACK_DIR: {PACK_DIR}")
    print(json.dumps(sampling_manifest["primary_cohort_counts"], indent=2, ensure_ascii=False))
    print("\n=== STRATA QUOTAS (76 CLEAN LINEAR -> 50) ===")
    for sr in strata_report:
        print(f"  {sr['peptide_length_bin']:5s} | {sr['receptor_length_bin']:5s} : N={sr['eligible_N']:2d}, exact={sr['expected_exact']:6.3f} -> n={sr['target_n']:2d}")
    print("\n=== BUDGET SUMMARY ===")
    print(json.dumps(budget_summary["primary_71_total"], indent=2, ensure_ascii=False))
    print("Linear 50 budget:", json.dumps(budget_summary["linear_50"], ensure_ascii=False))
    print("Cyclic 21 budget:", json.dumps(budget_summary["cyclic_21"], ensure_ascii=False))
    print("Total hotspots in hotspots_mapping_reference.csv:", len(hotspots_ref_rows))
    print("Total native 5-mer windows in native_windows_reference.csv:", len(windows_ref_rows))


if __name__ == "__main__":
    main()
