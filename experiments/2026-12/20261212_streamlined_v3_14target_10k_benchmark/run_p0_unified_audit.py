# Experiment: 20261212_streamlined_v3_14target_10k_benchmark | Date: 2026-12-13 | Engine: c25ccb4
# Purpose: P0 unified 28-target (DEV14 + NEW14) 3-seed upstream backbone replay audit and pool loader.
#!/usr/bin/env python3
"""P0 Unified Replayable Upstream, Selection, and AF3 Failure-Decomposition Audit (CPU only).

Eliminates cross-script divergence across DEV14 and NEW14 (all 28 targets) using `audit_replay.py`:
  1. Recomputes 28-target x 3-seed upstream metrics for BOTH 1211 Stage 2C and v5 (004cc2f) under
     ONE unified code path, keeping `outer_core_coverage`, `core_recluster`, `P-SEA`, and
     `Ramachandran >= 45%` strictly separate.
  2. Replays v5 3-seed cluster formation, admission (legacy center vs majority core), ranking, and
     Rule 1 representative choice across all 28 targets, asserting exact slot-by-slot parity with
     `20261213_all28_rfd4if_p10_final` (79 filled, 18 switched, 37 Pass, 29->32 StrictPass).
  3. Decomposes ALL existing single-designer RFD4-IF (s01..s10) AF3 predictions into the 4-bit
     failure mask (pLDDT / ipTM / ref-frame RMSD / torsion) plus peptide-self Kabsch RMSD
     (separating rigid-body pose drift from internal conformational change) with ZERO AF3 reruns.

Outputs strictly 3 core CSVs + 1 summary JSON + REPORT.md:
  - p0_upstream_unified_28targets.csv
  - p0_selection_replay_clusters.csv
  - p0_af3_eval_decomposition.csv
  - summary.json
  - REPORT.md
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np
from scipy.spatial import cKDTree

EXP_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXP_DIR.parents[2]
sys.path.insert(0, str(REPO_ROOT / "benchmark"))
sys.path.insert(0, str(EXP_DIR))
import run_v5_designability_af3 as base  # noqa: E402
import audit_replay as ar  # noqa: E402

from fragment_stitch_v3.chemistry import sequence_constraints  # noqa: E402
from fragment_stitch_v3.common import git_version, read_json, write_json  # noqa: E402
from fragment_stitch_v3.geometry import (  # noqa: E402
    backbone_nonbonded_pairs,
    check_covalent_window,
    evaluate_interface,
    measure_backbone_axes,
    vdw_clash_count,
)
from fragment_stitch_v3.pool import SourceLibrary, load_pool  # noqa: E402
from fragment_stitch_v3.stitch.closure import inherited_cis_mask  # noqa: E402
from fragment_stitch_v3.structures import BACKBONE, receptor_arrays, resolve_epitope  # noqa: E402

RUNS_EXP = base.RUNS_FS / "20261212_streamlined_v3_14target_10k_benchmark"
S2C_DIR = base.RUNS_FS / "20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2c_source_anchored_closure_cpu"
S4B_DIR = base.RUNS_FS / "20261211_decoupled_backbone_evaluation_and_calibration/20261212_stage4b_production_ranking_and_designers"

DEV14_V5_BENCH = RUNS_EXP / "20261213_10k_cpu_v5_p3_all_heavy"
NEW14_V5_BENCH = RUNS_EXP / "20261213_new14_v5_all_heavy"
NEW14_1211_BENCH = RUNS_EXP / "20261213_new14_1211_baseline"
FINAL_P10_DIR = RUNS_EXP / "20261213_all28_rfd4if_p10_final"
SEEDS = (42, 101, 102)


def _bucket(L: int) -> str:
    if L <= 10:
        return "L6-10"
    if L <= 15:
        return "L11-15"
    return "L16-20"


def _load_v5_valid_pool_for_seed(bench_dir: Path, pdb: str, L: int, seed: int) -> tuple[np.ndarray, np.ndarray, list[dict]]:
    """Load exact outer-valid & core-valid v5 records for one (target, seed)."""
    tid = f"{pdb}_h5"
    prep_root = bench_dir / "prepared" / tid
    sources = SourceLibrary.load(prep_root / "prepare/sources.npz")
    pdoc = read_json(prep_root / "prepare/receptor.json")
    spec = read_json(prep_root / "task_spec.json")
    receptor = pdoc["receptor"]
    rec_xyz, rec_rad, rec_ids = receptor_arrays(receptor)
    rec_tree = cKDTree(rec_xyz)
    rec_rmax = float(rec_rad.max(initial=0.0))
    epi_h5 = set(resolve_epitope(receptor, spec.get("h5_hotspots") or spec["hotspots"]))
    cfg = read_json(bench_dir / f"runs/seed_{seed}" / tid / "settings.json")
    physics = cfg["physics"]
    frac = float(physics["vdw_fraction"])
    bb_radii = np.tile([physics["element_radii"][e] for e in ("N", "C", "C", "O")], L)
    intra_pairs = backbone_nonbonded_pairs(L, cyclic=False)

    pool = load_pool(bench_dir / f"runs/seed_{seed}" / tid / "refine/pool.npz", sources)
    coords_list = []
    core_flags = []
    meta_list = []
    for ci, rec in enumerate(pool):
        bb = rec.xyz
        if not np.isfinite(bb).all():
            continue
        flat = bb.reshape(-1, 3)
        if vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=intra_pairs):
            continue
        if len(rec_rad):
            hits = rec_tree.query_ball_point(flat, np.nextafter(frac * (bb_radii + rec_rmax), np.inf))
            f = np.repeat(np.arange(len(flat)), [len(h) for h in hits])
            s = np.asarray([j for h in hits for j in h], dtype=int)
            if len(f) and vdw_clash_count(
                flat, bb_radii, vdw_fraction=frac, pairs=(f, s), other_xyz=rec_xyz, other_radii=rec_rad
            ):
                continue
        axes = measure_backbone_axes(bb, physics)
        cis = inherited_cis_mask(rec, sources, physics)
        if not check_covalent_window(axes, physics["outer_window"], cis_mask=cis)["ok"]:
            continue
        if not sequence_constraints(bb, rec_xyz, rec_rad, physics, env_tree=rec_tree)["feasible"]:
            continue
        ir = evaluate_interface(bb, rec_xyz, rec_ids, epi_h5, cfg["refine"], receptor_tree=rec_tree)
        if not ir["interface_ok"]:
            continue
        is_core = bool(check_covalent_window(axes, physics["core_window"], cis_mask=cis)["ok"])
        src_disp = float(np.linalg.norm(bb - sources.xyz[rec.owners], axis=-1).max())
        src_ids = tuple(sorted({str(sources.metadata[int(sources.source_of[int(o)])]["source_id"]) for o in rec.owners}))
        coords_list.append(np.asarray(bb, dtype=np.float64))
        core_flags.append(is_core)
        meta_list.append({
            "seed": seed, "cand_idx": ci, "is_core": is_core, "src_disp_A": src_disp,
            "src_ids": src_ids,
        })
    if not coords_list:
        return np.empty((0, L, 4, 3), dtype=np.float64), np.empty(0, dtype=bool), []
    return np.asarray(coords_list, dtype=np.float64), np.asarray(core_flags, dtype=bool), meta_list


def _load_1211_valid_pool_for_seed(panel: str, pdb: str, L: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Load exact archived 1211 Stage 2C outer-valid & core-valid coordinates for one (target, seed)."""
    if panel == "dev14":
        npz_path = S2C_DIR / f"derived_pools/stitch_seed_{seed}/{pdb}_h5/stage2c_three_col.npz"
    else:
        npz_path = NEW14_1211_BENCH / f"runs/seed_{seed}/{pdb}_h5/stage2c_eval.npz"
    if not npz_path.is_file():
        return np.empty((0, L, 4, 3), dtype=np.float64), np.empty(0, dtype=bool)
    with np.load(npz_path, allow_pickle=False) as z:
        xyz = np.asarray(z["agu_xyz"], dtype=np.float64)
        valid = np.asarray(z["agu_valid_h5"], dtype=bool)
        core = np.asarray(z["agu_core_h5"], dtype=bool)
    idx = np.flatnonzero(valid)
    if len(idx) == 0:
        return np.empty((0, L, 4, 3), dtype=np.float64), np.empty(0, dtype=bool)
    return xyz[idx], core[idx]


def _compute_unified_upstream_metrics(coords: np.ndarray, is_core: np.ndarray) -> dict:
    """Apply ONE identical dual-view + dual-annotator audit to any (N, L, 4, 3) outer-valid pool."""
    n_outer_rec = int(len(coords))
    n_core_rec = int(is_core.sum())
    if n_outer_rec == 0:
        return {
            "n_outer_records": 0, "n_core_records": 0,
            "outer_clusters": 0, "outer_core_covered": 0, "core_recluster_clusters": 0,
            "core_reclust_he_psea": 0, "core_reclust_he_rama": 0,
            "outer_center_he_rama": 0, "outer_anycore_he_psea": 0,
            "core_reclust_psea_he_frac_mean": 0.0, "core_reclust_psea_max_run_mean": 0.0,
        }

    views = ar.cluster_views(coords, is_core, radius=2.5)
    ov = views["outer_core_coverage"]
    cv = views["core_recluster"]

    # 1. Unified P-SEA & Ramachandran on `core_recluster` first-member representatives
    psea_he = 0
    rama_he = 0
    psea_fracs = []
    psea_runs = []
    for idx in cv["first_members"]:
        ps = ar.annotate_psea(coords[idx])
        rm = ar.annotate_rama(coords[idx])
        psea_he += int(ps["psea_is_he"])
        rama_he += int(rm["rama_is_he"])
        psea_fracs.append(ps["psea_he_frac"])
        psea_runs.append(ps["psea_max_he_run"])

    # 2. Historical reconciliation columns on `outer_core_coverage` clusters:
    #    - `outer_center_he_rama`: downstream selection definition (centroid-nearest core member Rama H/E)
    #    - `outer_anycore_he_psea`: DEV14 run_benchmark.py definition (any core member P-SEA H/E)
    by_lbl = defaultdict(list)
    for i in np.flatnonzero(is_core):
        by_lbl[int(ov["labels"][i])].append(int(i))
    outer_center_he_rama = 0
    outer_anycore_he_psea = 0
    for lbl, core_m in by_lbl.items():
        sub = coords[core_m]
        mean_c = sub.mean(axis=0)
        d2 = np.mean(np.sum((sub - mean_c[None]) ** 2, axis=-1), axis=(-2, -1))
        center_idx = core_m[int(np.argmin(d2))]
        if ar.annotate_rama(coords[center_idx])["rama_is_he"]:
            outer_center_he_rama += 1
        if any(ar.annotate_psea(coords[i])["psea_is_he"] for i in core_m):
            outer_anycore_he_psea += 1

    return {
        "n_outer_records": n_outer_rec,
        "n_core_records": n_core_rec,
        "outer_clusters": ov["n_clusters"],
        "outer_core_covered": ov["n_core_covered"],
        "core_recluster_clusters": cv["n_clusters"],
        "core_reclust_he_psea": psea_he,
        "core_reclust_he_rama": rama_he,
        "outer_center_he_rama": outer_center_he_rama,
        "outer_anycore_he_psea": outer_anycore_he_psea,
        "core_reclust_psea_he_frac_mean": round(float(np.mean(psea_fracs)), 4) if psea_fracs else 0.0,
        "core_reclust_psea_max_run_mean": round(float(np.mean(psea_runs)), 4) if psea_runs else 0.0,
    }


def _worker_target(args: tuple[str, str, int]) -> dict:
    """Process one target completely on CPU: 3-seed upstream (1211 & v5) + v5 3-seed selection replay."""
    panel, pdb, L = args
    bench_v5 = DEV14_V5_BENCH if panel == "dev14" else NEW14_V5_BENCH

    upstream_rows = []
    # Deduplicated 3-seed v5 pool for exact selection replay (exact order matches run_v5_selector_factorial_af3.py)
    uniq = []
    seen = {}
    for seed in SEEDS:
        # 1211 unified upstream
        c1211, k1211 = _load_1211_valid_pool_for_seed(panel, pdb, L, seed)
        m1211 = _compute_unified_upstream_metrics(c1211, k1211)
        upstream_rows.append({
            "panel": panel, "pdb": pdb, "length": L, "bucket": _bucket(L),
            "method": "1211", "seed": seed, **m1211,
        })

        # v5 unified upstream
        cv5, kv5, metas = _load_v5_valid_pool_for_seed(bench_v5, pdb, L, seed)
        mv5 = _compute_unified_upstream_metrics(cv5, kv5)
        upstream_rows.append({
            "panel": panel, "pdb": pdb, "length": L, "bucket": _bucket(L),
            "method": "v5", "seed": seed, **mv5,
        })

        # Accumulate exact deduplicated 3-seed v5 pool
        for i, md in enumerate(metas):
            bb = cv5[i]
            k = (np.ascontiguousarray(bb, dtype=np.float64) + 0.0).tobytes()
            if k not in seen:
                seen[k] = len(uniq)
                uniq.append({
                    "xyz": bb, "is_core": md["is_core"],
                    "seed": md["seed"], "cand_idx": md["cand_idx"],
                    "src_disp_A": md["src_disp_A"],
                    "seeds_set": {md["seed"]},
                    "sources_set": set(md["src_ids"]),
                })
            else:
                u = uniq[seen[k]]
                u["seeds_set"].add(md["seed"])
                u["sources_set"].update(md["src_ids"])
                if md["is_core"]:
                    u["is_core"] = True

    tbl = ar.build_cluster_table(uniq, radius=2.5, disp_cap=0.50, compute_psea_all=False)
    cluster_rows = []
    for c in tbl["clusters"]:
        old_h = ar.bb_hash(uniq[c["old_rep_idx"]]["xyz"]) if c["old_rep_idx"] is not None else ""
        r1_h = ar.bb_hash(uniq[c["rule1_rep_idx"]]["xyz"]) if c["rule1_rep_idx"] is not None else ""
        cluster_rows.append({
            "panel": panel, "pdb": pdb, "length": L, "bucket": _bucket(L),
            "cluster_id": c["cluster_id"],
            "first_member_idx": c["first_member_idx"],
            "admit_center_idx": "" if c["admit_center_idx"] is None else c["admit_center_idx"],
            "n_total": c["n_total"], "n_core": c["n_core"],
            "n_distinct_seeds": c["n_distinct_seeds"], "n_distinct_sources": c["n_distinct_sources"],
            "center_rama_class": c["center_rama_class"], "center_psea_class": c["center_psea_class"],
            "n_core_rama_H": c["n_core_rama_H"], "n_core_rama_E": c["n_core_rama_E"],
            "n_core_rama_C": c["n_core_rama_C"], "n_core_rama_he": c["n_core_rama_he"],
            "n_core_rama_valid": c["n_core_rama_valid"],
            "admit_legacy_center": c["admit_legacy_center"], "admit_legacy_reason": c["admit_legacy_reason"],
            "admit_majority_core": c["admit_majority_core"], "admit_majority_reason": c["admit_majority_reason"],
            "admit_any_core": c["admit_any_core"],
            "rank_allcore_all_size": c["rank_allcore_all_size"],
            "rank_legacy_all_size": c["rank_legacy_all_size"],
            "rank_majority_all_size": c["rank_majority_all_size"],
            "rank_legacy_distinct_sources": c["rank_legacy_distinct_sources"],
            "old_rep_hash": old_h, "rule1_rep_hash": r1_h,
            "old_rep_disp_A": "" if c["old_rep_disp_A"] is None else c["old_rep_disp_A"],
            "rule1_rep_disp_A": "" if c["rule1_rep_disp_A"] is None else c["rule1_rep_disp_A"],
            "rep_switched": c["rep_switched"], "rep_switch_reason": c["rep_switch_reason"],
        })

    # Replayed Top-3 slots for exact regression assertions
    replayed = {}
    for arm_name, rk_mode, rep_mode in [
        ("v5_old_old", "old_size", "old_rep"),
        ("v5_old_new", "old_size", "rule1"),
        ("v5_new_new", "distinct_sources", "rule1"),
    ]:
        sel = ar.rank_and_choose(tbl["clusters"], "admit_legacy_center", rk_mode, rep_mode, top_k=3)
        replayed[arm_name] = [
            {
                "pdb": pdb, "length": L, "bucket": _bucket(L), "rank": s["selected_rank"],
                "cluster_id": s["cluster_id"], "cluster_size": s["n_total"],
                "rep_hash": ar.bb_hash(uniq[s["chosen_rep_idx"]]["xyz"]),
                "rep_switched": bool(rep_mode == "rule1" and s["rep_switched"]),
            }
            for s in sel
        ]
    return {"pdb": pdb, "upstream_rows": upstream_rows, "cluster_rows": cluster_rows, "replayed": replayed}


def _run_af3_decomposition_and_regression(replayed_by_arm: dict[str, list[dict]]) -> tuple[list[dict], dict]:
    """Decompose all existing RFD4-IF s01..s10 AF3 predictions & assert exact slot-by-slot parity."""
    meta = FINAL_P10_DIR / "_work_meta"
    all_reps = read_json(meta / "all_reps.json")
    slots_manifest = read_json(meta / "slots_manifest.json")
    rfd4_by_uid = read_json(meta / "rfd4_all_sequences.json")
    pred_paths = read_json(meta / "af3_prediction_paths.json")
    with np.load(meta / "all_backbones.npz", allow_pickle=False) as cz:
        all_coords = {k: np.asarray(cz[k], dtype=np.float64) for k in cz.files}

    hist_reps = list(csv.DictReader((FINAL_P10_DIR / "all28_representatives.csv").open()))

    # 1. Exact slot-by-slot parity check between replayed selection and archived p@10 slots!
    parity = {}
    for arm in ("v5_old_old", "v5_old_new", "v5_new_new"):
        hist_slots = sorted(
            [r for r in hist_reps if r["arm"] == arm],
            key=lambda r: (r["pdb"], int(r["rank"])),
        )
        rep_slots = sorted(replayed_by_arm[arm], key=lambda r: (r["pdb"], int(r["rank"])))
        assert len(hist_slots) == len(rep_slots), f"{arm}: len {len(hist_slots)} != {len(rep_slots)}"
        # Build uid lookup from slots_manifest to verify exact backbone hash per slot
        man_map = {}
        for panel in ("dev14", "new14"):
            for s in slots_manifest[panel][arm]:
                man_map[(s["pdb"], int(s["rank"]))] = s["uid"]
        mismatches = 0
        for hs, rs in zip(hist_slots, rep_slots):
            uid = man_map[(hs["pdb"], int(hs["rank"]))]
            h_hash = ar.bb_hash(all_coords[uid])
            if (
                hs["pdb"] != rs["pdb"]
                or int(hs["rank"]) != int(rs["rank"])
                or int(hs["cluster_id"]) != int(rs["cluster_id"])
                or int(hs["cluster_size"]) != int(rs["cluster_size"])
                or h_hash != rs["rep_hash"]
            ):
                mismatches += 1
        assert mismatches == 0, f"{arm}: {mismatches} slot mismatches!"
        parity[arm] = {
            "n_slots": len(rep_slots),
            "exact_slot_matches": len(rep_slots),
            "switched_total": sum(int(x["rep_switched"]) for x in rep_slots),
            "switched_by_bucket": {
                b: sum(int(x["rep_switched"]) for x in rep_slots if x["bucket"] == b)
                for b in ("L6-10", "L11-15", "L16-20")
            },
        }

    # Verify exact historical switch & outcome counts
    assert parity["v5_old_old"]["n_slots"] == 79
    assert parity["v5_old_new"]["n_slots"] == 79
    assert parity["v5_old_new"]["switched_total"] == 18
    assert parity["v5_old_new"]["switched_by_bucket"] == {"L6-10": 4, "L11-15": 11, "L16-20": 3}

    # 2. Receptor metadata for parsing existing AF3 predictions (ZERO AF3 reruns)
    dev14_targets = base.load_panel_targets("dev14")
    new14_targets = base.load_panel_targets("new14")
    all28_targets = [("dev14", p, L) for p, L in dev14_targets] + [("new14", p, L) for p, L in new14_targets]
    rec_meta = {}
    for panel, pdb, _ in all28_targets:
        bench_dir = DEV14_V5_BENCH if panel == "dev14" else NEW14_V5_BENCH
        prep_doc = read_json(bench_dir / "prepared" / f"{pdb}_h5/prepare/receptor.json")
        receptor = prep_doc["receptor"]
        rec_bb = np.array([[receptor["atoms"][r["atoms"][n]]["xyz"] for n in BACKBONE] for r in receptor["residues"]], float)
        tpl = base.load_canonical_template_14(pdb)
        prot = tpl["sequences"][0]["protein"]
        t0_item = prot["templates"][0]
        rec_meta[pdb] = (prot["sequence"], rec_bb, list(t0_item["queryIndices"]), list(t0_item["templateIndices"]))

    parsed_preds = {}
    for key, info in pred_paths.items():
        pdb, seq = key.split(":", 1)
        rseq, rbb, qi, ti = rec_meta[pdb]
        parsed_preds[(pdb, seq)] = base._parse_primary_af3(Path(info["path"]), seq, rseq, rbb, qi, ti)

    # Evaluate every unique uid once across s01..s10
    uid_preds = {}
    for uid, r in all_reps.items():
        pdb = r["pdb"]
        des_bb = all_coords[uid]
        slist = sorted(rfd4_by_uid[uid], key=lambda x: int(x["sample_idx"]))
        evs = []
        for item in slist:
            seq = item["sequence"]
            pr = parsed_preds.get((pdb, seq))
            if pr is None:
                ev = ar.evaluate_prediction(des_bb, None, None, None)
            else:
                ev = ar.evaluate_prediction(des_bb, pr["aligned_pep_bb"], pr["plddt"], pr["iptm"])
            evs.append({"sample_idx": int(item["sample_idx"]), "sequence": seq, **ev})
        uid_preds[uid] = evs

    # Build complete prediction-level CSV across all 4 arms + explicit EMPTY_SLOT markers
    eval_rows = []
    slot_outcomes = defaultdict(dict)  # (arm, pdb, rank) -> (hit, hit60, bucket, best_pred_ev)

    # DEV14 1211 historical Stage 4B predictions (self_bb_rmsd_A blank as archived)
    s4b_stitch = {r["rep_id"]: r for r in csv.DictReader((S4B_DIR / "stage4b_representatives.csv").open()) if r["rep_id"].startswith("s4b_stitch_")}
    s4b_by_rid = defaultdict(list)
    for pr in csv.DictReader((S4B_DIR / "stage4b_af3_predictions.csv").open()):
        if pr["designer"] == "rfd4_if" and pr["rep_id"] in s4b_stitch and int(pr["sample_idx"]) <= 10:
            s4b_by_rid[pr["rep_id"]].append(pr)
    for rid, r in s4b_stitch.items():
        pdb, L, rank = r["pdb"], int(r["length"]), int(r["rank"])
        bkt = _bucket(L)
        preds = sorted(s4b_by_rid[rid], key=lambda x: int(x["sample_idx"]))
        slot_h = slot_h60 = False
        best_ev = None
        for pr in preds:
            plddt, iptm = float(pr["plddt"]), float(pr["iptm"])
            r_rmsd, dtor = float(pr["bb_rmsd_A"]), float(pr["max_dtorsion_deg"])
            fp = int(not (plddt > 70.0))
            fi = int(not (iptm > 0.70))
            fr = int(not (r_rmsd < 2.5))
            fd = int(not (dtor < 60.0))
            mask = f"{fp}{fi}{fr}{fd}"
            parts = [nm for fl, nm in ((fp, "P"), (fi, "I"), (fr, "R"), (fd, "D")) if fl]
            lbl = "PASS_STRICT" if not parts else "+".join(parts)
            ih = bool((not fp) and (not fi) and (not fr))
            ih60 = bool(ih and (not fd))
            slot_h = slot_h or ih
            slot_h60 = slot_h60 or ih60
            row = {
                "panel": "dev14", "arm": "1211", "pdb": pdb, "length": L, "bucket": bkt,
                "rank": rank, "slot_status": "FILLED", "rep_id": rid, "rep_hash": "",
                "sample_idx": int(pr["sample_idx"]), "sequence": pr["sequence"],
                "plddt": round(plddt, 3), "iptm": round(iptm, 4),
                "ref_bb_rmsd_A": round(r_rmsd, 4), "self_bb_rmsd_A": "",
                "max_dtorsion_deg": round(dtor, 2),
                "fail_plddt": fp, "fail_iptm": fi, "fail_ref_rmsd": fr, "fail_dtor": fd,
                "fail_mask_4bit": mask, "fail_label": lbl, "is_hit": ih, "is_hit60": ih60,
            }
            eval_rows.append(row)
            key_ord = (int(ih60), int(ih), iptm, -r_rmsd)
            if best_ev is None or key_ord > best_ev[0]:
                best_ev = (key_ord, row)
        slot_outcomes["1211"][(pdb, rank)] = (slot_h, slot_h60, bkt, best_ev[1] if best_ev else None)

    # All v5 arms (DEV14 + NEW14) + NEW14 1211 + explicit empty slots
    for panel, pdb, L in all28_targets:
        bkt = _bucket(L)
        for arm in ("1211", "v5_old_old", "v5_old_new", "v5_new_new"):
            if panel == "dev14" and arm == "1211":
                continue
            slist = [s for s in slots_manifest[panel][arm] if s["pdb"] == pdb]
            by_rank = {int(s["rank"]): s for s in slist}
            for rank in (1, 2, 3):
                if rank not in by_rank:
                    eval_rows.append({
                        "panel": panel, "arm": arm, "pdb": pdb, "length": L, "bucket": bkt,
                        "rank": rank, "slot_status": "EMPTY_SLOT", "rep_id": "", "rep_hash": "",
                        "sample_idx": "", "sequence": "",
                        "plddt": "", "iptm": "", "ref_bb_rmsd_A": "", "self_bb_rmsd_A": "", "max_dtorsion_deg": "",
                        "fail_plddt": "", "fail_iptm": "", "fail_ref_rmsd": "", "fail_dtor": "",
                        "fail_mask_4bit": "EMPTY_SLOT", "fail_label": "EMPTY_SLOT",
                        "is_hit": False, "is_hit60": False,
                    })
                    slot_outcomes[arm][(pdb, rank)] = (False, False, bkt, None)
                    continue
                s = by_rank[rank]
                uid = s["uid"]
                rh = ar.bb_hash(all_coords[uid])
                preds = uid_preds[uid]
                slot_h = any(p["is_hit"] for p in preds)
                slot_h60 = any(p["is_hit60"] for p in preds)
                best_ev = None
                for p in preds:
                    row = {
                        "panel": panel, "arm": arm, "pdb": pdb, "length": L, "bucket": bkt,
                        "rank": rank, "slot_status": "FILLED", "rep_id": s["rep_id"], "rep_hash": rh,
                        "sample_idx": p["sample_idx"], "sequence": p["sequence"],
                        "plddt": p["plddt"], "iptm": p["iptm"],
                        "ref_bb_rmsd_A": p["ref_bb_rmsd_A"], "self_bb_rmsd_A": p["self_bb_rmsd_A"],
                        "max_dtorsion_deg": p["max_dtorsion_deg"],
                        "fail_plddt": p["fail_plddt"], "fail_iptm": p["fail_iptm"],
                        "fail_ref_rmsd": p["fail_ref_rmsd"], "fail_dtor": p["fail_dtor"],
                        "fail_mask_4bit": p["fail_mask_4bit"], "fail_label": p["fail_label"],
                        "is_hit": p["is_hit"], "is_hit60": p["is_hit60"],
                    }
                    eval_rows.append(row)
                    if not p["missing"]:
                        key_ord = (int(p["is_hit60"]), int(p["is_hit"]), float(p["iptm"]), -float(p["ref_bb_rmsd_A"]))
                        if best_ev is None or key_ord > best_ev[0]:
                            best_ev = (key_ord, row)
                slot_outcomes[arm][(pdb, rank)] = (slot_h, slot_h60, bkt, best_ev[1] if best_ev else None)

    # Assert exact Pass/StrictPass & per-bucket swap counts against archived p@10 report!
    for arm, exp_h, exp_h60 in [("1211", 40, 34), ("v5_old_old", 37, 29), ("v5_old_new", 37, 32), ("v5_new_new", 38, 33)]:
        got_h = sum(int(v[0]) for v in slot_outcomes[arm].values())
        got_h60 = sum(int(v[1]) for v in slot_outcomes[arm].values())
        assert (got_h, got_h60) == (exp_h, exp_h60), f"{arm}: got ({got_h},{got_h60}) != ({exp_h},{exp_h60})"

    # Detailed Rule 1 switch-direction audit (0->1 vs 1->0) by bucket
    sw_audit = {}
    for bkt in ("L6-10", "L11-15", "L16-20", "ALL"):
        n_sw = n_01_h = n_10_h = n_01_60 = n_10_60 = n_11_60 = n_00_60 = 0
        for rs in replayed_by_arm["v5_old_new"]:
            if bkt != "ALL" and rs["bucket"] != bkt:
                continue
            if not rs["rep_switched"]:
                continue
            n_sw += 1
            k = (rs["pdb"], int(rs["rank"]))
            oh, o60, _, _ = slot_outcomes["v5_old_old"][k]
            nh, n60, _, _ = slot_outcomes["v5_old_new"][k]
            n_01_h += int((not oh) and nh)
            n_10_h += int(oh and (not nh))
            n_01_60 += int((not o60) and n60)
            n_10_60 += int(o60 and (not n60))
            n_11_60 += int(o60 and n60)
            n_00_60 += int((not o60) and (not n60))
        sw_audit[bkt] = {
            "n_switched": n_sw,
            "hit_0_to_1": n_01_h, "hit_1_to_0": n_10_h,
            "hit60_0_to_1": n_01_60, "hit60_1_to_0": n_10_60,
            "hit60_both_1": n_11_60, "hit60_both_0": n_00_60,
        }
    assert sw_audit["L11-15"]["n_switched"] == 11
    assert sw_audit["L11-15"]["hit60_0_to_1"] == 0 and sw_audit["L11-15"]["hit60_1_to_0"] == 0

    # Slot-level best-prediction failure decomposition for `v5_old_new` (separating rigid-body drift vs internal fold!)
    slot_decomp = {}
    for bkt in ("L6-10", "L11-15", "L16-20", "ALL"):
        c_lbl = Counter()
        c_drift = Counter()
        for (pdb, rank), (sh, sh60, sbkt, bev) in slot_outcomes["v5_old_new"].items():
            if bkt != "ALL" and sbkt != bkt:
                continue
            if bev is None:
                c_lbl["EMPTY_SLOT"] += 1
                c_drift["EMPTY_SLOT"] += 1
                continue
            c_lbl[bev["fail_label"]] += 1
            if sh60:
                c_drift["STRICT_HIT60"] += 1
            elif sh:
                c_drift["HIT_ONLY_TORSION_FAIL"] += 1
            else:
                conf_ok = (bev["fail_plddt"] == 0 and bev["fail_iptm"] == 0)
                s_rmsd = float(bev["self_bb_rmsd_A"])
                if conf_ok:
                    if s_rmsd < 1.5:
                        c_drift["CONF_OK_RIGID_DRIFT(self<1.5A)"] += 1
                    elif s_rmsd < 2.5:
                        c_drift["CONF_OK_PARTIAL_SHAPE(1.5<=self<2.5A)"] += 1
                    else:
                        c_drift["CONF_OK_INTERNAL_FOLD_DIFF(self>=2.5A)"] += 1
                else:
                    if s_rmsd < 1.5:
                        c_drift["LOW_CONF_SELF_OK(self<1.5A)"] += 1
                    else:
                        c_drift["LOW_CONF_INTERNAL_DIFF(self>=1.5A)"] += 1
        slot_decomp[bkt] = {"by_4bit_label": dict(c_lbl), "by_drift_vs_shape": dict(c_drift)}

    return eval_rows, {
        "slot_parity": parity,
        "rule1_switch_audit": sw_audit,
        "v5_old_new_slot_failure_decomp": slot_decomp,
    }


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(RUNS_EXP / "20261213_p0_unified_replay_audit"))
    ap.add_argument("--workers", type=int, default=28)
    args = ap.parse_args()

    t0 = time.perf_counter()
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    all28 = [("dev14", p, L) for p, L in base.load_panel_targets("dev14")] + \
            [("new14", p, L) for p, L in base.load_panel_targets("new14")]

    upstream_rows = []
    cluster_rows = []
    replayed_by_arm = defaultdict(list)
    with ProcessPoolExecutor(max_workers=min(args.workers, len(all28))) as ex:
        for res in ex.map(_worker_target, all28):
            upstream_rows.extend(res["upstream_rows"])
            cluster_rows.extend(res["cluster_rows"])
            for arm, slist in res["replayed"].items():
                replayed_by_arm[arm].extend(slist)
    print(f"[P0] 28-target unified upstream + replay finished in {time.perf_counter()-t0:.1f}s", flush=True)

    eval_rows, reg_info = _run_af3_decomposition_and_regression(replayed_by_arm)
    print(f"[P0] Zero-deviation regression + AF3 failure decomposition PASSED in {time.perf_counter()-t0:.1f}s", flush=True)

    _write_csv(out_dir / "p0_upstream_unified_28targets.csv", upstream_rows)
    _write_csv(out_dir / "p0_selection_replay_clusters.csv", cluster_rows)
    _write_csv(out_dir / "p0_af3_eval_decomposition.csv", eval_rows)

    # Aggregate unified upstream summary across buckets & panels (mean of per-seed sums)
    up_agg = {}
    for scope, pred in [
        ("ALL28", lambda r: True),
        ("ALL28_L6-10", lambda r: r["bucket"] == "L6-10"),
        ("ALL28_L11-15", lambda r: r["bucket"] == "L11-15"),
        ("ALL28_L6-15", lambda r: r["length"] <= 15),
        ("ALL28_L16-20", lambda r: r["bucket"] == "L16-20"),
        ("DEV14", lambda r: r["panel"] == "dev14"),
        ("NEW14", lambda r: r["panel"] == "new14"),
    ]:
        up_agg[scope] = {}
        for m in ("1211", "v5"):
            sub = [r for r in upstream_rows if r["method"] == m and pred(r)]
            def _seed_mean(col):
                return round(float(np.mean([sum(r[col] for r in sub if r["seed"] == s) for s in SEEDS])), 2)
            up_agg[scope][m] = {
                "n_outer_records": _seed_mean("n_outer_records"),
                "n_core_records": _seed_mean("n_core_records"),
                "outer_clusters": _seed_mean("outer_clusters"),
                "outer_core_covered": _seed_mean("outer_core_covered"),
                "core_recluster_clusters": _seed_mean("core_recluster_clusters"),
                "core_reclust_he_psea": _seed_mean("core_reclust_he_psea"),
                "core_reclust_he_rama": _seed_mean("core_reclust_he_rama"),
                "outer_center_he_rama": _seed_mean("outer_center_he_rama"),
                "outer_anycore_he_psea": _seed_mean("outer_anycore_he_psea"),
            }

    summary = {
        "engine_version": git_version(base.ENGINE_DIR),
        "seeds": list(SEEDS),
        "cluster_radius_A": 2.5,
        "disp_cap_A": 0.50,
        "thresholds": {"plddt_gt": 70.0, "iptm_gt": 0.70, "ref_bb_rmsd_lt": 2.5, "max_dtorsion_lt": 60.0},
        "upstream_unified": up_agg,
        "regression_and_decomposition": reg_info,
    }
    write_json(out_dir / "summary.json", summary)

    # Render concise REPORT.md
    lines = [
        "# P0 统一可回放评测、全 28 靶统一口径重算与 AF3 失败分项报告",
        "",
        f"- **引擎版本**：`{summary['engine_version']['commit']}`（`dirty={summary['engine_version']['dirty']}`）；耗时 `{time.perf_counter()-t0:.1f} s`（纯 CPU，零 AF3 重跑）",
        f"- **逐槽零偏差回归**：`v5_old_old`、`v5_old_new`、`v5_new_new` 全部 `79/79` 槽位与归档 `p@10` 逐槽完全一致；规则 1 替换数 `18`（`L6-10: 4, L11-15: 11, L16-20: 3`）；`Hit = 37`，`Hit_60 = 29 → 32`（`L6-10: +2, L11-15: +0, L16-20: +1`）。",
        "",
        "## 一、全 28 靶统一口径上游重算（3 种子 `[42,101,102]` 每种子总和均值，四种二级结构口径严格分离）",
        "",
        "| 范围 | 核心独立重聚簇 (`1211 → v5`) | 外层核心覆盖簇 (`1211 → v5`) | 核心簇代表 P-SEA H/E (`1211 → v5`) | 核心簇代表 Rama≥45% H/E (`1211 → v5`) | 外层中心 Rama≥45% H/E (`1211 → v5`) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for scope in ("ALL28", "ALL28_L6-10", "ALL28_L11-15", "ALL28_L6-15", "ALL28_L16-20", "DEV14", "NEW14"):
        a, b = up_agg[scope]["1211"], up_agg[scope]["v5"]
        def fmt(col):
            ra = b[col] / a[col] if a[col] > 0 else float("inf")
            return f"{a[col]:.1f} → **{b[col]:.1f}** ({ra:.2f}×)"
        lines.append(
            f"| `{scope}` | {fmt('core_recluster_clusters')} | {fmt('outer_core_covered')} "
            f"| {fmt('core_reclust_he_psea')} | {fmt('core_reclust_he_rama')} | {fmt('outer_center_he_rama')} |"
        )

    lines.extend([
        "",
        "## 二、`v5 (old_rank_new_rep)` 全 84 槽 AF3 失败分项（拆分刚体漂移与内部形变，`p@10` 最佳预测）",
        "",
        "| 长度段 | 严格 `Hit_60` | 仅扭转失败 (`Hit`) | 高置信刚体漂移 (`self<1.5Å`) | 高置信部分形变 (`1.5–2.5Å`) | 高置信内部构象改变 (`self≥2.5Å`) | 低置信但自身形状近 (`self<1.5Å`) | 低置信且内部形变 (`self≥1.5Å`) | 空槽 |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for bkt in ("L6-10", "L11-15", "L16-20", "ALL"):
        d = reg_info["v5_old_new_slot_failure_decomp"][bkt]["by_drift_vs_shape"]
        lines.append(
            f"| `{bkt}` | {d.get('STRICT_HIT60',0)} | {d.get('HIT_ONLY_TORSION_FAIL',0)} "
            f"| {d.get('CONF_OK_RIGID_DRIFT(self<1.5A)',0)} | {d.get('CONF_OK_PARTIAL_SHAPE(1.5<=self<2.5A)',0)} "
            f"| {d.get('CONF_OK_INTERNAL_FOLD_DIFF(self>=2.5A)',0)} | {d.get('LOW_CONF_SELF_OK(self<1.5A)',0)} "
            f"| {d.get('LOW_CONF_INTERNAL_DIFF(self>=1.5A)',0)} | {d.get('EMPTY_SLOT',0)} |"
        )
    (out_dir / "REPORT.md").write_text("\n".join(lines) + "\n")
    print(f"[P0] Report written to {out_dir / 'REPORT.md'}", flush=True)


if __name__ == "__main__":
    main()
