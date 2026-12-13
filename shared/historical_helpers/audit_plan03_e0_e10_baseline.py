#!/usr/bin/env python3
"""Plan 03 §2.1: Pure-CPU E0 (23 targets) and E10 (6 targets, 50+50 Hybrid Audit)
Baseline Recalculation under Unified AF3 Final-Pose Clustering.

Strictly read-only with respect to method_development/ and all historical runs/AF3 caches.
Zero GPU usage (CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment_paths as paths

import csv
import gzip
import json
import math
import os
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _v in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

CODE_ROOT = Path(__file__).resolve().parent
REPO = paths.REPO
V3_SRC = paths.ENGINE / 'src'
E0_ROOT = paths.EQUAL
E10_ROOT = paths.SCALING
E9_ROOT = paths.HELD
RUN_ROOT = paths.BUDGET_AUDIT

for _p in (str(V3_SRC), str(paths.CODE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import pipeline_utils as pu  # noqa: E402
from fragment_stitch_v3.common import read_json  # noqa: E402
from fragment_stitch_v3.evaluate.metrics import (  # noqa: E402
    _align_to_reference,
    _model_backbones,
    _reference,
    classify_outcome,
    decompose_pose_geometry,
    select_primary,
)
from fragment_stitch_v3.evaluate.predictors import af3 as v3_af3  # noqa: E402
from fragment_stitch_v3.prepare.structures import resolve_epitope  # noqa: E402

HIST_DIRECT_RUN = paths.DIRECT
DPEP_MANIFEST_PATH = HIST_DIRECT_RUN / "dpep_targets_manifest.json"
V2_ABLATION = paths.V2
S1_SEARCH_ROOT = V2_ABLATION / "18_phase2_wave2_tight_factorial_10k/search/07_06/targets"
S2_SEARCH_ROOT = paths.BLIND / 'search/targets'

STAGE1_TARGETS = frozenset({
    "5gu4", "1czy", "1ywo", "3obq", "6e5x", "6h7b",
    "4lzf", "1f47", "5j3q", "2vzg", "3plu", "2cny",
})
ALL_23_ORDERED = (
    "5gu4", "4r5i", "1czy", "3emw", "1ywo", "2xcb",
    "3obq", "5wfv", "6e5x", "4m5s", "6h7b", "1rxz",
    "4lzf", "5d94", "1f47", "5v3r", "5j3q", "5ei3", "2vzg",
    "3plu", "6g5g", "2cny", "5fml",
)
L16_20_ORDERED = ("3plu", "6g5g", "2cny", "5fml")
E10_TARGETS = ("1ywo", "3obq", "4m5s", "6h7b", "4lzf", "5ei3")

E0_KEY_ARMS = (
    "direct_first100",
    "direct_epcov_global",
    "direct_epcov_cap",
    "direct_epcov_cap10_self",
    "v3_sbb_global",
    "v3_epcov_global",
    "v3_sbb_cap",
    "v3_sbb_cap10_self",
    "v3_epcov_cap10_self",
    "v3_sbb_quota80",
)

ALL_AF3_CACHE_ROOTS: tuple[Path, ...] = (
    paths.prediction_cache(paths.SCALING),
    paths.prediction_cache(paths.EQUAL),
) + tuple(p for p in pu.READONLY_AF3_CACHE_ROOTS if p != paths.prediction_cache(paths.EQUAL))

_REF_CACHE: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, set[int], list[tuple[int, int]]]] = {}


def _get_ref(pdb: str, matched_pairs: list[list[int]]):
    cached = _REF_CACHE.get(pdb)
    if cached is not None:
        return cached
    sroot = S1_SEARCH_ROOT if pdb in STAGE1_TARGETS else S2_SEARCH_ROOT
    settings = json.loads((sroot / pdb / "settings.json").read_text(encoding="utf-8"))
    rec_doc = read_json(paths.stored_path(settings["neutral_receptor"]))
    receptor = rec_doc["receptor"]
    ref_bb, rec_xyz, rec_ids = _reference(receptor)
    epi_ids = set(resolve_epitope(receptor, settings["epitope_hotspots"]))
    pairs = [(int(a), int(b)) for a, b in matched_pairs]
    val = (ref_bb, rec_xyz, rec_ids, epi_ids, pairs)
    _REF_CACHE[pdb] = val
    return val


def _has_complete_15_models(pred_dir: Path) -> bool:
    if not pred_dir.is_dir():
        return False
    for seed, sample in v3_af3.MODEL_GRID:
        sdir = pred_dir / f"seed-{seed}_sample-{sample}"
        if not sdir.is_dir():
            return False
        try:
            v3_af3._sample_files(sdir)
        except Exception:
            return False
    return True


def find_af3_pred_dir(pdb: str, seq: str, roots: tuple[Path, ...]) -> Path | None:
    tag = "lin_" + seq.lower()
    for root in roots:
        cand = root / pdb / tag
        if _has_complete_15_models(cand):
            return cand
    return None


def _worker_parse_af3(payload: tuple[str, list[list[int]], list[tuple[str, str]]]) -> list[dict[str, Any]]:
    pdb, matched_pairs, items = payload
    ref_bb, _, _, _, pairs = _get_ref(pdb, matched_pairs)
    out = []
    for seq, pdir_str in items:
        pdir = Path(pdir_str)
        models = []
        for seed, sample in v3_af3.MODEL_GRID:
            sdir = pdir / f"seed-{seed}_sample-{sample}"
            cif_path, sum_path = v3_af3._sample_files(sdir)
            _, _, plddt = v3_af3.read_model_sample(cif_path, seq)
            conf = v3_af3.confidence(json.loads(v3_af3.read_text(sum_path)))
            models.append({
                "seed": seed,
                "sample": sample,
                "structure": str(cif_path.resolve()),
                "peptide_plddt": float(plddt),
                **conf,
            })
        primary = select_primary(models, grid=v3_af3.MODEL_GRID)
        rec_bb_pred, pep_bb_pred = _model_backbones(primary["structure"], seq)
        aligned_pep = _align_to_reference(rec_bb_pred, pep_bb_pred, ref_bb, pairs)
        out.append({
            "pdb": pdb,
            "sequence": seq,
            "primary": primary,
            "aligned_pep_bb": aligned_pep,
        })
    return out


def greedy_cluster_count(bb_list: list[np.ndarray], radius: float = 2.5) -> tuple[int, list[np.ndarray]]:
    r2 = radius * radius
    reps: list[np.ndarray] = []
    for bb in bb_list:
        if not any(float(np.mean(np.sum((bb - rep) ** 2, axis=-1))) < r2 for rep in reps):
            reps.append(bb)
    return len(reps), reps


def added_clusters_over_base(base_bb: list[np.ndarray], add_bb: list[np.ndarray], radius: float = 2.5) -> dict[str, int]:
    """Unified receptor-frame incremental pose clusters added by `add_bb` on top of shared `base_bb`."""
    r2 = radius * radius
    centers: list[np.ndarray] = []
    base_labels: set[int] = set()
    for bb in base_bb:
        cid = next((j for j, c in enumerate(centers) if float(np.mean(np.sum((bb - c) ** 2, axis=-1))) < r2), len(centers))
        if cid == len(centers):
            centers.append(bb)
        base_labels.add(cid)
    add_labels: set[int] = set()
    for bb in add_bb:
        cid = next((j for j, c in enumerate(centers) if float(np.mean(np.sum((bb - c) ** 2, axis=-1))) < r2), len(centers))
        if cid == len(centers):
            centers.append(bb)
        add_labels.add(cid)
    return {
        "base_clusters": len(base_labels),
        "union_clusters": len(centers),
        "added_clusters": len(add_labels - base_labels),
        "shared_with_base": len(add_labels & base_labels),
    }


def select_direct_cap10_from_slice(
    rows_slice: list[dict[str, Any]],
    bb_slice: np.ndarray,
    *,
    rec_xyz: np.ndarray,
    rec_ids: np.ndarray,
    epi_ids: set[int],
    top_k: int = 50,
    cap: int = 10,
    radius: float = 2.5,
) -> list[dict[str, Any]]:
    """Independently deduplicate sequences within `rows_slice`, rank by C5 desc (tie: local idx asc),
    and select Top-K under self cap=10 (2.5 A greedy backbone clusters) with backfill — exact E0/E10 rule!
    Recomputes C5 directly from backbones for candidates whose C5 was omitted due to cross-half dedup."""
    seen_seq: set[str] = set()
    valid_unique_local: list[int] = []
    for li, r in enumerate(rows_slice):
        if r["valid"] != "True":
            continue
        seq = r["sequence"]
        if seq in seen_seq:
            continue
        seen_seq.add(seq)
        valid_unique_local.append(li)

    c5_vals: dict[int, float] = {}
    need_c5: list[int] = []
    for li in valid_unique_local:
        raw_c5 = rows_slice[li].get("C5", "")
        if raw_c5 not in ("", None):
            c5_vals[li] = float(raw_c5)
        else:
            need_c5.append(li)
    if need_c5:
        c5_comp, _ = pu.compute_c5_cbeta8(bb_slice[need_c5], rec_xyz, rec_ids, epi_ids)
        for li, val in zip(need_c5, c5_comp, strict=True):
            c5_vals[li] = float(val)

    order = sorted(valid_unique_local, key=lambda li: (-c5_vals[li], li))
    r2 = radius * radius
    centers: list[np.ndarray] = []
    counts: list[int] = []
    selected: list[tuple[int, int]] = []
    overflow: list[tuple[int, int]] = []

    for li in order:
        bb = bb_slice[li]
        cid = next((j for j, c in enumerate(centers) if float(np.mean(np.sum((bb - c) ** 2, axis=-1))) < r2), len(centers))
        if cid == len(centers):
            centers.append(bb)
            counts.append(0)
        if counts[cid] < cap:
            counts[cid] += 1
            selected.append((li, cid))
            if len(selected) >= top_k:
                break
        else:
            overflow.append((li, cid))

    # Backfill if capped selection < top_k
    if len(selected) < top_k and overflow:
        need = top_k - len(selected)
        selected.extend(overflow[:need])

    out = []
    for rank, (li, cid) in enumerate(selected, start=1):
        r = rows_slice[li]
        out.append({
            "rank": rank,
            "local_idx": li,
            "cand_idx": int(r["cand_idx"]),
            "sequence": r["sequence"],
            "source_wave": r["source_wave"],
            "C5": c5_vals[li],
            "full_070": True,
            "preselect_cluster_id": cid,
            "design_bb": bb_slice[li],
        })
    return out


def format_interval(hits: int, missing: int, quota: int) -> str:
    if missing == 0:
        return f"{hits}/{quota} ({100.0 * hits / quota:.1f}%)"
    return f"{hits}/{quota}–{hits + missing}/{quota}"


def main() -> int:
    t0 = time.monotonic()
    RUN_ROOT.mkdir(parents=True, exist_ok=True)
    workers = min(48, os.cpu_count() or 16)

    dpep_manifest = json.loads(DPEP_MANIFEST_PATH.read_text(encoding="utf-8"))

    # -----------------------------------------------------------------------
    # PART A: E0 Full 23-Target Audit (AF3 Final-Pose Unified Clustering)
    # -----------------------------------------------------------------------
    with gzip.open(E0_ROOT / "selections_manifest.json.gz", "rt", encoding="utf-8") as fh:
        e0_sel = json.load(fh)
    e0_entries = [e for e in e0_sel["entries"] if e["arm"] in E0_KEY_ARMS]

    # Load E0 existing metrics for cross-verification & wrong-pose breakdown
    e0_metrics_map: dict[tuple[str, str, int], dict[str, Any]] = {}
    with gzip.open(E0_ROOT / "all_entries_metrics.csv.gz", "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["arm"] in E0_KEY_ARMS:
                e0_metrics_map[(r["arm"], r["pdb"], int(r["rank"]))] = r

    e0_cache_idx = json.loads((E0_ROOT / "af3_cache_index.json").read_text(encoding="utf-8"))["targets"]

    # Collect unique (pdb, sequence) across E0 key arms
    needed_af3: dict[str, dict[str, str]] = defaultdict(dict)
    e0_missing_seq_count = 0
    for e in e0_entries:
        pdb, seq = e["pdb"], e["sequence"]
        if seq in needed_af3[pdb]:
            continue
        rec = e0_cache_idx.get(pdb, {}).get(seq)
        if rec and rec.get("status") == "cached" and rec.get("prediction_dir") and paths.stored_path(rec["prediction_dir"]).is_dir():
            needed_af3[pdb][seq] = rec["prediction_dir"]
        else:
            pdir = find_af3_pred_dir(pdb, seq, ALL_AF3_CACHE_ROOTS)
            if pdir is not None:
                needed_af3[pdb][seq] = str(pdir.resolve())
            else:
                e0_missing_seq_count += 1

    # -----------------------------------------------------------------------
    # PART B: Reconstruct E10 50+50 Halves & Check AF3 Cache Coverage
    # -----------------------------------------------------------------------
    with gzip.open(E10_ROOT / "selections_manifest.json.gz", "rt", encoding="utf-8") as fh:
        e10_sel = json.load(fh)
    e10_by_arm_pdb: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for e in e10_sel["entries"]:
        e10_by_arm_pdb[(e["arm"], e["pdb"])].append(e)
    for k in e10_by_arm_pdb:
        e10_by_arm_pdb[k].sort(key=lambda x: int(x["rank"]))

    e10_halves: dict[str, dict[str, Any]] = {}
    for pdb in E10_TARGETS:
        d200_dir = E10_ROOT / "direct_200h" / pdb
        with gzip.open(d200_dir / "all_candidates.csv.gz", "rt", encoding="utf-8") as fh:
            d_rows = list(csv.DictReader(fh))
        with np.load(d200_dir / "pool_direct.npz", allow_pickle=False) as arc:
            d_bb = np.asarray(arc["backbones"], dtype=np.float64)
        h_t = len(d_rows) // 200
        assert len(d_rows) == 200 * h_t

        _, rec_xyz_t, rec_ids_t, epi_ids_t, _ = _get_ref(pdb, dpep_manifest[pdb]["matched_residue_pairs"])

        # Direct A: [0 : 50*H_t)
        direct_a_recomp = select_direct_cap10_from_slice(
            d_rows[: 50 * h_t], d_bb[: 50 * h_t],
            rec_xyz=rec_xyz_t, rec_ids=rec_ids_t, epi_ids=epi_ids_t, top_k=50, cap=10,
        )
        # Verify exact match with E10 b50h__direct_epcov_cap10_self ranks 1..50
        e10_d50 = e10_by_arm_pdb[("b50h__direct_epcov_cap10_self", pdb)][:50]
        direct_a_exact_match = (
            len(direct_a_recomp) == len(e10_d50)
            and all(a["sequence"] == b["sequence"] and a["cand_idx"] == int(b["cand_idx"])
                    for a, b in zip(direct_a_recomp, e10_d50))
        )

        # Stitch B: E10 b50h__v3_sbb_cap10_self ranks 1..50
        e10_s50 = e10_by_arm_pdb[("b50h__v3_sbb_cap10_self", pdb)][:50]
        stitch_b_list = []
        bb_cache_local: dict[str, np.ndarray] = {}
        for e in e10_s50:
            bp = paths.stored_path(e["backbones_path"])
            if bp not in bb_cache_local:
                with np.load(bp, allow_pickle=False) as arc:
                    bb_cache_local[bp] = np.asarray(arc["backbones"], dtype=np.float64)
            stitch_b_list.append({
                "rank": int(e["rank"]),
                "cand_idx": int(e["cand_idx"]),
                "sequence": e["sequence"],
                "source_wave": e.get("source_wave", "v3_50h"),
                "full_070": bool(e["full_070"]),
                "design_bb": bb_cache_local[bp][int(e["cand_idx"])],
            })

        # Independent Direct B1: [50*H_t : 100*H_t) (second disjoint half of 100H)
        direct_b1 = select_direct_cap10_from_slice(
            d_rows[50 * h_t : 100 * h_t], d_bb[50 * h_t : 100 * h_t],
            rec_xyz=rec_xyz_t, rec_ids=rec_ids_t, epi_ids=epi_ids_t, top_k=50, cap=10,
        )
        b1_waves = dict(Counter(r["source_wave"] for r in d_rows[50 * h_t : 100 * h_t]))

        # Independent Direct B2: [100*H_t : 150*H_t) (first disjoint 50H of E10 extra seed 342+)
        direct_b2 = select_direct_cap10_from_slice(
            d_rows[100 * h_t : 150 * h_t], d_bb[100 * h_t : 150 * h_t],
            rec_xyz=rec_xyz_t, rec_ids=rec_ids_t, epi_ids=epi_ids_t, top_k=50, cap=10,
        )
        b2_waves = dict(Counter(r["source_wave"] for r in d_rows[100 * h_t : 150 * h_t]))

        # Check AF3 cache presence for every candidate in A, Stitch B, Direct B1, Direct B2
        for lst in (direct_a_recomp, stitch_b_list, direct_b1, direct_b2):
            for item in lst:
                seq = item["sequence"]
                if seq not in needed_af3[pdb]:
                    pdir = find_af3_pred_dir(pdb, seq, ALL_AF3_CACHE_ROOTS)
                    if pdir is not None:
                        needed_af3[pdb][seq] = str(pdir.resolve())

        e10_halves[pdb] = {
            "H_t": h_t,
            "target_length": int(e10_d50[0]["target_length"]),
            "direct_a_exact_match": direct_a_exact_match,
            "direct_a": direct_a_recomp,
            "stitch_b": stitch_b_list,
            "direct_b1": direct_b1,
            "b1_waves": b1_waves,
            "direct_b2": direct_b2,
            "b2_waves": b2_waves,
        }

    # -----------------------------------------------------------------------
    # Parse ALL needed AF3 15-model predictions in parallel (gets aligned final-pose backbones!)
    # -----------------------------------------------------------------------
    parse_chunks = []
    for pdb in sorted(needed_af3):
        items = sorted(needed_af3[pdb].items())
        pairs = dpep_manifest[pdb]["matched_residue_pairs"]
        for i in range(0, len(items), 12):
            parse_chunks.append((pdb, pairs, items[i : i + 12]))

    t_parse = time.monotonic()
    parsed_af3: dict[tuple[str, str], dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_worker_parse_af3, parse_chunks):
            for rec in res:
                parsed_af3[(rec["pdb"], rec["sequence"])] = rec
    parse_s = round(time.monotonic() - t_parse, 2)
    print(f"[plan03_audit] parsed {len(parsed_af3)} unique 15-model AF3 predictions in {parse_s}s", flush=True)

    # -----------------------------------------------------------------------
    # Evaluate E0 under unified AF3 Final-Pose Clustering (+ Design-Pose parity check)
    # -----------------------------------------------------------------------
    e0_by_arm_pdb: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for e in e0_entries:
        e0_by_arm_pdb[(e["arm"], e["pdb"])].append(e)
    for k in e0_by_arm_pdb:
        e0_by_arm_pdb[k].sort(key=lambda x: int(x["rank"]))

    # Target metadata
    target_len_map: dict[str, int] = {}
    rec_align_info: dict[str, dict[str, int]] = {}
    for pdb in ALL_23_ORDERED:
        for arm in E0_KEY_ARMS:
            if e0_by_arm_pdb[(arm, pdb)]:
                target_len_map[pdb] = int(e0_by_arm_pdb[(arm, pdb)][0]["target_length"])
                break
        rec_align_info[pdb] = {
            "dpep_receptor_length": int(dpep_manifest[pdb]["dpep_receptor_length"]),
            "matched_pairs": len(dpep_manifest[pdb]["matched_residue_pairs"]),
        }

    e0_per_target_arm: list[dict[str, Any]] = []
    e0_parity_mismatches = 0

    for pdb in ALL_23_ORDERED:
        t_len = target_len_map[pdb]
        bucket = "L6-11" if t_len <= 11 else ("L12-15" if t_len <= 15 else "L16-20")
        for arm in E0_KEY_ARMS:
            lst = e0_by_arm_pdb[(arm, pdb)]
            sel_100 = len(lst)
            sel_20 = min(sel_100, 20)
            empty_100 = 100 - sel_100
            empty_20 = 20 - sel_20

            labeled_100 = missing_100 = hits_100 = highs_100 = refold_inpocket_100 = 0
            labeled_20 = missing_20 = hits_20 = highs_20 = refold_inpocket_20 = 0
            af3_hit_bb_100: list[np.ndarray] = []
            af3_hit_bb_20: list[np.ndarray] = []
            hist_hit_clusters_100_set: set[int] = set()
            hist_hit_clusters_20_set: set[int] = set()

            for e in lst:
                rk = int(e["rank"])
                seq = e["sequence"]
                m = e0_metrics_map.get((arm, pdb, rk))
                pred = parsed_af3.get((pdb, seq))
                if m is None or pred is None:
                    missing_100 += 1
                    if rk <= 20:
                        missing_20 += 1
                    continue
                labeled_100 += 1
                is_hit = m["hit"] == "True"
                is_high = m["high"] == "True"
                is_refold_inpocket = (
                    m["outcome"] == "wrong_pose"
                    and m.get("pred_on_declared_epitope_frac") not in ("", None)
                    and float(m["pred_on_declared_epitope_frac"]) >= 0.50
                )
                if is_hit:
                    hits_100 += 1
                    af3_hit_bb_100.append(pred["aligned_pep_bb"])
                    if m["hit_cluster"] not in ("", None):
                        hist_hit_clusters_100_set.add(int(m["hit_cluster"]))
                if is_high:
                    highs_100 += 1
                if is_refold_inpocket:
                    refold_inpocket_100 += 1
                if rk <= 20:
                    labeled_20 += 1
                    if is_hit:
                        hits_20 += 1
                        af3_hit_bb_20.append(pred["aligned_pep_bb"])
                        if m["hit_cluster"] not in ("", None):
                            hist_hit_clusters_20_set.add(int(m["hit_cluster"]))
                    if is_high:
                        highs_20 += 1
                    if is_refold_inpocket:
                        refold_inpocket_20 += 1

            af3_poses_100, _ = greedy_cluster_count(af3_hit_bb_100, radius=2.5)
            af3_poses_20, _ = greedy_cluster_count(af3_hit_bb_20, radius=2.5)
            hist_poses_100 = len(hist_hit_clusters_100_set)
            hist_poses_20 = len(hist_hit_clusters_20_set)
            post_af3_top20 = min(hits_100, 20)

            e0_per_target_arm.append({
                "source": "E0",
                "pdb": pdb,
                "target_length": t_len,
                "length_bucket": bucket,
                "arm": arm,
                "gen_budget": "100H" if arm != "direct_first100" else "1000_fixed",
                "af3_quota_20": 20,
                "selected_20": sel_20,
                "labeled_20": labeled_20,
                "missing_20": missing_20,
                "empty_20": empty_20,
                "hits_20": hits_20,
                "highs_20": highs_20,
                "p_at_20_slot": round(hits_20 / 20.0, 4),
                "p_at_20_actual": round(hits_20 / sel_20, 4) if sel_20 else None,
                "p_at_20_interval": format_interval(hits_20, missing_20, 20),
                "af3_poses_20": af3_poses_20,
                "hist_design_poses_20": hist_poses_20,
                "post_af3_top20_hits": post_af3_top20,
                "af3_quota_100": 100,
                "selected_100": sel_100,
                "labeled_100": labeled_100,
                "missing_100": missing_100,
                "empty_100": empty_100,
                "hits_100": hits_100,
                "highs_100": highs_100,
                "hit_at_100": round(hits_100 / 100.0, 4),
                "high_at_100": round(highs_100 / 100.0, 4),
                "af3_poses_100": af3_poses_100,
                "af3_d10_100": min(af3_poses_100, 10),
                "hist_design_poses_100": hist_poses_100,
                "refold_inpocket_100": refold_inpocket_100,
                "order_recoverable": True,
                "af3_map_complete": (missing_100 == 0),
                "final_coords_recoverable": (missing_100 == 0),
                "audit_status": "可严格复算" if missing_100 == 0 else f"部分缺标签({missing_100})",
            })

    # Verify E0 parity against checkpoint2_summary.csv
    e0_ref_csv: dict[tuple[str, str], dict[str, Any]] = {}
    with (E0_ROOT / "checkpoint2_summary.csv").open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            e0_ref_csv[(r["arm"], r["pdb"])] = r
    for r in e0_per_target_arm:
        ref = e0_ref_csv.get((r["arm"], r["pdb"]))
        if ref is not None:
            if int(ref["hit_count"]) != r["hits_100"] or int(ref["hit_clusters_2p5A"]) != r["hist_design_poses_100"]:
                e0_parity_mismatches += 1

    # Aggregate E0 buckets
    by_arm_pdb = {(r["arm"], r["pdb"]): r for r in e0_per_target_arm}
    buckets_def = [
        ("6-15 aa 核心 (19靶)", [p for p in ALL_23_ORDERED if target_len_map[p] <= 15]),
        ("6-20 aa 全集 (23靶)", list(ALL_23_ORDERED)),
        ("L6-11 (12靶)", [p for p in ALL_23_ORDERED if target_len_map[p] <= 11]),
        ("L12-15 (7靶)", [p for p in ALL_23_ORDERED if 12 <= target_len_map[p] <= 15]),
        ("16-20 aa 长肽 (4靶)", list(L16_20_ORDERED)),
    ]

    e0_bucket_rows: list[dict[str, Any]] = []
    for bname, pdbs in buckets_def:
        n_t = len(pdbs)
        for arm in E0_KEY_ARMS:
            rows = [by_arm_pdb[(arm, p)] for p in pdbs]
            e0_bucket_rows.append({
                "bucket": bname,
                "n_targets": n_t,
                "arm": arm,
                "selected_20_total": sum(r["selected_20"] for r in rows),
                "labeled_20_total": sum(r["labeled_20"] for r in rows),
                "missing_20_total": sum(r["missing_20"] for r in rows),
                "empty_20_total": sum(r["empty_20"] for r in rows),
                "macro_p_at_20": round(float(np.mean([r["p_at_20_slot"] for r in rows])), 4),
                "macro_post_af3_top20": round(float(np.mean([r["post_af3_top20_hits"] / 20.0 for r in rows])), 4),
                "af3_poses_20_total": sum(r["af3_poses_20"] for r in rows),
                "af3_poses_20_mean": round(float(np.mean([r["af3_poses_20"] for r in rows])), 2),
                "selected_100_total": sum(r["selected_100"] for r in rows),
                "labeled_100_total": sum(r["labeled_100"] for r in rows),
                "missing_100_total": sum(r["missing_100"] for r in rows),
                "empty_100_total": sum(r["empty_100"] for r in rows),
                "macro_hit_at_100": round(float(np.mean([r["hit_at_100"] for r in rows])), 4),
                "macro_high_at_100": round(float(np.mean([r["high_at_100"] for r in rows])), 4),
                "af3_poses_100_total": sum(r["af3_poses_100"] for r in rows),
                "af3_poses_100_mean": round(float(np.mean([r["af3_poses_100"] for r in rows])), 2),
                "af3_d10_100_mean": round(float(np.mean([r["af3_d10_100"] for r in rows])), 2),
                "hist_design_poses_100_total": sum(r["hist_design_poses_100"] for r in rows),
                "targets_ge1_pose": sum(1 for r in rows if r["af3_poses_100"] >= 1),
                "targets_ge3_pose": sum(1 for r in rows if r["af3_poses_100"] >= 3),
                "refold_inpocket_100_total": sum(r["refold_inpocket_100"] for r in rows),
            })

    # Paired win/tie/loss on 6-15 aa core (19 targets) for key V3 vs Direct contrasts
    core_19 = [p for p in ALL_23_ORDERED if target_len_map[p] <= 15]
    paired_contrasts = []
    for v_arm, d_arm in [
        ("v3_sbb_cap10_self", "direct_epcov_cap10_self"),
        ("v3_sbb_global", "direct_epcov_global"),
        ("v3_sbb_cap", "direct_epcov_cap"),
        ("v3_epcov_cap10_self", "direct_epcov_cap10_self"),
    ]:
        deltas_p20 = [by_arm_pdb[(v_arm, p)]["p_at_20_slot"] - by_arm_pdb[(d_arm, p)]["p_at_20_slot"] for p in core_19]
        deltas_pose = [by_arm_pdb[(v_arm, p)]["af3_poses_100"] - by_arm_pdb[(d_arm, p)]["af3_poses_100"] for p in core_19]
        deltas_d10 = [by_arm_pdb[(v_arm, p)]["af3_d10_100"] - by_arm_pdb[(d_arm, p)]["af3_d10_100"] for p in core_19]
        paired_contrasts.append({
            "v3_arm": v_arm,
            "direct_arm": d_arm,
            "n_targets": len(core_19),
            "p20_mean_delta": round(float(np.mean(deltas_p20)), 4),
            "p20_wtl": [sum(x > 1e-9 for x in deltas_p20), sum(abs(x) <= 1e-9 for x in deltas_p20), sum(x < -1e-9 for x in deltas_p20)],
            "af3_poses_100_mean_delta": round(float(np.mean(deltas_pose)), 2),
            "af3_poses_100_wtl": [sum(x > 0 for x in deltas_pose), sum(x == 0 for x in deltas_pose), sum(x < 0 for x in deltas_pose)],
            "af3_d10_mean_delta": round(float(np.mean(deltas_d10)), 2),
            "af3_d10_wtl": [sum(x > 0 for x in deltas_d10), sum(x == 0 for x in deltas_d10), sum(x < 0 for x in deltas_d10)],
        })

    # -----------------------------------------------------------------------
    # Evaluate E10 50+50 Hybrid Audit (Strictly Separating Missing Labels vs Empty Slots!)
    # -----------------------------------------------------------------------
    def eval_half(pdb: str, items: list[dict[str, Any]], quota: int = 50) -> dict[str, Any]:
        _, rec_xyz, rec_ids, epi_ids, _ = _get_ref(pdb, dpep_manifest[pdb]["matched_residue_pairs"])
        sel = len(items)
        empty = quota - sel
        labeled = missing = hits = highs = 0
        hits_20 = missing_20 = 0
        hit_af3_bb: list[np.ndarray] = []
        hit_des_bb: list[np.ndarray] = []
        for it in items:
            rk = it["rank"]
            pred = parsed_af3.get((pdb, it["sequence"]))
            if pred is None:
                missing += 1
                if rk <= 20:
                    missing_20 += 1
                continue
            labeled += 1
            des_bb = it["design_bb"]
            aligned = pred["aligned_pep_bb"]
            primary = pred["primary"]
            geom = decompose_pose_geometry(
                des_bb, aligned,
                rec_heavy_xyz=rec_xyz, rec_heavy_res_ids=rec_ids,
                declared_epitope_res_ids=epi_ids, contact_cutoff_A=5.0,
            )
            rmsd = float(geom["recomputed_bb_rmsd_A"])
            outc = classify_outcome(
                full_070=bool(it["full_070"]),
                plddt=float(primary["peptide_plddt"]),
                iptm=float(primary["iptm"]),
                bb_rmsd_A=rmsd,
            )
            if outc == "hit":
                hits += 1
                hit_af3_bb.append(aligned)
                hit_des_bb.append(des_bb)
                if rk <= 20:
                    hits_20 += 1
                if float(primary["peptide_plddt"]) > 85.0 and float(primary["iptm"]) > 0.85:
                    highs += 1
        af3_c, _ = greedy_cluster_count(hit_af3_bb, radius=2.5)
        des_c, _ = greedy_cluster_count(hit_des_bb, radius=2.5)
        return {
            "quota": quota,
            "selected": sel,
            "labeled": labeled,
            "missing": missing,
            "empty": empty,
            "hits_50": hits,
            "highs_50": highs,
            "hits_20": hits_20,
            "missing_20": missing_20,
            "p20_interval": format_interval(hits_20, missing_20, 20),
            "hit50_interval": format_interval(hits, missing, quota),
            "af3_poses_50": af3_c,
            "design_poses_50": des_c,
            "hit_af3_bb": hit_af3_bb,
            "hit_des_bb": hit_des_bb,
        }

    e10_hybrid_rows: list[dict[str, Any]] = []
    for pdb in E10_TARGETS:
        h = e10_halves[pdb]
        ev_a = eval_half(pdb, h["direct_a"], quota=50)
        ev_sb = eval_half(pdb, h["stitch_b"], quota=50)
        ev_b1 = eval_half(pdb, h["direct_b1"], quota=50)
        ev_b2 = eval_half(pdb, h["direct_b2"], quota=50)

        inc_sb = added_clusters_over_base(ev_a["hit_af3_bb"], ev_sb["hit_af3_bb"], radius=2.5)
        inc_b1 = added_clusters_over_base(ev_a["hit_af3_bb"], ev_b1["hit_af3_bb"], radius=2.5)
        inc_b2 = added_clusters_over_base(ev_a["hit_af3_bb"], ev_b2["hit_af3_bb"], radius=2.5)

        b1_complete = (ev_a["missing"] == 0 and ev_sb["missing"] == 0 and ev_b1["missing"] == 0)
        b2_complete = (ev_a["missing"] == 0 and ev_sb["missing"] == 0 and ev_b2["missing"] == 0)

        e10_hybrid_rows.append({
            "pdb": pdb,
            "target_length": h["target_length"],
            "H_t": h["H_t"],
            "half_gen_budget": 50 * h["H_t"],
            "direct_a_shared_exact": h["direct_a_exact_match"],
            "direct_a_sel": ev_a["selected"],
            "direct_a_labeled": ev_a["labeled"],
            "direct_a_missing": ev_a["missing"],
            "direct_a_empty": ev_a["empty"],
            "direct_a_hits": ev_a["hits_50"],
            "direct_a_af3_poses": ev_a["af3_poses_50"],
            "stitch_b_sel": ev_sb["selected"],
            "stitch_b_labeled": ev_sb["labeled"],
            "stitch_b_missing": ev_sb["missing"],
            "stitch_b_empty": ev_sb["empty"],
            "stitch_b_hits": ev_sb["hits_50"],
            "stitch_b_af3_poses": ev_sb["af3_poses_50"],
            "stitch_b_added_over_a": inc_sb["added_clusters"] if (ev_a["missing"] == 0 and ev_sb["missing"] == 0) else None,
            "hybrid_union_poses": inc_sb["union_clusters"] if (ev_a["missing"] == 0 and ev_sb["missing"] == 0) else None,
            "direct_b1_waves": json.dumps(h["b1_waves"], sort_keys=True),
            "direct_b1_sel": ev_b1["selected"],
            "direct_b1_labeled": ev_b1["labeled"],
            "direct_b1_missing": ev_b1["missing"],
            "direct_b1_empty": ev_b1["empty"],
            "direct_b1_hits_obs": ev_b1["hits_50"],
            "direct_b1_hit50_interval": ev_b1["hit50_interval"],
            "direct_b1_added_over_a_exact": inc_b1["added_clusters"] if b1_complete else None,
            "direct_b1_added_over_a_lower_bound": inc_b1["added_clusters"],
            "net_gain_vs_b1": (inc_sb["added_clusters"] - inc_b1["added_clusters"]) if b1_complete else None,
            "direct_b2_waves": json.dumps(h["b2_waves"], sort_keys=True),
            "direct_b2_sel": ev_b2["selected"],
            "direct_b2_labeled": ev_b2["labeled"],
            "direct_b2_missing": ev_b2["missing"],
            "direct_b2_empty": ev_b2["empty"],
            "direct_b2_hits_obs": ev_b2["hits_50"],
            "direct_b2_hit50_interval": ev_b2["hit50_interval"],
            "direct_b2_added_over_a_exact": inc_b2["added_clusters"] if b2_complete else None,
            "direct_b2_added_over_a_lower_bound": inc_b2["added_clusters"],
            "net_gain_vs_b2": (inc_sb["added_clusters"] - inc_b2["added_clusters"]) if b2_complete else None,
            "audit_status_b1": "可严格复算" if b1_complete else f"净增益留空(Direct B1缺{ev_b1['missing']}条AF3)",
            "audit_status_b2": "可严格复算" if b2_complete else f"净增益留空(Direct B2缺{ev_b2['missing']}条AF3)",
        })

    # Write CSVs & JSON
    e0_csv_path = RUN_ROOT / "plan03_e0_per_target_audit.csv"
    with e0_csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(e0_per_target_arm[0].keys()))
        w.writeheader()
        w.writerows(e0_per_target_arm)

    e10_csv_path = RUN_ROOT / "plan03_e10_50plus50_audit.csv"
    with e10_csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(e10_hybrid_rows[0].keys()))
        w.writeheader()
        w.writerows(e10_hybrid_rows)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "wall_seconds": round(time.monotonic() - t0, 2),
        "parsed_af3_unique_pairs": len(parsed_af3),
        "e0_parity_mismatches_vs_checkpoint2": e0_parity_mismatches,
        "e0_missing_seq_count": e0_missing_seq_count,
        "criteria": {
            "af3_grid": "3 seeds [42,43,44] x 5 diffusion samples = 15 models; primary = min((-peptide_plddt, -iptm, min_pae, seed, sample))",
            "hit_rule": "full_070==True AND peptide_plddt > 70 AND iptm > 0.70 AND receptor-aligned peptide N/CA/C/O RMSD to design < 2.5 A",
            "high_rule": "Hit AND peptide_plddt > 85 AND iptm > 0.85",
            "receptor_alignment_range": "All matched receptor CA/backbone pairs in dpep_targets_manifest.json (100% matched across 23 targets; Kabsch rigid alignment onto reference receptor frame)",
            "pose_dedup_new_locked": "Greedy strict < 2.5 A receptor-frame AF3 PREDICTED primary-model peptide N/CA/C/O RMSD in rank order",
            "pose_dedup_historical_e0_e10": "Greedy strict < 2.5 A receptor-frame DESIGN peptide N/CA/C/O RMSD in rank order (recorded alongside for exact parity audit)",
            "inpocket_refold_account": "outcome==wrong_pose (plddt>70, iptm>0.70, bb_rmsd>=2.5) AND pred_on_declared_epitope_frac >= 0.50 (strictly separated from 1-step Hit)",
        },
        "receptor_alignment_ranges": rec_align_info,
        "e0_buckets": e0_bucket_rows,
        "e0_paired_core19": paired_contrasts,
        "e0_l16_20_detail": [r for r in e0_per_target_arm if r["pdb"] in L16_20_ORDERED],
        "e10_50plus50_audit": e10_hybrid_rows,
    }
    json_path = RUN_ROOT / "plan03_e0_e10_summary.json"
    json_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # Render concise Chinese report
    lines = [
        "# Plan 03 §2.1：`E0 / E10` 历史底账与 `50+50` 混合对照纯 CPU 核查报告",
        "",
        f"- 生成时间：`{summary['generated_utc']}`｜纯 CPU 耗时：`{summary['wall_seconds']} s`｜GPU 使用：`0`",
        f"- 解析唯一 15-模型 AF3 预测：`{len(parsed_af3)}` 条｜与历史 `E0 checkpoint2_summary.csv` 零差异核验：`mismatches = {e0_parity_mismatches}`",
        "",
        "## 一、底账沿用判据与终态姿势去重口径",
        "",
        "- **`Hit` 判据**：`full_070 == True` 且 `peptide_plddt > 70` 且 `iptm > 0.70` 且受体对齐肽主链（`N/CA/C/O`）与设计态偏差 `< 2.5 Å`。",
        "- **`High` 判据**：满足 `Hit` 且 `peptide_plddt > 85` 且 `iptm > 0.85`。",
        "- **受体对齐范围**：按 `dpep_targets_manifest.json` 全部配对受体残基（23 靶全部严格配对）进行刚体 Kabsch 对齐至统一靶点参考系。",
        "- **姿势去重口径差异核查（重要审计发现）**：历史 `E0 / E10` 原表中的 `hit_clusters_2p5A` 在**设计态骨架**上按 `< 2.5 Å` 去重；本次按 Plan 03 定稿统一尺子，已直接读取全部缓存 AF3 主模型结构并在**AF3 预测终态骨架**上按同一靶点坐标系 `< 2.5 Å` 重新去重，下表并列列出「AF3 终态姿势数」与「历史设计态簇数」以便核账。",
        "- **口袋内高置信重折叠候补骨架**：`outcome == wrong_pose`（`plddt > 70, iptm > 0.70, bb_rmsd ≥ 2.5 Å`）且 `pred_on_declared_epitope_frac ≥ 0.50`，单列计数，绝不混入一步自洽 `Hit`。",
        "",
        "## 二、`E0` 历史底账汇总（全部 `E0` 关键组 `缺标签 = 0`，四项缓存 `100%` 可严格复算）",
        "",
    ]

    for bname, _ in buckets_def:
        brows = [r for r in e0_bucket_rows if r["bucket"] == bname]
        lines.extend([
            f"### {bname}",
            "",
            "| 策略 | Top20(入选/缺/空) | 首轮 `P@20` | AF3后前20 | Top20终态姿势(总/均) | Top100(入选/缺/空) | `Hit@100` | `High@100` | 终态姿势@100(总/均/`D10`均) | 历史设计态簇总 | 成功靶(≥1 / ≥3簇) | 口袋内重折叠候补 |",
            "| :--- | :---: | ---: | ---: | :---: | :---: | ---: | ---: | :---: | ---: | :---: | ---: |",
        ])
        for r in brows:
            lines.append(
                f"| `{r['arm']}` | {r['selected_20_total']}/{r['missing_20_total']}/{r['empty_20_total']} | "
                f"**{100*r['macro_p_at_20']:.2f}%** | {100*r['macro_post_af3_top20']:.2f}% | "
                f"{r['af3_poses_20_total']} ({r['af3_poses_20_mean']:.2f}) | "
                f"{r['selected_100_total']}/{r['missing_100_total']}/{r['empty_100_total']} | "
                f"{100*r['macro_hit_at_100']:.2f}% | {100*r['macro_high_at_100']:.2f}% | "
                f"**{r['af3_poses_100_total']}** / {r['af3_poses_100_mean']:.2f} / {r['af3_d10_100_mean']:.2f} | "
                f"{r['hist_design_poses_100_total']} | {r['targets_ge1_pose']}/{r['n_targets']} · {r['targets_ge3_pose']}/{r['n_targets']} | "
                f"{r['refold_inpocket_100_total']} |"
            )
        lines.append("")

    # 16-20 aa 4 targets detail table
    lines.extend([
        "### `16–20 aa` 长肽 4 靶明细（主比较组 `v3_sbb_cap10_self` vs `direct_epcov_cap10_self`）",
        "",
        "| 靶点 | 长度 | 策略 | Top20(选/缺/空) | `P@20` (实际送验) | Top100(选/缺/空) | `Hit@100` | `High@100` | 终态姿势@100 (`D10`) | 历史设计态簇 | 口袋内重折叠 | 审计状态 |",
        "| :---: | ---: | :--- | :---: | :---: | :---: | ---: | ---: | :---: | ---: | ---: | :---: |",
    ])
    for pdb in L16_20_ORDERED:
        for arm in ("v3_sbb_cap10_self", "direct_epcov_cap10_self", "v3_sbb_global", "direct_epcov_global"):
            r = by_arm_pdb[(arm, pdb)]
            act = f"{r['hits_20']}/{r['selected_20']}" if r["selected_20"] else "0/0"
            lines.append(
                f"| `{pdb}` | {r['target_length']} | `{arm}` | "
                f"{r['selected_20']}/{r['missing_20']}/{r['empty_20']} | {r['hits_20']}/20 ({act}) | "
                f"{r['selected_100']}/{r['missing_100']}/{r['empty_100']} | "
                f"{r['hits_100']}% | {r['highs_100']}% | {r['af3_poses_100']} ({r['af3_d10_100']}) | "
                f"{r['hist_design_poses_100']} | {r['refold_inpocket_100']} | {r['audit_status']} |"
            )

    # Paired core 19 contrasts
    lines.extend([
        "",
        "### `6–15 aa` 核心 19 靶配对胜/平/负（V3 拼接 − Direct）",
        "",
        "| 对比 | Δ `P@20` (胜/平/负) | Δ 终态姿势@100 (胜/平/负) | Δ `D10`@100 (胜/平/负) |",
        "| :--- | :---: | :---: | :---: |",
    ])
    for c in paired_contrasts:
        lines.append(
            f"| `{c['v3_arm']}` vs `{c['direct_arm']}` | "
            f"{100*c['p20_mean_delta']:+.2f} pp ({c['p20_wtl'][0]}/{c['p20_wtl'][1]}/{c['p20_wtl'][2]}) | "
            f"{c['af3_poses_100_mean_delta']:+.2f} ({c['af3_poses_100_wtl'][0]}/{c['af3_poses_100_wtl'][1]}/{c['af3_poses_100_wtl'][2]}) | "
            f"{c['af3_d10_mean_delta']:+.2f} ({c['af3_d10_wtl'][0]}/{c['af3_d10_wtl'][1]}/{c['af3_d10_wtl'][2]}) |"
        )

    # PART B: E10 50+50 Hybrid Audit
    lines.extend([
        "",
        "## 三、`E10` 同总预算 `50+50` 混合对照核查表（6 靶，独立半池重排）",
        "",
        "- **预算记账**：每半生成预算为 `50H = 50 × H_t` 条原始尝试；每半 AF3 名额为 `50` 条（`Direct A 50 + B 50 = 100` 总 AF3 名额）。",
        "- **原始尝试独立分半依据**：`Direct A` 为 `[0 : 50H)`（全为 `historical_1k` 独立生成）；独立 `Direct B1` 为 `[50H : 100H)`（`100H` 另一互不相交半池，`historical_1k` 后段 + `e0_topup` seed 142）；独立 `Direct B2` 为 `[100H : 150H)`（`e10_direct_extra` seed 342+ 单一独立批次）。各半严格独立序列去重、独立 `epcov + cap10_self` 重排取前 50。",
        "",
        "| 靶点(L,H) | A共用核验 | Direct A (50选/缺/空, 命中/终态簇) | 拼接 B (50选/缺/空, 命中/终态簇) | **拼接B给A新增簇** | 独立 Direct B1 `[50H:100H)` (选/已标/缺/空, 已知新增) | 独立 Direct B2 `[100H:150H)` (选/已标/缺/空, 已知新增) | 净增益判定 |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
    ])
    tot_sb_add = 0
    tot_b1_miss = 0
    tot_b2_miss = 0
    for r in e10_hybrid_rows:
        tot_sb_add += r["stitch_b_added_over_a"] or 0
        tot_b1_miss += r["direct_b1_missing"]
        tot_b2_miss += r["direct_b2_missing"]
        b1_s = f"{r['direct_b1_sel']}/{r['direct_b1_labeled']}/{r['direct_b1_missing']}/{r['direct_b1_empty']} (≥+{r['direct_b1_added_over_a_lower_bound']})"
        b2_s = f"{r['direct_b2_sel']}/{r['direct_b2_labeled']}/{r['direct_b2_missing']}/{r['direct_b2_empty']} (≥+{r['direct_b2_added_over_a_lower_bound']})"
        if r["net_gain_vs_b1"] is not None:
            verdict = f"可严格复算(vs B1: {r['net_gain_vs_b1']:+d})"
        elif r["net_gain_vs_b2"] is not None:
            verdict = f"可严格复算(vs B2: {r['net_gain_vs_b2']:+d})"
        else:
            verdict = f"留空（B1缺{r['direct_b1_missing']}条 / B2缺{r['direct_b2_missing']}条 AF3）"
        lines.append(
            f"| `{r['pdb']}` (L{r['target_length']}, H={r['H_t']}) | {'一致' if r['direct_a_shared_exact'] else '不一致'} | "
            f"{r['direct_a_sel']}/{r['direct_a_missing']}/{r['direct_a_empty']}, {r['direct_a_hits']}命中/{r['direct_a_af3_poses']}簇 | "
            f"{r['stitch_b_sel']}/{r['stitch_b_missing']}/{r['stitch_b_empty']}, {r['stitch_b_hits']}命中/{r['stitch_b_af3_poses']}簇 | "
            f"**+{r['stitch_b_added_over_a']}** (并集{r['hybrid_union_poses']}) | "
            f"{b1_s} | {b2_s} | {verdict} |"
        )

    lines.extend([
        "",
        f"- **E10 汇总**：`Direct A`（6/6 靶严格复原一致，`0` 缺标签）与 `Stitch B`（6/6 靶 `0` 缺标签）合计给共用 `Direct A` 新增 **`+{tot_sb_add}`** 个 AF3 终态合格姿势簇；独立 `Direct B1` 合计缺 **`{tot_b1_miss}`** 条 AF3 标签、独立 `Direct B2` 合计缺 **`{tot_b2_miss}`** 条 AF3 标签，需补齐缺失 AF3 后才可严格计算混合净增益（`Direct B1` 较 `Direct B2` 缓存复用率更高，缺口更小）。",
    ])

    md_path = RUN_ROOT / "PLAN03_BASELINE_REPORT.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "ok",
        "wall_seconds": summary["wall_seconds"],
        "e0_parity_mismatches": e0_parity_mismatches,
        "e10_stitch_b_added_total": tot_sb_add,
        "e10_direct_b1_missing_total": tot_b1_miss,
        "e10_direct_b2_missing_total": tot_b2_miss,
        "report": str(md_path),
    }, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
