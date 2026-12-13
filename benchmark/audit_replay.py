#!/usr/bin/env python3
"""Unified, replayable experiment-layer audit module (P0 + P1-A primitives).

Implements the explicit six-stage pipeline without touching production engine behavior:
    cluster -> annotate -> admit -> rank -> choose -> evaluate

Design invariants:
  - Separates `outer_core_coverage` (cluster outer-valid pool, then mark clusters with >=1 core member)
    from `core_recluster` (filter to core-valid records first, then cluster independently).
  - Separates `psea` (annotator_1: Biotite CA P-SEA) from `rama` (annotator_2: interior phi/psi >=45%).
  - Distinguishes greedy first-member representative, core-centroid admission center, and chosen rep.
  - Evaluates joint conditions on each individual prediction before aggregating to p@5 / p@10 slots,
    and records both receptor-frame RMSD and peptide-self Kabsch RMSD with a 4-bit failure mask.
  - Provides parameter-free, cluster-ID-independent leave-one-seed-out (LOSO) Jaccard and exact
    maximum-cardinality (min-distance tie-broken) bipartite matching for P1-A funnel audits.
"""
from __future__ import annotations

from collections import defaultdict
import hashlib
import math
from pathlib import Path
import sys
from typing import Iterable

import numpy as np
from scipy.optimize import linear_sum_assignment

REPO = Path(__file__).resolve().parents[1]
ENGINE_DIR = REPO / "engine"
if str(ENGINE_DIR / "src") not in sys.path:
    sys.path.insert(0, str(ENGINE_DIR / "src"))

from fragment_stitch_v3.geometry import cluster_poses, kabsch_align  # noqa: E402
from fragment_stitch_v3.score import _secondary_structure as _psea_annotate  # noqa: E402


# ---------------------------------------------------------------------------
# Hashing & pure-geometry annotators (kept strictly separate)
# ---------------------------------------------------------------------------

def bb_hash(bb: np.ndarray) -> str:
    raw = (np.ascontiguousarray(bb, dtype=np.float64) + 0.0).tobytes()
    return hashlib.sha1(raw).hexdigest()[:12]


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def rama_angles(bb: np.ndarray) -> np.ndarray:
    """Return (L-2, 2) interior (phi, psi) angles in degrees."""
    L = len(bb)
    if L < 3:
        return np.empty((0, 2), dtype=np.float64)
    out = np.empty((L - 2, 2), dtype=np.float64)
    for i in range(1, L - 1):
        phi = _dihedral_deg(bb[i - 1, 2], bb[i, 0], bb[i, 1], bb[i, 2])
        psi = _dihedral_deg(bb[i, 0], bb[i, 1], bb[i, 2], bb[i + 1, 0])
        out[i - 1] = (phi, psi)
    return out


def annotate_rama(bb: np.ndarray) -> dict:
    """Annotator 2: Stage 4B interior Ramachandran (phi, psi) >= 45% H/E/C classification."""
    ang = rama_angles(bb)
    n_int = len(ang)
    if n_int == 0:
        return {
            "rama_class": "C", "rama_is_he": False, "rama_n_valid": 0,
            "rama_frac_H": 0.0, "rama_frac_E": 0.0, "rama_missing": True,
        }
    phi, psi = ang[:, 0], ang[:, 1]
    is_h = (phi >= -100.0) & (phi <= -30.0) & (psi >= -70.0) & (psi <= -10.0)
    is_e = (phi >= -180.0) & (phi <= -70.0) & ((psi >= 80.0) | (psi <= -150.0))
    fh, fe = float(is_h.mean()), float(is_e.mean())
    if fh >= 0.45 and fh >= fe:
        cls = "H"
    elif fe >= 0.45 and fe > fh:
        cls = "E"
    else:
        cls = "C"
    return {
        "rama_class": cls, "rama_is_he": cls in ("H", "E"), "rama_n_valid": n_int,
        "rama_frac_H": round(fh, 4), "rama_frac_E": round(fe, 4), "rama_missing": False,
    }


def _max_he_run(ss: str) -> int:
    best = cur = 0
    prev = ""
    for ch in ss:
        if ch in ("H", "E") and ch == prev:
            cur += 1
        elif ch in ("H", "E"):
            cur = 1
        else:
            cur = 0
        prev = ch
        if cur > best:
            best = cur
    return best


def annotate_psea(bb: np.ndarray) -> dict:
    """Annotator 1: Biotite CA P-SEA secondary structure annotation."""
    L = len(bb)
    if L < 4:
        return {
            "psea_ss": "C" * L, "psea_class": "coil", "psea_is_he": False,
            "psea_n_valid": L, "psea_he_frac": 0.0, "psea_max_he_run": 0, "psea_missing": True,
        }
    ss, cls = _psea_annotate(bb)
    he_frac = sum(ch in ("H", "E") for ch in ss) / max(1, L)
    return {
        "psea_ss": ss, "psea_class": cls, "psea_is_he": cls in ("helix", "strand", "mixed"),
        "psea_n_valid": L, "psea_he_frac": round(he_frac, 4),
        "psea_max_he_run": _max_he_run(ss), "psea_missing": False,
    }


def max_dtorsion_deg(des_bb: np.ndarray, pred_bb: np.ndarray) -> float:
    a = rama_angles(des_bb)
    b = rama_angles(pred_bb)
    if len(a) == 0:
        return 0.0
    diff = np.abs((a - b + 180.0) % 360.0 - 180.0)
    return float(diff.max())


def ref_bb_rmsd(des_bb: np.ndarray, pred_bb: np.ndarray) -> float:
    """Fixed receptor-frame 4-backbone-atom RMSD."""
    return float(np.sqrt(np.mean(np.sum((des_bb - pred_bb) ** 2, axis=-1))))


def self_aligned_bb_rmsd(des_bb: np.ndarray, pred_bb: np.ndarray) -> float:
    """Peptide-self Kabsch-aligned 4-backbone-atom RMSD (isolates internal shape)."""
    p_flat = np.asarray(pred_bb, dtype=np.float64).reshape(-1, 3)
    d_flat = np.asarray(des_bb, dtype=np.float64).reshape(-1, 3)
    _, _, rmsd = kabsch_align(p_flat, d_flat)
    return float(rmsd)


# ---------------------------------------------------------------------------
# Stage 1: Explicit Dual-View Clustering (never mixes outer vs core views)
# ---------------------------------------------------------------------------

def cluster_views(coords: np.ndarray, is_core: np.ndarray, radius: float = 2.5) -> dict:
    """Compute both `outer_core_coverage` and `core_recluster` views explicitly."""
    n = len(coords)
    is_core = np.asarray(is_core, dtype=bool)
    if n == 0:
        return {
            "outer_core_coverage": {"n_clusters": 0, "n_core_covered": 0, "labels": np.empty(0, int), "first_members": []},
            "core_recluster": {"n_clusters": 0, "core_indices": np.empty(0, int), "labels": np.empty(0, int), "first_members": []},
        }
    cl_outer = cluster_poses(coords, radius)
    outer_labels = np.asarray(cl_outer.labels, dtype=int)
    core_covered = sorted({int(outer_labels[i]) for i in np.flatnonzero(is_core)})

    core_idx = np.flatnonzero(is_core)
    if len(core_idx):
        cl_core = cluster_poses(coords[core_idx], radius)
        core_labels = np.asarray(cl_core.labels, dtype=int)
        core_first = [int(core_idx[int(r)]) for r in cl_core.representative_indices]
        n_core_cl = int(cl_core.n_clusters)
    else:
        core_labels = np.empty(0, int)
        core_first = []
        n_core_cl = 0

    return {
        "outer_core_coverage": {
            "n_clusters": int(cl_outer.n_clusters),
            "n_core_covered": len(core_covered),
            "labels": outer_labels,
            "first_members": [int(r) for r in cl_outer.representative_indices],
        },
        "core_recluster": {
            "n_clusters": n_core_cl,
            "core_indices": core_idx,
            "labels": core_labels,
            "first_members": core_first,
        },
    }


# ---------------------------------------------------------------------------
# Stages 2-5: Annotate -> Admit -> Rank -> Choose (full replayable cluster table)
# ---------------------------------------------------------------------------

def build_cluster_table(
    uniq: list[dict],
    radius: float = 2.5,
    disp_cap: float = 0.50,
    compute_psea_all: bool = False,
) -> dict:
    """Build complete replayable cluster records on an outer-valid deduplicated pool.

    Each item in `uniq` must have:
      xyz (L,4,3), is_core (bool), src_disp_A (float), seeds_set (set), sources_set (set).
    Optional fields preserved if present: seed, cand_idx, orig_id.
    """
    n = len(uniq)
    if n == 0:
        return {"n_outer_clusters": 0, "n_core_clusters": 0, "clusters": [], "labels": np.empty(0, int)}

    coords = np.asarray([u["xyz"] for u in uniq], dtype=np.float64)
    cl = cluster_poses(coords, radius)
    labels = np.asarray(cl.labels, dtype=int)
    by_cid: dict[int, list[int]] = defaultdict(list)
    for idx, cid in enumerate(labels):
        by_cid[int(cid)].append(idx)

    # Pre-annotate all core members with Ramachandran (fast, ~0.05 ms/bb); P-SEA on demand
    rama_cache: dict[int, dict] = {}
    psea_cache: dict[int, dict] = {}
    for idx, u in enumerate(uniq):
        if u["is_core"]:
            rama_cache[idx] = annotate_rama(u["xyz"])
            if compute_psea_all:
                psea_cache[idx] = annotate_psea(u["xyz"])

    clusters = []
    for cid in range(int(cl.n_clusters)):
        members = by_cid[cid]
        first_idx = int(cl.representative_indices[cid])
        core_m = [idx for idx in members if uniq[idx]["is_core"]]
        n_total = len(members)
        n_core = len(core_m)
        n_seeds = len({s for idx in members for s in uniq[idx]["seeds_set"]})
        n_sources = len({s for idx in members for s in uniq[idx]["sources_set"]})

        if n_core == 0:
            clusters.append({
                "cluster_id": cid,
                "first_member_idx": first_idx,
                "admit_center_idx": None,
                "n_total": n_total,
                "n_core": 0,
                "n_distinct_seeds": n_seeds,
                "n_distinct_sources": n_sources,
                "members": members,
                "core_members": [],
                "center_rama_class": "",
                "center_psea_class": "",
                "n_core_rama_H": 0, "n_core_rama_E": 0, "n_core_rama_C": 0,
                "n_core_rama_he": 0, "n_core_rama_valid": 0,
                "n_core_psea_he": 0 if compute_psea_all else "",
                "admit_legacy_center": False,
                "admit_legacy_reason": "no_core_member",
                "admit_majority_core": False,
                "admit_majority_reason": "no_core_member",
                "admit_any_core": False,
                "admit_all_core": False,
                "old_rep_idx": None,
                "rule1_rep_idx": None,
                "old_rep_disp_A": None,
                "rule1_rep_disp_A": None,
                "rep_switched": False,
                "rep_switch_reason": "no_core_member",
            })
            continue

        # Core centroid and distance to centroid (matches run_v5_selector_factorial_af3.py bit-for-bit)
        sub = coords[core_m]
        mean_c = sub.mean(axis=0)
        d2 = np.mean(np.sum((sub - mean_c[None]) ** 2, axis=-1), axis=(-2, -1))
        old_loc = int(np.argmin(d2))
        old_i = core_m[old_loc]

        center_rama = rama_cache[old_i]
        center_psea = psea_cache[old_i] if old_i in psea_cache else annotate_psea(uniq[old_i]["xyz"])

        n_h = sum(rama_cache[i]["rama_class"] == "H" for i in core_m)
        n_e = sum(rama_cache[i]["rama_class"] == "E" for i in core_m)
        n_c = sum(rama_cache[i]["rama_class"] == "C" for i in core_m)
        n_valid = sum(not rama_cache[i]["rama_missing"] for i in core_m)
        n_he = n_h + n_e
        n_psea_he = sum(psea_cache[i]["psea_is_he"] for i in core_m) if compute_psea_all else ""

        # Explicit, isolated admission booleans
        admit_legacy = bool(center_rama["rama_is_he"])
        admit_legacy_reason = f"center_rama_{center_rama['rama_class']}"

        # Astra's single-variable contrast: strictly > 50% of valid core members H/E (ties rejected)
        admit_maj = bool(n_valid > 0 and (2 * n_he > n_valid))
        if n_valid == 0:
            admit_maj_reason = "no_valid_rama"
        elif 2 * n_he > n_valid:
            admit_maj_reason = "majority_he"
        elif 2 * n_he == n_valid:
            admit_maj_reason = "tie_rejected"
        else:
            admit_maj_reason = "minority_he"

        admit_any = bool(n_he > 0)

        # Within-cluster Rule 1 representative (pre-computed identically for all core clusters)
        # Note: preserves exact historical condition `src_disp_A <= disp_cap and rama_class in ("H", "E")`
        le_cap = [
            loc for loc, idx in enumerate(core_m)
            if float(uniq[idx]["src_disp_A"]) <= disp_cap and rama_cache[idx]["rama_is_he"]
        ]
        if le_cap:
            best_loc = min(le_cap, key=lambda loc: (float(d2[loc]), core_m[loc]))
            new_i = core_m[best_loc]
            if new_i == old_i:
                sw_reason = "kept_center_already_le_cap"
            else:
                sw_reason = "switched_to_le_cap_nearest_center"
        else:
            new_i = old_i
            sw_reason = "fallback_no_he_le_cap"

        clusters.append({
            "cluster_id": cid,
            "first_member_idx": first_idx,
            "admit_center_idx": old_i,
            "n_total": n_total,
            "n_core": n_core,
            "n_distinct_seeds": n_seeds,
            "n_distinct_sources": n_sources,
            "members": members,
            "core_members": core_m,
            "center_rama_class": center_rama["rama_class"],
            "center_psea_class": center_psea["psea_class"],
            "n_core_rama_H": n_h, "n_core_rama_E": n_e, "n_core_rama_C": n_c,
            "n_core_rama_he": n_he, "n_core_rama_valid": n_valid,
            "n_core_psea_he": n_psea_he,
            "admit_legacy_center": admit_legacy,
            "admit_legacy_reason": admit_legacy_reason,
            "admit_majority_core": admit_maj,
            "admit_majority_reason": admit_maj_reason,
            "admit_any_core": admit_any,
            "admit_all_core": True,
            "old_rep_idx": old_i,
            "rule1_rep_idx": new_i,
            "old_rep_disp_A": round(float(uniq[old_i]["src_disp_A"]), 4),
            "rule1_rep_disp_A": round(float(uniq[new_i]["src_disp_A"]), 4),
            "rep_switched": bool(new_i != old_i),
            "rep_switch_reason": sw_reason,
        })

    # Attach complete pre-admission & post-admission ranks under standard keys
    _assign_ranks(clusters, "all_size", key_fn=lambda c: (-c["n_total"], c["cluster_id"]))
    _assign_ranks(clusters, "core_size", key_fn=lambda c: (-c["n_core"], -c["n_total"], c["cluster_id"]))
    _assign_ranks(clusters, "distinct_seeds", key_fn=lambda c: (-c["n_distinct_seeds"], -c["n_total"], c["cluster_id"]))
    _assign_ranks(clusters, "distinct_sources", key_fn=lambda c: (-c["n_distinct_sources"], -c["n_total"], c["cluster_id"]))

    return {
        "n_outer_clusters": int(cl.n_clusters),
        "n_outer_core_covered_clusters": sum(1 for c in clusters if c["n_core"] > 0),
        "clusters": clusters,
        "labels": labels,
    }


def _assign_ranks(clusters: list[dict], name: str, key_fn) -> None:
    ordered_all = sorted([c for c in clusters if c["n_core"] > 0], key=key_fn)
    for r, c in enumerate(ordered_all, 1):
        c[f"rank_allcore_{name}"] = r
    for c in clusters:
        c.setdefault(f"rank_allcore_{name}", "")

    for adm_col, tag in [
        ("admit_legacy_center", "legacy"),
        ("admit_majority_core", "majority"),
    ]:
        ordered_adm = sorted([c for c in clusters if c[adm_col]], key=key_fn)
        for r, c in enumerate(ordered_adm, 1):
            c[f"rank_{tag}_{name}"] = r
        for c in clusters:
            c.setdefault(f"rank_{tag}_{name}", "")


def rank_and_choose(
    clusters: list[dict],
    admit_col: str = "admit_legacy_center",
    rank_mode: str = "old_size",
    rep_mode: str = "old_rep",
    top_k: int | None = 3,
) -> list[dict]:
    """Select ranked clusters using an explicit admission boolean, rank key, and rep choice."""
    key_map = {
        "old_size": lambda c: (-c["n_total"], c["cluster_id"]),
        "core_size": lambda c: (-c["n_core"], -c["n_total"], c["cluster_id"]),
        "distinct_seeds": lambda c: (-c["n_distinct_seeds"], -c["n_total"], c["cluster_id"]),
        "distinct_sources": lambda c: (-c["n_distinct_sources"], -c["n_total"], c["cluster_id"]),
    }
    if rank_mode not in key_map:
        raise ValueError(f"Unknown rank_mode={rank_mode}")
    admitted = [c for c in clusters if c[admit_col]]
    admitted.sort(key=key_map[rank_mode])
    if top_k is not None:
        admitted = admitted[:top_k]
    out = []
    for r, c in enumerate(admitted, 1):
        rep_idx = c["rule1_rep_idx"] if rep_mode == "rule1" else c["old_rep_idx"]
        out.append({**c, "selected_rank": r, "chosen_rep_idx": rep_idx})
    return out


# ---------------------------------------------------------------------------
# Stage 6: Prediction-level Failure Decomposition (4-bit mask + self RMSD)
# ---------------------------------------------------------------------------

def evaluate_prediction(
    des_bb: np.ndarray,
    pred_bb: np.ndarray | None,
    plddt: float | None,
    iptm: float | None,
    plddt_min: float = 70.0,
    iptm_min: float = 0.70,
    rmsd_max: float = 2.5,
    dtor_max: float = 60.0,
) -> dict:
    """Evaluate one prediction with explicit missingness, 4-bit failure mask, and self-aligned RMSD."""
    des_arr = np.asarray(des_bb, dtype=np.float64)
    if (
        pred_bb is None
        or plddt is None
        or iptm is None
        or not np.isfinite(des_arr).all()
        or not (math.isfinite(plddt) and math.isfinite(iptm))
    ):
        return {
            "missing": True,
            "plddt": "", "iptm": "", "ref_bb_rmsd_A": "", "self_bb_rmsd_A": "", "self_rmsd_bucket": "MISSING",
            "max_dtorsion_deg": "",
            "fail_plddt": "", "fail_iptm": "", "fail_ref_rmsd": "", "fail_dtor": "",
            "fail_mask_4bit": "MISSING", "fail_label": "MISSING",
            "is_hit": False, "is_hit60": False,
        }
    pred_arr = np.asarray(pred_bb, dtype=np.float64)
    if pred_arr.shape != des_arr.shape or not np.isfinite(pred_arr).all():
        raise ValueError(f"Shape or finiteness mismatch: des={des_arr.shape}, pred={pred_arr.shape}")
    r_rmsd = ref_bb_rmsd(des_arr, pred_arr)
    s_rmsd = self_aligned_bb_rmsd(des_arr, pred_arr)
    dtor = max_dtorsion_deg(des_arr, pred_arr)

    # Assign self_rmsd bucket BEFORE rounding so boundary values (e.g. 1.49996) never drift bins.
    if s_rmsd < 1.5:
        s_bucket = "lt_1p5"
    elif s_rmsd < 2.5:
        s_bucket = "1p5_to_2p5"
    else:
        s_bucket = "ge_2p5"

    f_p = not (plddt > plddt_min)
    f_i = not (iptm > iptm_min)
    f_r = not (r_rmsd < rmsd_max)
    f_d = not (dtor < dtor_max)
    mask = f"{int(f_p)}{int(f_i)}{int(f_r)}{int(f_d)}"
    parts = [name for flag, name in ((f_p, "P"), (f_i, "I"), (f_r, "R"), (f_d, "D")) if flag]
    label = "PASS_STRICT" if not parts else "+".join(parts)

    is_hit = bool((not f_p) and (not f_i) and (not f_r))
    is_hit60 = bool(is_hit and (not f_d))
    return {
        "missing": False,
        "plddt": round(float(plddt), 3),
        "iptm": round(float(iptm), 4),
        "ref_bb_rmsd_A": round(r_rmsd, 4),
        "self_bb_rmsd_A": round(s_rmsd, 4),
        "self_rmsd_bucket": s_bucket,
        "max_dtorsion_deg": round(dtor, 2),
        "fail_plddt": int(f_p), "fail_iptm": int(f_i), "fail_ref_rmsd": int(f_r), "fail_dtor": int(f_d),
        "fail_mask_4bit": mask, "fail_label": label,
        "is_hit": is_hit, "is_hit60": is_hit60,
    }


# ---------------------------------------------------------------------------
# P1-A Primitives: Exact 1-to-1 / Many-to-1 Bipartite Matching & LOSO Jaccard
# ---------------------------------------------------------------------------

def bipartite_funnel_match(dist_matrix: np.ndarray, radius: float = 2.5) -> dict:
    """Compute both many-to-1 coverage and exact 1-to-1 maximum bipartite matching (< radius).

    Among all maximum-cardinality matchings, selects minimum total distance (ties broken deterministically
    by left/right row order).
    `dist_matrix` has shape (n_left, n_right).
    """
    dm = np.asarray(dist_matrix, dtype=np.float64)
    n_l, n_r = dm.shape if dm.ndim == 2 else (0, 0)
    if n_l == 0 or n_r == 0:
        return {
            "n_left": n_l, "n_right": n_r,
            "many_to_one": 0, "one_to_one": 0,
            "left_has_edge": [False] * n_l, "pairs": [], "total_dist": 0.0,
        }
    valid = dm < radius
    left_has = [bool(valid[i].any()) for i in range(n_l)]
    many_to_one = sum(left_has)
    if many_to_one == 0:
        return {
            "n_left": n_l, "n_right": n_r,
            "many_to_one": 0, "one_to_one": 0,
            "left_has_edge": left_has, "pairs": [], "total_dist": 0.0,
        }

    # Min-cost max-cardinality via linear_sum_assignment on padded square cost matrix:
    # Real edge (i, j) gets cost = -BIG + dm[i, j]; unmatched dummy gets cost = 0.
    # Because max valid distance < radius and n_l*radius << BIG, minimizing cost strictly maximizes
    # cardinality first and minimizes total distance second!
    # Dynamic BIG guarantees max-cardinality dominates total distance for any radius,
    # without adding artificial row-order epsilons that could flip close distances.
    big = max(1e6, float(n_l + 1) * (float(radius) + 1.0) * 100.0)
    dim = n_l + n_r
    cost = np.zeros((dim, dim), dtype=np.float64)
    for i in range(n_l):
        for j in range(n_r):
            if valid[i, j]:
                cost[i, j] = -big + float(dm[i, j])
            else:
                cost[i, j] = 2.0 * big
    # Top-right (n_l x n_l): leave left node unmatched at cost 0
    # Bottom-left (n_r x n_r) & bottom-right: cost 0
    row_ind, col_ind = linear_sum_assignment(cost)
    pairs = []
    tot_d = 0.0
    for r, c in zip(row_ind, col_ind):
        if r < n_l and c < n_r and valid[r, c]:
            pairs.append((int(r), int(c), float(dm[r, c])))
            tot_d += float(dm[r, c])
    pairs.sort()
    return {
        "n_left": n_l, "n_right": n_r,
        "many_to_one": many_to_one,
        "one_to_one": len(pairs),
        "left_has_edge": left_has,
        "pairs": pairs,
        "total_dist": round(tot_d, 4),
    }


def loso_jaccard(
    clusters_a: Iterable[Iterable],
    clusters_b: Iterable[Iterable],
    shared_universe: set,
) -> dict:
    """Astra's parameter-free, cluster-ID-independent Jaccard on shared universe U.

    Each cluster C is projected to `frozenset(C & shared_universe)`. Empty projections are dropped
    and counted separately.
    Returns:
      - `j_cluster`: |A ∩ B| / |A ∪ B| (exact shared-member set equality)
      - `j_member`: |⋃A ∩ ⋃B| / |⋃A ∪ ⋃B| (member-level union overlap)
      - empty-projection & cluster counts (`None` when both sets are empty -> NA).
    """
    a_sets, a_empty = set(), 0
    for c in clusters_a:
        proj = frozenset(x for x in c if x in shared_universe)
        if proj:
            a_sets.add(proj)
        else:
            a_empty += 1
    b_sets, b_empty = set(), 0
    for c in clusters_b:
        proj = frozenset(x for x in c if x in shared_universe)
        if proj:
            b_sets.add(proj)
        else:
            b_empty += 1

    if not a_sets and not b_sets:
        j_cl = None
        j_mem = None
    else:
        j_cl = len(a_sets & b_sets) / len(a_sets | b_sets)
        u_a = set().union(*a_sets) if a_sets else set()
        u_b = set().union(*b_sets) if b_sets else set()
        j_mem = len(u_a & u_b) / len(u_a | u_b) if (u_a or u_b) else None

    return {
        "n_a_nonempty": len(a_sets), "n_a_empty": a_empty,
        "n_b_nonempty": len(b_sets), "n_b_empty": b_empty,
        "j_cluster": round(j_cl, 4) if j_cl is not None else None,
        "j_member": round(j_mem, 4) if j_mem is not None else None,
    }
