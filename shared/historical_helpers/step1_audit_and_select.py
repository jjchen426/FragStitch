#!/usr/bin/env python3
"""Plan 00 (E0) + Plan 01 (E2) Step 1: Pure-CPU Audit, Equal-Budget 100*H_t Merge,
Common-Scorer Selection, Dynamic Cluster Cap, and Read-Only AF3 Cache Verification.

Strictly CPU-only (CUDA_VISIBLE_DEVICES=""). Never mutates historical runs or
fragment_stitch_v3 source files. All outputs are written under:
  runs/rfdscreening/fragment_stitch/experiments/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/
(or under its `_dry_run/` subdirectory when `--dry-run` is passed without `--out-dir`).
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment_paths as paths

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import datetime, timezone
import gzip
import json
import math
import os
import re
import time
from typing import Any

# Hard CPU-only isolation: never touch GPUs while RFD4 top-up is running.
os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _thread_var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thread_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

REPO = paths.REPO
V3_SRC = paths.ENGINE / 'src'
DIRECT_CODE = paths.CODE
TRIAL_ROOT = paths.EQUAL

for _p in (str(V3_SRC), str(DIRECT_CODE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# Import exact Direct RFD4 audit helpers (read-only reuse; do not duplicate physics checks).
import direct_audit  # noqa: E402
from direct_audit import case_config as direct_case_config  # noqa: E402
from fragment_stitch_v3.common import atomic_file  # noqa: E402
from af3_protocol import verify_prediction as af3_verify_prediction  # noqa: E402
from fragment_stitch_v3.stitch.geometry import backbone_vdw_audit  # noqa: E402

# Import exact V3 backbone, selection, and structure helpers.
from fragment_stitch_v3.common import read_json  # noqa: E402
from fragment_stitch_v3.prepare.structures import (  # noqa: E402
    AA3_TO_AA1,
    BACKBONE,
    read_model_file,
    receptor_arrays,
    resolve_epitope,
)
from fragment_stitch_v3.score.backbone import (  # noqa: E402
    earliest_key,
    epitope_coverage,
    strict_audit as v3_strict_audit,
)
from fragment_stitch_v3.score.selection import resolve_dynamic_cluster_cap  # noqa: E402
from fragment_stitch_v3.stitch.geometry import virtual_cb  # noqa: E402
from fragment_stitch_v3.stitch.pool import SourceLibrary, load_states  # noqa: E402

# Authoritative read-only input paths
HIST_DIRECT_RUN = paths.DIRECT
E0_TOPUP_RUN = paths.TOPUP
V2_ABLATION = paths.V2
DPEP_TARGET_JSON_DIR = HIST_DIRECT_RUN / "_work_af3_pool/target_jsons"
DPEP_MANIFEST_PATH = HIST_DIRECT_RUN / "dpep_targets_manifest.json"

S1_SEARCH_ROOT = V2_ABLATION / "18_phase2_wave2_tight_factorial_10k/search/07_06/targets"
S1_RANK_ROOT = V2_ABLATION / "26_production_sidechain_eligibility/ranking_stage1/targets"
S1_STAGE2_IN = V2_ABLATION / "26_production_sidechain_eligibility/stage2_inputs/plan26_prod_s0__sbb_soft_top100"
S1_WAVEB_P25_RANK = V2_ABLATION / "25_backbone_density_radius/rbb_1p5/targets"

S2_SEARCH_ROOT = paths.BLIND / 'search/targets'
S2_RANK_ROOT = paths.BLIND / 'ranking_stage2/targets'
S2_STAGE2_IN = paths.BLIND / 'stage2_inputs/plan27_stage2_s0__sbb_soft_top100'

STAGE1_TARGETS = (
    "5gu4", "1czy", "1ywo", "3obq", "6e5x", "6h7b",
    "4lzf", "1f47", "5j3q", "2vzg", "3plu", "2cny",
)
STAGE2_TARGETS = (
    "4r5i", "3emw", "2xcb", "5wfv", "4m5s", "1rxz",
    "5d94", "5v3r", "5ei3", "6g5g", "5fml",
)
ALL_23_ORDERED = (
    "5gu4", "4r5i", "1czy", "3emw", "1ywo", "2xcb",
    "3obq", "5wfv", "6e5x", "4m5s", "6h7b", "1rxz",
    "4lzf", "5d94", "1f47", "5v3r", "5j3q", "5ei3", "2vzg",
    "3plu", "6g5g", "2cny", "5fml",
)

L12_15_TARGETS = ("4lzf", "5d94", "1f47", "5v3r", "5j3q", "5ei3", "2vzg")
SOFTDISP_THRESHOLD_A = 0.40
SOFTDISP_SCALE_A = 0.10
HARD_FILTER_DISP_A = 0.49

ALL_ARMS = (
    "direct_first100",
    "direct_epcov_global",
    "direct_epcov_cap",
    "direct_epcov_cap10_self",
    "v3_sbb_global",
    "v3_epcov_global",
    "v3_epcov_cap",
    "v3_epcov_cap10_self",
    "v3_sbb_cap",
    "v3_sbb_cap10_self",
    "v3_sbb_quota80",
    "v3_sbb_cap10_softdisp",
)
DIRECT_ARMS = ("direct_first100", "direct_epcov_global", "direct_epcov_cap", "direct_epcov_cap10_self")
V3_ARMS = (
    "v3_sbb_global",
    "v3_epcov_global",
    "v3_epcov_cap",
    "v3_epcov_cap10_self",
    "v3_sbb_cap",
    "v3_sbb_cap10_self",
    "v3_sbb_quota80",
    "v3_sbb_cap10_softdisp",
)
L12_15_ONLY_ARMS = frozenset({"v3_sbb_cap10_softdisp"})

HISTORICAL_ATTEMPTS = 1000
TOP_K = 100
MIN_DYNAMIC_CAP = 10
CLUSTER_RADIUS_A = 2.5

# All verified read-only historical AF3 caches in priority order (NEVER mutated).
READONLY_AF3_CACHE_ROOTS: tuple[Path, ...] = (
    paths.SHARED / "af3",
    paths.DIRECT / "af3_pool",
    paths.AF3 / "v2_wave_b_22_23_25/af3",
    paths.AF3 / "v2_plan27_stage2_blind/af3",
    paths.AF3 / "v2_plan21_seq_design_paired/af3",
)

# Process-local caches for worker pool efficiency
_AUDIT_CONTEXT_CACHE: dict[str, Any] = {}
_TARGET_PAYLOAD_CACHE: dict[str, dict] = {}


def length_bucket(length: int) -> str:
    if length <= 11:
        return "L6-11"
    if length <= 15:
        return "L12-15"
    return "L16-20"


def write_json_atomic(path: Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with atomic_file(path) as stream:
        stream.write((json.dumps(payload, indent=2, allow_nan=False) + "\n").encode("utf-8"))


def write_json_gz_atomic(path: Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, allow_nan=False) + "\n").encode("utf-8")
    with atomic_file(path) as stream:
        with gzip.GzipFile(fileobj=stream, mode="wb", mtime=0) as gz:
            gz.write(raw)


def write_csv_atomic(path: Path, rows: list[dict], fieldnames: list[str] | tuple[str, ...]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with atomic_file(path) as stream:
        import io
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(fieldnames), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
        stream.write(buf.getvalue().encode("utf-8"))


def write_csv_gz_atomic(path: Path, rows: list[dict], fieldnames: list[str] | tuple[str, ...]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    import io
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(fieldnames), extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    with atomic_file(path) as stream:
        with gzip.GzipFile(fileobj=stream, mode="wb", mtime=0) as gz:
            gz.write(buf.getvalue().encode("utf-8"))


def greedy_cluster_indices(order: list[int], backbones: np.ndarray, radius: float = CLUSTER_RADIUS_A):
    """Exact order-aware greedy strict-<radius receptor-frame N/CA/C/O RMSD clustering."""
    r2 = float(radius) ** 2
    centers: list[np.ndarray] = []
    center_indices: list[int] = []
    labels: list[int] = []
    for idx in order:
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
            center_indices.append(idx)
        labels.append(cid)
    return labels, centers, center_indices


def cluster_stats(labels: list[int]) -> dict:
    n = len(labels)
    if n == 0:
        return {
            "n_items": 0,
            "n_clusters_2p5A": 0,
            "top1_cluster_size": 0,
            "top1_cluster_share": 0.0,
            "top3_cluster_size": 0,
            "top3_cluster_share": 0.0,
            "effective_clusters_shannon": 0.0,
        }
    counts = Counter(labels)
    ordered = [sz for _, sz in counts.most_common()]
    probs = np.asarray(ordered, dtype=float) / n
    entropy = float(-np.sum(probs * np.log(probs)))
    return {
        "n_items": n,
        "n_clusters_2p5A": len(ordered),
        "top1_cluster_size": int(ordered[0]),
        "top1_cluster_share": float(ordered[0] / n),
        "top3_cluster_size": int(sum(ordered[:3])),
        "top3_cluster_share": float(sum(ordered[:3]) / n),
        "effective_clusters_shannon": float(math.exp(entropy)),
    }


def allocate_cluster_cap(
    order: list[int],
    backbones: np.ndarray,
    top_k: int,
    cap: int,
    radius: float = CLUSTER_RADIUS_A,
    backfill: bool = True,
):
    """Exact replica of fragment_stitch_v3/score/selection.py:allocate(mode='cluster_cap')."""
    if not order:
        return [], [], set(), 0
    r2 = float(radius) ** 2
    selected: list[int] = []
    centers: list[np.ndarray] = []
    counts: Counter[int] = Counter()
    alloc_labels: dict[int, int] = {}
    for idx in order:
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
        alloc_labels[idx] = cid
        if counts[cid] < cap:
            selected.append(idx)
            counts[cid] += 1
            if len(selected) == top_k:
                break
    added: list[int] = []
    if backfill and len(selected) < top_k:
        picked = set(selected)
        added = [idx for idx in order if idx not in picked][: top_k - len(selected)]
    final = selected + added
    final_labels, _, _ = greedy_cluster_indices(final, backbones, radius)
    if [alloc_labels[i] for i in final] != final_labels:
        raise AssertionError("cluster_cap label invariance violated")
    return final, final_labels, set(added), len(added)


def allocate_quota_80_20(
    order: list[int],
    backbones: np.ndarray,
    top_k: int = TOP_K,
    primary_fraction: float = 0.8,
    radius: float = CLUSTER_RADIUS_A,
    backfill: bool = True,
):
    """Exact replica of fragment_stitch_v3/score/selection.py:allocate(mode='quota_80_20')."""
    if not order:
        return [], [], set(), 0
    r2 = float(radius) ** 2
    primary = round(top_k * primary_fraction)
    selected: list[int] = []
    centers: list[np.ndarray] = []
    for rank, idx in enumerate(order):
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        is_new = cid == len(centers)
        if is_new:
            centers.append(xyz)
        if rank < primary or is_new:
            selected.append(idx)
            if len(selected) == top_k:
                break
    added: list[int] = []
    if backfill and len(selected) < top_k:
        picked = set(selected)
        added = [idx for idx in order if idx not in picked][: top_k - len(selected)]
    final = selected + added
    final_labels, _, _ = greedy_cluster_indices(final, backbones, radius)
    return final, final_labels, set(added), len(added)


def _get_audit_context(task: dict):
    pdb = task["pdb"]
    ctx = _AUDIT_CONTEXT_CACHE.get(pdb)
    if ctx is None:
        ctx = direct_audit.make_context(task)
        _AUDIT_CONTEXT_CACHE[pdb] = ctx
    return ctx


def _worker_inspect_chunk(payload: tuple[dict, list[tuple[int, str]]]) -> list[tuple[int, dict, np.ndarray | None]]:
    """Inspect a chunk of newly generated Direct RFD4 CIFs in a worker process."""
    task, items = payload
    ctx = _get_audit_context(task)
    tree, _, radii = ctx.inputs.environment
    out = []
    for gen_idx, path_str in items:
        res = direct_audit.inspect_generated(task, Path(path_str), ctx)
        row = res["row"]
        bb = res["backbone"]
        # Run exact independent 0.70 backbone VdW + alignment audit inline for every valid sample.
        if row["valid"]:
            if bb is None or not np.isfinite(bb).all():
                raise ValueError(f"{task['pdb']} gen_idx={gen_idx}: valid row has non-finite backbone")
            ok2, reason2, dist2 = direct_audit.validate_aligned(bb, ctx.inputs)
            vdw = backbone_vdw_audit(bb, tree, radii, cyclic=False, fraction=0.70)
            row["audit_n_bb_rec_below_070"] = int(vdw["n_bb_rec_below_070"])
            row["audit_n_bb_intra_below_070"] = int(vdw["n_bb_intra_below_070"])
            rec_r = vdw.get("min_bb_rec_vdw_ratio")
            intra_r = vdw.get("min_bb_intra_vdw_ratio")
            row["audit_min_rec_ratio"] = None if rec_r is None or not np.isfinite(rec_r) else float(rec_r)
            row["audit_min_intra_ratio"] = None if intra_r is None or not np.isfinite(intra_r) else float(intra_r)
            if not ok2 or vdw["n_bb_rec_below_070"] or vdw["n_bb_intra_below_070"]:
                raise ValueError(
                    f"Independent strict 0.70 audit failed on {task['pdb']} gen_idx={gen_idx}: "
                    f"valid={ok2} reason={reason2} dist={dist2} vdw={vdw}"
                )
        else:
            row["audit_n_bb_rec_below_070"] = 0
            row["audit_n_bb_intra_below_070"] = 0
            row["audit_min_rec_ratio"] = None
            row["audit_min_intra_ratio"] = None
        out.append((gen_idx, row, bb))
    return out


def _provenance_paths_for_dir(
    pred_dir: Path,
    pdb: str,
    sequence: str,
    own_cache_root: Path | None,
    own_work_dir: Path | None,
    readonly_roots: tuple[Path, ...],
) -> list[Path]:
    """Locate authoritative AF3 input JSON provenance for a prediction directory."""
    tag = "lin_" + sequence.lower()
    resolved = pred_dir.resolve()
    candidates: list[Path] = []

    # 1. V3-style inline input.json inside prediction folder
    inline = resolved / "input.json"
    if inline.is_file():
        candidates.append(inline)

    # 2. Owned run work directory
    if own_cache_root is not None and own_work_dir is not None:
        if resolved == (own_cache_root.resolve() / pdb / tag):
            durable = paths.prepared_inputs(own_cache_root, own_work_dir) / pdb / (tag + ".json")
            if durable.is_file():
                candidates.append(durable)
            else:
                candidates.extend(sorted((own_work_dir / "inputs").glob(f"{pdb}_s*_gpu*/{tag}.json")))

    # 3. Any matching read-only historical cache root
    for root in readonly_roots:
        if not root.exists():
            continue
        if resolved == (root.resolve() / pdb / tag):
            work_name = "_work_af3_pool" if root.name == "af3_pool" else "_work_af3"
            cached_work = root.parent if root.parent.parent == paths.AF3 else root.parent / work_name
            durable = cached_work / "prepared_inputs" / pdb / (tag + ".json")
            if durable.is_file():
                candidates.append(durable)
            else:
                candidates.extend(sorted((cached_work / "inputs").glob(f"{pdb}_s*_gpu*/{tag}.json")))
            break

    # Deduplicate preserving order
    seen: set[Path] = set()
    unique: list[Path] = []
    for p in candidates:
        rp = p.resolve()
        if rp not in seen:
            seen.add(rp)
            unique.append(p)
    return unique


def _get_target_payload(pdb: str) -> dict:
    payload = _TARGET_PAYLOAD_CACHE.get(pdb)
    if payload is None:
        path = DPEP_TARGET_JSON_DIR / f"{pdb}_target_data.json"
        if not path.is_file():
            raise FileNotFoundError(f"Missing Dpep AF3 receptor target JSON: {path}")
        payload = json.loads(path.read_text(encoding="utf-8"))
        _TARGET_PAYLOAD_CACHE[pdb] = payload
    return payload


def _worker_verify_cache_chunk(
    args: tuple[str, list[str], str | None, str | None, list[str]],
) -> list[dict]:
    """Verify cache presence + 15-model integrity + input provenance for a chunk of sequences."""
    pdb, sequences, own_cache_str, own_work_str, readonly_root_strs = args
    own_cache = Path(own_cache_str) if own_cache_str else None
    own_work = Path(own_work_str) if own_work_str else None
    readonly_roots = tuple(Path(p) for p in readonly_root_strs)
    payload = _get_target_payload(pdb)

    search_roots: list[tuple[str, Path]] = []
    if own_cache is not None and own_cache.exists():
        search_roots.append(("owned_af3_cache", own_cache))
    for root in readonly_roots:
        if root.exists():
            try:
                label = str(root.relative_to(REPO))
            except ValueError:
                label = str(root)
            search_roots.append((label, root))

    results = []
    for seq in sequences:
        tag = "lin_" + seq.lower()
        hit_entry = None
        rejected = []
        checked_resolved: set[Path] = set()

        for label, root in search_roots:
            cand = root / pdb / tag
            if not cand.exists():
                continue
            resolved = cand.resolve()
            if resolved in checked_resolved:
                continue
            checked_resolved.add(resolved)
            prov = _provenance_paths_for_dir(cand, pdb, seq, own_cache, own_work, readonly_roots)
            check = af3_verify_prediction(resolved, seq, payload, input_paths=prov)
            if check["complete"]:
                hit_entry = {
                    "pdb": pdb,
                    "sequence": seq,
                    "status": "cached",
                    "prediction_dir": str(resolved),
                    "cache_root": label,
                    "input_paths": [str(p.resolve()) for p in prov],
                    "sample_count": int(check["sample_count"]),
                }
                break
            rejected.append({
                "cache_root": label,
                "directory": str(resolved),
                "reason": check["reason"],
            })

        if hit_entry is not None:
            results.append(hit_entry)
        else:
            results.append({
                "pdb": pdb,
                "sequence": seq,
                "status": "missing",
                "prediction_dir": None,
                "cache_root": None,
                "input_paths": [],
                "sample_count": 0,
                "rejected": rejected,
            })
    return results


def verify_receptor_and_hotspots(v3_settings: dict, direct_task: dict) -> tuple[float, np.ndarray, np.ndarray, set[int]]:
    """Verify exact receptor coordinate frame & declared hotspot parity between V3 and Direct."""
    rec_doc = read_json(paths.stored_path(v3_settings["neutral_receptor"]))
    receptor = rec_doc["receptor"]
    stitch_bb = np.asarray(
        [[receptor["atoms"][r["atoms"][atom]]["xyz"] for atom in BACKBONE] for r in receptor["residues"]],
        dtype=float,
    )
    cfg = direct_case_config(direct_task)
    model = cfg["reference"][0]
    direct_bb = []
    direct_res_keys = []
    for chain in model:
        if chain.name != "A":
            continue
        for res in chain:
            if res.name not in AA3_TO_AA1:
                continue
            direct_bb.append([list(res.find_atom(atom, "*").pos) for atom in BACKBONE])
            direct_res_keys.append((chain.name, int(res.seqid.num), str(res.seqid.icode).strip("\x00 ")))
    direct_bb_arr = np.asarray(direct_bb, dtype=float)
    if stitch_bb.shape != direct_bb_arr.shape:
        raise AssertionError(f"{direct_task['pdb']}: receptor shape mismatch {stitch_bb.shape} vs {direct_bb_arr.shape}")
    max_diff = float(np.max(np.abs(stitch_bb - direct_bb_arr)))
    if max_diff > 1e-6:
        raise AssertionError(f"{direct_task['pdb']}: receptor frame mismatch {max_diff:.6e} A")

    rec_xyz, _, rec_ids = receptor_arrays(receptor)
    v3_epitope_ids = set(resolve_epitope(receptor, v3_settings["epitope_hotspots"]))

    # Cross-check declared hotspots against Direct case_cfg selected_hotspots
    direct_epi_keys = {
        (str(h["chain"]), int(h["residue"]), str(h.get("insertion_code", "")).strip("\x00 "))
        for h in cfg["selected_hotspots"]
    }
    v3_epi_keys = {
        (str(receptor["residues"][idx]["chain"]), int(receptor["residues"][idx]["number"]),
         str(receptor["residues"][idx].get("insertion_code", "")).strip("\x00 "))
        for idx in v3_epitope_ids
    }
    if direct_epi_keys != v3_epi_keys:
        raise AssertionError(
            f"{direct_task['pdb']}: declared hotspot mismatch V3({len(v3_epi_keys)}) vs Direct({len(direct_epi_keys)})"
        )
    return max_diff, rec_xyz, rec_ids, v3_epitope_ids


def compute_c5_cbeta8(
    backbones: np.ndarray,
    rec_xyz: np.ndarray,
    rec_ids: np.ndarray,
    epitope_ids: set[int],
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact V3 epitope_coverage (C5, 5.0 A) and Cbeta8 (8.0 A) via V3 backbone.epitope_coverage."""
    n = len(backbones)
    if n == 0:
        return np.empty(0, dtype=float), np.empty(0, dtype=float)
    tree = cKDTree(np.asarray(rec_xyz, dtype=float).reshape(-1, 3), copy_data=True)
    ids = np.asarray(rec_ids)
    allowed = frozenset(epitope_ids)
    c5 = np.zeros(n, dtype=float)
    cb8 = np.zeros(n, dtype=float)
    for i in range(n):
        xyz = backbones[i]
        c5[i] = epitope_coverage(xyz.reshape(-1, 3), tree, ids, allowed, cutoff_A=5.0)
        cb8[i] = epitope_coverage(virtual_cb(xyz), tree, ids, allowed, cutoff_A=8.0)
    return c5, cb8


def discover_topup_files(pdb: str, extra_attempts: int) -> dict[int, Path]:
    """Discover and strictly validate all E0 top-up CIF files for one target."""
    gen_dir = E0_TOPUP_RUN / "generation" / pdb
    exec_path = gen_dir / "execution.json"
    if not exec_path.is_file():
        raise FileNotFoundError(f"E0 top-up execution.json missing for {pdb}: {exec_path}")
    exec_rec = json.loads(exec_path.read_text(encoding="utf-8"))
    if exec_rec.get("exit_code") != 0 or int(exec_rec.get("generated_files", -1)) != extra_attempts:
        raise ValueError(
            f"E0 top-up incomplete for {pdb}: exit_code={exec_rec.get('exit_code')}, "
            f"generated_files={exec_rec.get('generated_files')} vs expected {extra_attempts}"
        )

    out_dir = gen_dir / "outputs"
    pattern = re.compile(rf"{re.escape(pdb)}_direct_(\d+)_generated\.cif(?:\.(?:gz|zst|bz2|xz))?$")
    indexed: dict[int, Path] = {}
    outside: list[str] = []
    dups: list[str] = []
    for path in sorted(out_dir.rglob(f"{pdb}_direct_*_generated.cif*")):
        match = pattern.fullmatch(path.name)
        if not match or not path.is_file():
            continue
        idx = int(match.group(1))
        if not 0 <= idx < extra_attempts:
            outside.append(str(path))
        elif idx in indexed:
            dups.append(str(path))
        else:
            indexed[idx] = path
    if outside:
        raise ValueError(f"{pdb}: found {len(outside)} outside-budget top-up files (e.g. {outside[0]})")
    if dups:
        raise ValueError(f"{pdb}: found {len(dups)} duplicate top-up indices (e.g. {dups[0]})")
    if len(indexed) != extra_attempts or set(indexed) != set(range(extra_attempts)):
        missing = sorted(set(range(extra_attempts)) - set(indexed))
        raise ValueError(f"{pdb}: expected {extra_attempts} top-up files, got {len(indexed)}; missing={missing[:10]}")
    return indexed


def parse_targets(raw: list[str] | None) -> list[str]:
    if not raw:
        return list(ALL_23_ORDERED)
    wanted = {p.strip().lower() for item in raw for p in item.split(",") if p.strip()}
    unknown = sorted(wanted - set(ALL_23_ORDERED))
    if unknown:
        raise ValueError(f"Unknown target PDB IDs: {unknown}")
    return [p for p in ALL_23_ORDERED if p in wanted]


def load_historical_direct_1k(pdb: str, target_length: int) -> tuple[list[dict], np.ndarray, dict]:
    """Load and validate historical 0..999 audited Direct RFD4 records."""
    hist_dir = HIST_DIRECT_RUN / "targets" / pdb
    with gzip.open(hist_dir / "all_candidates.csv.gz", "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    with np.load(hist_dir / "backbones.npz", allow_pickle=False) as archive:
        bb = np.asarray(archive["backbones"], dtype=np.float64)
    hist_audit = json.loads((hist_dir / "independent_audit.json").read_text(encoding="utf-8"))
    hist_summary = json.loads((hist_dir / "summary.json").read_text(encoding="utf-8"))

    if len(rows) != HISTORICAL_ATTEMPTS:
        raise ValueError(f"{pdb}: expected {HISTORICAL_ATTEMPTS} historical rows, got {len(rows)}")
    if bb.shape != (HISTORICAL_ATTEMPTS, target_length, 4, 3):
        raise ValueError(f"{pdb}: historical backbones.npz shape {bb.shape} != {(HISTORICAL_ATTEMPTS, target_length, 4, 3)}")
    if int(hist_audit["n_failures"]) != 0 or int(hist_audit["n_bb_rec_below_070"]) != 0 or int(hist_audit["n_bb_intra_below_070"]) != 0:
        raise ValueError(f"{pdb}: historical independent_audit had non-zero failures: {hist_audit['n_failures']}")

    parsed_rows = []
    for idx, r in enumerate(rows):
        if int(r["cand_idx"]) != idx:
            raise ValueError(f"{pdb}: historical cand_idx mismatch at {idx}: {r['cand_idx']}")
        valid = r["valid"] == "True"
        if valid and not np.isfinite(bb[idx]).all():
            raise ValueError(f"{pdb}: historical valid row {idx} has non-finite backbone")
        parsed_rows.append({
            "pdb": pdb,
            "cand_idx": idx,
            "generation_index": int(r["generation_index"]),
            "source_wave": "historical_1k",
            "valid": valid,
            "sequence": r["sequence"],
            "contains_cys": r["contains_cys"] == "True",
            "readable_backbone": r["readable_backbone"] == "True",
            "unique_sequence": r["unique_sequence"] == "True",
            "duplicate_of": int(r["duplicate_of"]) if r["duplicate_of"] not in ("", None) else None,
            "source_path": r["source_path"],
            "reason": r["reason"],
            "receptor_fit_rmsd_A": float(r["receptor_fit_rmsd_A"]) if r.get("receptor_fit_rmsd_A") not in ("", None) else None,
            "receptor_fit_max_error_A": float(r["receptor_fit_max_error_A"]) if r.get("receptor_fit_max_error_A") not in ("", None) else None,
            "receptor_fit_atoms": int(float(r["receptor_fit_atoms"])) if r.get("receptor_fit_atoms") not in ("", None) else None,
            "receptor_fit_determinant": float(r["receptor_fit_determinant"]) if r.get("receptor_fit_determinant") not in ("", None) else None,
            "native_bbRMSD_A": float(r["native_bbRMSD_A"]) if r.get("native_bbRMSD_A") not in ("", None) else None,
            "raw_severe_clashes": int(float(r["raw_severe_clashes"])) if r.get("raw_severe_clashes") not in ("", None) else None,
            "raw_max_clash_excess_A": float(r["raw_max_clash_excess_A"]) if r.get("raw_max_clash_excess_A") not in ("", None) else None,
            "epitope_min_distance_A": float(r["epitope_min_distance_A"]) if r.get("epitope_min_distance_A") not in ("", None) else None,
            "audit_n_bb_rec_below_070": 0,
            "audit_n_bb_intra_below_070": 0,
        })
    return parsed_rows, bb, hist_summary


def load_v3_frozen_pool(pdb: str, rec_xyz: np.ndarray, rec_ids: np.ndarray, epitope_ids: set[int]) -> dict:
    """Load authoritative V3 Frozen (07_06 Stage 1 / Plan 27 Stage 2) pool with full parity checks."""
    stage = "stage1" if pdb in STAGE1_TARGETS else "stage2"
    search_dir = (S1_SEARCH_ROOT if stage == "stage1" else S2_SEARCH_ROOT) / pdb
    rank_dir = (S1_RANK_ROOT if stage == "stage1" else S2_RANK_ROOT) / pdb
    stage2_in_root = S1_STAGE2_IN if stage == "stage1" else S2_STAGE2_IN

    settings = json.loads((search_dir / "settings.json").read_text(encoding="utf-8"))
    rank_audit = json.loads((rank_dir / "ranking_audit.json").read_text(encoding="utf-8"))
    with gzip.open(rank_dir / "ranking_details.json.gz", "rt", encoding="utf-8") as fh:
        rank_details = json.load(fh)

    if stage == "stage1":
        with gzip.open(S1_WAVEB_P25_RANK / pdb / "ranking_details.json.gz", "rt", encoding="utf-8") as fh:
            p25_det = json.load(fh)
        if (
            rank_details["indices"] != p25_det["indices"]
            or rank_details["ranking_indices"] != p25_det["ranking_indices"]
            or rank_details["selected_indices"] != p25_det["selected_indices"]
        ):
            raise AssertionError(f"{pdb}: Plan 26 vs Wave B Plan 25 ranking mismatch")

    tid = rank_audit["task_id"]
    target_length = int(rank_audit["target_length"])
    lib = SourceLibrary.load(paths.stored_path(settings["neutral_sources"]))
    states = load_states(search_dir / "pool.npz", lib)
    rec_doc = read_json(paths.stored_path(settings["neutral_receptor"]))
    receptor = rec_doc["receptor"]

    # Strict 0.70 full-pool audit via V3 backbone.strict_audit
    full_070_flags = v3_strict_audit(states, receptor)
    if len(full_070_flags) != len(states) or not all(full_070_flags):
        raise AssertionError(f"{pdb}: V3 strict full_070 audit failed")

    bb_npz_path = stage2_in_root / tid / "backbones.npz"
    with np.load(bb_npz_path, allow_pickle=False) as archive:
        v3_bb_all = np.asarray(archive["backbones"], dtype=np.float64)
    if len(states) > 0:
        pool_xyz = np.stack([s.xyz for s in states]).astype(np.float64, copy=False)
        if pool_xyz.shape != v3_bb_all.shape or pool_xyz.tobytes() != v3_bb_all.tobytes():
            raise AssertionError(f"{pdb}: V3 backbones.npz bytes differ from pool.npz")
    else:
        if len(v3_bb_all) != 0:
            raise AssertionError(f"{pdb}: expected empty backbones.npz")

    indices_disc = [int(i) for i in rank_details["indices"]]
    order_sbb = [int(i) for i in rank_details["ranking_indices"]]
    sel_sbb_global = [int(i) for i in rank_details["selected_indices"]]
    rep_seq_by_idx = {int(idx): seq for seq, idx in rank_details["representatives"].items()}
    if len(rep_seq_by_idx) != len(indices_disc) or len(indices_disc) != len(order_sbb):
        raise AssertionError(f"{pdb}: V3 representative cardinality mismatch")
    if sel_sbb_global != order_sbb[: min(TOP_K, len(order_sbb))]:
        raise AssertionError(f"{pdb}: V3 selected_indices != top100 of ranking_indices")

    fr = rank_details["feature_raw"]
    sbb_soft_map = {int(k): float(v) for k, v in rank_details["sbb_soft"].items()}
    c5_map: dict[int, float] = {}
    cb8_map: dict[int, float] = {}
    disc_keys: dict[int, tuple[int, int, int, int]] = {}
    for idx in indices_disc:
        c5_val = float(fr[str(idx)]["C5"])
        cb8_val = float(fr[str(idx)]["Cbeta8"])
        pool_ec = float(states[idx].info["epitope_coverage"])
        if abs(pool_ec - c5_val) > 1e-12:
            raise AssertionError(f"{pdb}: cand_idx={idx} pool.epitope_coverage != feature_raw.C5 ({pool_ec} vs {c5_val})")
        c5_map[idx] = c5_val
        cb8_map[idx] = cb8_val
        disc_keys[idx] = earliest_key(states[idx].info, states[idx].discovery)

    # Spot-verify exact recomputation parity of C5 & Cbeta8 via backbone.epitope_coverage
    if indices_disc:
        sample_ids = indices_disc[: min(25, len(indices_disc))]
        re_c5, re_cb8 = compute_c5_cbeta8(v3_bb_all[sample_ids], rec_xyz, rec_ids, epitope_ids)
        for j, idx in enumerate(sample_ids):
            if abs(re_c5[j] - c5_map[idx]) > 1e-12 or abs(re_cb8[j] - cb8_map[idx]) > 1e-12:
                raise AssertionError(f"{pdb}: C5/Cbeta8 recompute parity failed on cand_idx={idx}")

    # Compute exact max backbone atom displacement (A) from ORIGINAL donor coordinates in SourceLibrary.
    # Missing/invalid owner provenance is recorded explicitly as None (never treated as 0.0).
    donor_disp_map: dict[int, float | None] = {}
    n_missing_donor_disp = 0
    for idx in indices_disc:
        st = states[idx]
        owners = getattr(st, "owners", None)
        if (
            owners is None
            or len(owners) != len(st.xyz)
            or np.any(owners < 0)
            or np.any(owners >= len(lib.xyz))
        ):
            donor_disp_map[idx] = None
            n_missing_donor_disp += 1
            continue
        orig_xyz = lib.xyz[owners]
        if orig_xyz.shape != st.xyz.shape or not np.isfinite(orig_xyz).all() or not np.isfinite(st.xyz).all():
            donor_disp_map[idx] = None
            n_missing_donor_disp += 1
            continue
        d_val = float(np.max(np.linalg.norm(st.xyz - orig_xyz, axis=-1)))
        if not math.isfinite(d_val):
            donor_disp_map[idx] = None
            n_missing_donor_disp += 1
        else:
            donor_disp_map[idx] = d_val

    # Exact v3.1 selection.py epitope_coverage ranking: (-C5, earliest_key, cand_idx) — label-free!
    order_epcov = sorted(indices_disc, key=lambda i: (-c5_map[i], disc_keys[i], i))

    return {
        "pdb": pdb,
        "stage": stage,
        "task_id": tid,
        "target_length": target_length,
        "settings": settings,
        "backbones_path": str(bb_npz_path),
        "backbones": v3_bb_all,
        "n_logical_records": len(states),
        "indices_disc": indices_disc,
        "order_sbb": order_sbb,
        "order_epcov": order_epcov,
        "sel_sbb_global": sel_sbb_global,
        "rep_seq_by_idx": rep_seq_by_idx,
        "c5_map": c5_map,
        "cb8_map": cb8_map,
        "sbb_soft_map": sbb_soft_map,
        "disc_keys": disc_keys,
        "donor_disp_map": donor_disp_map,
        "n_missing_donor_disp": n_missing_donor_disp,
        "owners_by_idx": {idx: states[idx].info.get("owners") for idx in indices_disc},
    }


def rerank_within_clusters_softdisp(
    pdb: str,
    order_sbb: list[int],
    l1_sbb_labels: list[int],
    cap10_sel: list[int],
    cap10_lbl: list[int],
    sbb_soft_map: dict[int, float],
    donor_disp_map: dict[int, float | None],
    *,
    d0: float = SOFTDISP_THRESHOLD_A,
    scale: float = SOFTDISP_SCALE_A,
    hard_cutoff: float = HARD_FILTER_DISP_A,
) -> tuple[list[int], list[int], dict[int, dict], dict]:
    """Plan 03 / E2b within-cluster soft-displacement rerank + offline hard-filter diagnostic.

    Keeps the exact `v3_sbb_cap10_self` active clusters and per-cluster slot counts fixed,
    and reranks L1 candidates within each cluster by:
        r / (1.0 + (max(0.0, d - 0.40) / 0.10) ** 2)
    where r in (0, 1] is the high-score-first within-cluster percentile of `sbb_soft_score`
    and `d` is the max atom displacement (A) from original donor coordinates.
    Missing `d` (None) is reported separately and NEVER treated as 0.0.
    """
    l1_cid_by_idx = dict(zip(order_sbb, l1_sbb_labels, strict=True))
    orig_rank = {idx: rank for rank, idx in enumerate(order_sbb)}
    for idx, cid in zip(cap10_sel, cap10_lbl, strict=True):
        if l1_cid_by_idx[idx] != cid:
            raise AssertionError(f"{pdb}: cap10_self cluster ID mismatch vs full L1 clustering on cand_idx={idx}")

    members_by_cid: dict[int, list[int]] = defaultdict(list)
    for idx, cid in zip(order_sbb, l1_sbb_labels, strict=True):
        members_by_cid[cid].append(idx)

    slot_quota = Counter(cap10_lbl)
    reranked_by_cid: dict[int, list[int]] = {}
    softdisp_meta: dict[int, dict] = {}

    for cid, members in members_by_cid.items():
        m = len(members)
        scores = np.asarray([sbb_soft_map[i] for i in members], dtype=float)
        # High-score-first percentile strictly in (0, 1]: highest sbb_soft_score -> 1.0, lowest -> 1/m > 0.
        pcts = rankdata(scores, method="average") / float(m)
        scored_members = []
        for idx, r_val in zip(members, pcts, strict=True):
            d_val = donor_disp_map.get(idx)
            if d_val is None or not math.isfinite(d_val):
                soft_score = None
                penalty = None
                sort_key = (1, 0.0, orig_rank[idx], idx)
            else:
                excess = max(0.0, float(d_val) - d0)
                penalty = 1.0 + (excess / scale) ** 2
                soft_score = float(r_val / penalty)
                sort_key = (0, -soft_score, orig_rank[idx], idx)
            softdisp_meta[idx] = {
                "donor_max_disp_A": d_val,
                "within_cluster_pct_r": float(r_val),
                "softdisp_penalty": penalty,
                "softdisp_score": soft_score,
                "fixed_cluster_id": int(cid),
            }
            scored_members.append((sort_key, idx))
        scored_members.sort(key=lambda item: item[0])
        reranked_by_cid[cid] = [idx for _, idx in scored_members]

    # Reconstruct selected list keeping exact v3_sbb_cap10_self cluster slots & ordering
    cursor: Counter[int] = Counter()
    softdisp_sel: list[int] = []
    softdisp_fixed_cids: list[int] = []
    for cid in cap10_lbl:
        pos = cursor[cid]
        cand_idx = reranked_by_cid[cid][pos]
        cursor[cid] += 1
        softdisp_sel.append(cand_idx)
        softdisp_fixed_cids.append(cid)

    if len(softdisp_sel) != len(cap10_sel) or len(set(softdisp_sel)) != len(softdisp_sel):
        raise AssertionError(f"{pdb}: softdisp selection cardinality or uniqueness violated")
    if Counter(softdisp_fixed_cids) != slot_quota:
        raise AssertionError(f"{pdb}: softdisp per-cluster slot counts differ from v3_sbb_cap10_self")

    # Offline diagnostic: full L1 + fixed cap10 clusters under hard deletion d >= 0.49 A (missing d tracked separately)
    def disp_summary(ids: list[int]) -> dict:
        finite = [float(donor_disp_map[i]) for i in ids if donor_disp_map.get(i) is not None]
        n_miss = sum(1 for i in ids if donor_disp_map.get(i) is None)
        n_ge40 = sum(1 for v in finite if v >= d0)
        n_ge49 = sum(1 for v in finite if v >= hard_cutoff)
        n_lt49 = sum(1 for v in finite if v < hard_cutoff)
        return {
            "n_total": len(ids),
            "n_known_d": len(finite),
            "n_missing_d": n_miss,
            "n_d_lt_049": n_lt49,
            "n_d_ge_040": n_ge40,
            "n_d_ge_049": n_ge49,
            "frac_d_ge_049_of_known": float(n_ge49 / len(finite)) if finite else None,
            "d_min_A": float(min(finite)) if finite else None,
            "d_median_A": float(np.median(finite)) if finite else None,
            "d_mean_A": float(np.mean(finite)) if finite else None,
            "d_p75_A": float(np.quantile(finite, 0.75)) if finite else None,
            "d_max_A": float(max(finite)) if finite else None,
        }

    l1_disp = disp_summary(order_sbb)
    cap10_disp = disp_summary(cap10_sel)
    softdisp_disp = disp_summary(softdisp_sel)

    # Cluster-level wipeout analysis on FULL L1 clusters and on ACTIVE cap10 clusters
    l1_clusters_wiped_hard049 = 0
    l1_clusters_with_only_missing_d = 0
    for cid, members in members_by_cid.items():
        has_lt49 = any(donor_disp_map.get(i) is not None and donor_disp_map[i] < hard_cutoff for i in members)
        has_known = any(donor_disp_map.get(i) is not None for i in members)
        if not has_known:
            l1_clusters_with_only_missing_d += 1
        if not has_lt49:
            l1_clusters_wiped_hard049 += 1

    active_cids = sorted(slot_quota.keys())
    cap10_selected_by_cid: dict[int, list[int]] = defaultdict(list)
    for idx, cid in zip(cap10_sel, cap10_lbl, strict=True):
        cap10_selected_by_cid[cid].append(idx)

    cap10_clusters_wiped_in_selected = 0
    cap10_clusters_wiped_in_full_l1 = 0
    cap10_slots_unfillable_within_cluster_hard049 = 0
    per_cluster_diag = []
    for cid in active_cids:
        l1_m = members_by_cid[cid]
        sel_m = cap10_selected_by_cid[cid]
        quota = slot_quota[cid]
        l1_lt49 = sum(1 for i in l1_m if donor_disp_map.get(i) is not None and donor_disp_map[i] < hard_cutoff)
        l1_ge49 = sum(1 for i in l1_m if donor_disp_map.get(i) is not None and donor_disp_map[i] >= hard_cutoff)
        l1_miss = sum(1 for i in l1_m if donor_disp_map.get(i) is None)
        sel_lt49 = sum(1 for i in sel_m if donor_disp_map.get(i) is not None and donor_disp_map[i] < hard_cutoff)
        sd_m = reranked_by_cid[cid][:quota]
        sd_lt49 = sum(1 for i in sd_m if donor_disp_map.get(i) is not None and donor_disp_map[i] < hard_cutoff)
        if sel_lt49 == 0:
            cap10_clusters_wiped_in_selected += 1
        if l1_lt49 == 0:
            cap10_clusters_wiped_in_full_l1 += 1
        cap10_slots_unfillable_within_cluster_hard049 += max(0, quota - l1_lt49)
        per_cluster_diag.append({
            "cluster_id": int(cid),
            "l1_size": len(l1_m),
            "l1_lt_049": l1_lt49,
            "l1_ge_049": l1_ge49,
            "l1_missing_d": l1_miss,
            "fixed_slot_quota": int(quota),
            "cap10_sel_lt_049": sel_lt49,
            "softdisp_sel_lt_049": sd_lt49,
            "changed_slots_in_cluster": len(set(sd_m) - set(sel_m)),
            "wiped_by_hard_049_in_l1": l1_lt49 == 0,
        })

    n_l1_clusters = len(members_by_cid)
    n_cap10_clusters = len(active_cids)
    # Pool-level slot survival under global hard deletion d >= 0.49 A (with cap=10, backfill=True on surviving L1)
    l1_slots_before = min(TOP_K, len(order_sbb))
    l1_slots_surviving_hard049 = min(TOP_K, l1_disp["n_d_lt_049"])
    l1_slots_lost_hard049 = l1_slots_before - l1_slots_surviving_hard049

    diagnostic = {
        "pdb": pdb,
        "softdisp_formula": f"r / (1.0 + (max(0.0, d - {d0:.2f}) / {scale:.2f}) ** 2), r in (0, 1]",
        "hard_filter_cutoff_A": hard_cutoff,
        "l1_pool": {
            **l1_disp,
            "n_clusters_total": n_l1_clusters,
            "n_clusters_wiped_by_hard_049": l1_clusters_wiped_hard049,
            "n_clusters_surviving_hard_049": n_l1_clusters - l1_clusters_wiped_hard049,
            "cluster_wipeout_frac_hard_049": float(l1_clusters_wiped_hard049 / n_l1_clusters) if n_l1_clusters else 0.0,
            "n_clusters_only_missing_d": l1_clusters_with_only_missing_d,
            "top100_slots_before": l1_slots_before,
            "top100_slots_surviving_hard_049": l1_slots_surviving_hard049,
            "top100_slots_lost_hard_049": l1_slots_lost_hard049,
        },
        "v3_sbb_cap10_self_baseline": {
            **cap10_disp,
            "n_active_clusters": n_cap10_clusters,
            "clusters_100pct_ge_049_in_selected": cap10_clusters_wiped_in_selected,
            "clusters_wiped_by_hard_049_in_full_l1": cap10_clusters_wiped_in_full_l1,
            "active_cluster_wipeout_frac_hard_049": float(cap10_clusters_wiped_in_full_l1 / n_cap10_clusters) if n_cap10_clusters else 0.0,
            "fixed_cluster_slots_unfillable_hard_049": cap10_slots_unfillable_within_cluster_hard049,
            "selected_slots_deleted_directly_by_hard_049": cap10_disp["n_d_ge_049"] + cap10_disp["n_missing_d"],
        },
        "v3_sbb_cap10_softdisp_rerank": {
            **softdisp_disp,
            "n_active_clusters_preserved": n_cap10_clusters,
            "slots_changed_vs_cap10_self": len(set(softdisp_sel) - set(cap10_sel)),
            "gain_d_lt_049_slots_vs_cap10_self": softdisp_disp["n_d_lt_049"] - cap10_disp["n_d_lt_049"],
            "reduction_d_ge_049_slots_vs_cap10_self": cap10_disp["n_d_ge_049"] - softdisp_disp["n_d_ge_049"],
        },
        "per_active_cluster": per_cluster_diag,
    }
    return softdisp_sel, softdisp_fixed_cids, softdisp_meta, diagnostic


def main(argv: list[str] | None = None) -> int:
    t0 = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", nargs="+", help="Restrict to specific PDB IDs (space or comma separated)")
    parser.add_argument("--workers", type=int, default=min(64, os.cpu_count() or 16),
                        help="Max CPU worker processes (default: min(64, ncpu))")
    parser.add_argument("--out-dir", type=Path, default=None,
                        help="Output directory (default: trial root, or trial_root/_dry_run when --dry-run)")
    parser.add_argument("--dry-run", action="store_true",
                        help="CPU verification run writing into _dry_run/ without touching production outputs")
    args = parser.parse_args(argv)

    targets = parse_targets(args.targets)
    workers = max(1, min(64, int(args.workers)))
    out_dir = (args.out_dir if args.out_dir is not None
               else (TRIAL_ROOT / "_dry_run" if args.dry_run else TRIAL_ROOT)).resolve()
    if not out_dir.is_relative_to(TRIAL_ROOT.resolve()):
        raise ValueError(f"Output directory must stay inside {TRIAL_ROOT}: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"[step1] start targets={len(targets)} ({','.join(targets)}) workers={workers} "
        f"dry_run={args.dry_run} out_dir={out_dir}",
        flush=True,
    )

    # Load locked Direct baseline manifest, historical selections, top-up manifest, and Dpep AF3 manifest.
    topup_manifest = json.loads((E0_TOPUP_RUN / "topup_manifest.json").read_text(encoding="utf-8"))
    topup_by_pdb = {t["pdb"].lower(): t for t in topup_manifest["tasks"]}
    hist_sel_all = json.loads((HIST_DIRECT_RUN / "selection_manifest.json").read_text(encoding="utf-8"))
    hist_first100_by_pdb: dict[str, list[dict]] = defaultdict(list)
    for row in hist_sel_all:
        if row["arm"] == "direct_first100":
            hist_first100_by_pdb[row["pdb"].lower()].append(row)
    dpep_manifest = json.loads(DPEP_MANIFEST_PATH.read_text(encoding="utf-8"))

    # Discover all top-up CIF files upfront before spawning worker pool.
    topup_files_by_pdb: dict[str, dict[int, Path]] = {}
    inspect_chunks: list[tuple[dict, list[tuple[int, str]]]] = []
    chunk_size = 40
    total_new_files = 0
    for pdb in targets:
        task = topup_by_pdb[pdb]
        extra = int(task["extra_attempts"])
        total_100h = int(task["total_100H"])
        if total_100h != HISTORICAL_ATTEMPTS + extra:
            raise AssertionError(f"{pdb}: total_100H ({total_100h}) != 1000 + extra ({extra})")
        files = discover_topup_files(pdb, extra)
        topup_files_by_pdb[pdb] = files
        total_new_files += len(files)
        ordered_items = [(idx, str(files[idx])) for idx in range(extra)]
        for start in range(0, len(ordered_items), chunk_size):
            inspect_chunks.append((task, ordered_items[start : start + chunk_size]))

    print(f"[step1] auditing {total_new_files} new E0 Direct RFD4 CIFs across {len(inspect_chunks)} chunks...", flush=True)
    t_audit = time.monotonic()
    new_audit_by_pdb: dict[str, dict[int, tuple[dict, np.ndarray | None]]] = {p: {} for p in targets}
    if inspect_chunks:
        with ProcessPoolExecutor(max_workers=min(workers, len(inspect_chunks))) as pool:
            for chunk_res in pool.map(_worker_inspect_chunk, inspect_chunks):
                for gen_idx, row, bb in chunk_res:
                    new_audit_by_pdb[row["pdb"]][gen_idx] = (row, bb)
    audit_wall_s = time.monotonic() - t_audit
    print(f"[step1] Direct RFD4 audit complete in {audit_wall_s:.2f}s ({total_new_files / max(audit_wall_s, 1e-6):.1f} files/s)", flush=True)

    # Merge Direct 100*H_t, verify receptor frames, compute C5, load V3 pools, compute m_t, and select all arms.
    per_target_summary: list[dict] = []
    all_selection_entries: list[dict] = []
    e2b_diagnostics_by_pdb: dict[str, dict] = {}
    union_seqs_by_pdb: dict[str, set[str]] = {p: set() for p in targets}
    seq_arms_by_key: dict[tuple[str, str], list[str]] = defaultdict(list)

    direct_csv_fields = [
        "pdb", "cand_idx", "generation_index", "source_wave", "valid", "sequence",
        "contains_cys", "readable_backbone", "unique_sequence", "duplicate_of",
        "source_path", "reason", "receptor_fit_rmsd_A", "receptor_fit_max_error_A",
        "receptor_fit_atoms", "receptor_fit_determinant", "native_bbRMSD_A",
        "raw_severe_clashes", "raw_max_clash_excess_A", "epitope_min_distance_A",
        "audit_n_bb_rec_below_070", "audit_n_bb_intra_below_070", "C5", "Cbeta8",
    ]

    for pdb in targets:
        task = topup_by_pdb[pdb]
        target_length = int(task["target_length"])
        total_100h = int(task["total_100H"])
        extra = int(task["extra_attempts"])
        h_t = total_100h // 100
        if h_t * 100 != total_100h:
            raise AssertionError(f"{pdb}: total_100H={total_100h} not divisible by 100")
        stage = "stage1" if pdb in STAGE1_TARGETS else "stage2"
        bucket = length_bucket(target_length)

        # 1. Load V3 settings and verify exact unified receptor frame + hotspots
        search_dir = (S1_SEARCH_ROOT if stage == "stage1" else S2_SEARCH_ROOT) / pdb
        v3_settings = json.loads((search_dir / "settings.json").read_text(encoding="utf-8"))
        frame_max_diff, rec_xyz, rec_ids, epitope_ids = verify_receptor_and_hotspots(v3_settings, task)

        # 2. Load historical 0..999 and merge with audited 1000..100*H_t-1
        hist_rows, hist_bb, hist_summary = load_historical_direct_1k(pdb, target_length)
        merged_bb = np.full((total_100h, target_length, 4, 3), np.nan, dtype=np.float64)
        merged_bb[:HISTORICAL_ATTEMPTS] = hist_bb

        merged_rows: list[dict] = []
        seen_seq: dict[str, int] = {}
        for idx, row in enumerate(hist_rows):
            if row["valid"]:
                seq = row["sequence"]
                exp_unique = seq not in seen_seq
                exp_dup = seen_seq.get(seq)
                if row["unique_sequence"] != exp_unique or row["duplicate_of"] != exp_dup:
                    raise AssertionError(f"{pdb}: historical dedup mismatch at cand_idx={idx}")
                seen_seq.setdefault(seq, idx)
            row["C5"] = ""
            row["Cbeta8"] = ""
            merged_rows.append(row)

        n_hist_valid = sum(r["valid"] for r in merged_rows)
        n_hist_unique = len(seen_seq)
        if n_hist_unique != int(hist_summary["n_unique_sequences"]):
            raise AssertionError(f"{pdb}: historical unique mismatch {n_hist_unique} vs {hist_summary['n_unique_sequences']}")

        new_audit_map = new_audit_by_pdb[pdb]
        if len(new_audit_map) != extra:
            raise AssertionError(f"{pdb}: audited {len(new_audit_map)} new files != {extra}")

        for gen_idx in range(extra):
            cand_idx = HISTORICAL_ATTEMPTS + gen_idx
            raw_row, bb = new_audit_map[gen_idx]
            if bb is not None:
                merged_bb[cand_idx] = bb
            valid = bool(raw_row["valid"])
            seq = str(raw_row.get("sequence", ""))
            unique_seq = False
            dup_of = None
            if valid:
                unique_seq = seq not in seen_seq
                dup_of = seen_seq.get(seq)
                seen_seq.setdefault(seq, cand_idx)
            merged_rows.append({
                "pdb": pdb,
                "cand_idx": cand_idx,
                "generation_index": gen_idx,
                "source_wave": "e0_topup",
                "valid": valid,
                "sequence": seq,
                "contains_cys": bool(raw_row.get("contains_cys", False)),
                "readable_backbone": bool(raw_row.get("readable_backbone", False)),
                "unique_sequence": unique_seq,
                "duplicate_of": dup_of,
                "source_path": str(raw_row.get("source_path", "")),
                "reason": str(raw_row.get("reason", "")),
                "receptor_fit_rmsd_A": raw_row.get("receptor_fit_rmsd_A"),
                "receptor_fit_max_error_A": raw_row.get("receptor_fit_max_error_A"),
                "receptor_fit_atoms": raw_row.get("receptor_fit_atoms"),
                "receptor_fit_determinant": raw_row.get("receptor_fit_determinant"),
                "native_bbRMSD_A": raw_row.get("native_bbRMSD_A"),
                "raw_severe_clashes": raw_row.get("raw_severe_clashes"),
                "raw_max_clash_excess_A": raw_row.get("raw_max_clash_excess_A"),
                "epitope_min_distance_A": raw_row.get("epitope_min_distance_A"),
                "audit_n_bb_rec_below_070": int(raw_row.get("audit_n_bb_rec_below_070", 0)),
                "audit_n_bb_intra_below_070": int(raw_row.get("audit_n_bb_intra_below_070", 0)),
                "C5": "",
                "Cbeta8": "",
            })

        if len(merged_rows) != total_100h:
            raise AssertionError(f"{pdb}: merged rows {len(merged_rows)} != {total_100h}")

        # 3. Compute exact V3 epitope_coverage (C5) & Cbeta8 on every valid unique-sequence Direct 100H_t candidate
        d_valid_unique_indices = [r["cand_idx"] for r in merged_rows if r["valid"] and r["unique_sequence"]]
        d_seq_by_idx = {idx: merged_rows[idx]["sequence"] for idx in d_valid_unique_indices}
        d_c5_arr, d_cb8_arr = compute_c5_cbeta8(merged_bb[d_valid_unique_indices], rec_xyz, rec_ids, epitope_ids)
        d_c5_map: dict[int, float] = {}
        d_cb8_map: dict[int, float] = {}
        for idx, c5_v, cb8_v in zip(d_valid_unique_indices, d_c5_arr, d_cb8_arr, strict=True):
            d_c5_map[idx] = float(c5_v)
            d_cb8_map[idx] = float(cb8_v)
            merged_rows[idx]["C5"] = float(c5_v)
            merged_rows[idx]["Cbeta8"] = float(cb8_v)

        # Save merged Direct 100H_t target directory
        direct_target_dir = out_dir / "direct_100h" / pdb
        direct_target_dir.mkdir(parents=True, exist_ok=True)
        direct_bb_path = direct_target_dir / "backbones.npz"
        write_csv_gz_atomic(direct_target_dir / "all_candidates.csv.gz", merged_rows, direct_csv_fields)
        with atomic_file(direct_bb_path) as stream:
            np.savez_compressed(stream, backbones=merged_bb)

        n_direct_valid = sum(r["valid"] for r in merged_rows)
        n_direct_unique = len(d_valid_unique_indices)
        n_direct_new_valid = n_direct_valid - n_hist_valid
        n_direct_new_unique = n_direct_unique - n_hist_unique
        n_audit_rec_fail = sum(r["audit_n_bb_rec_below_070"] for r in merged_rows)
        n_audit_intra_fail = sum(r["audit_n_bb_intra_below_070"] for r in merged_rows)
        if n_audit_rec_fail != 0 or n_audit_intra_fail != 0:
            raise AssertionError(f"{pdb}: strict 0.70 audit violations detected after merge")

        direct_target_summary = {
            "pdb": pdb,
            "task_id": task["task_id"],
            "stage": stage,
            "target_length": target_length,
            "length_bucket": bucket,
            "H_t": h_t,
            "attempt_budget_100H": total_100h,
            "historical_attempts": HISTORICAL_ATTEMPTS,
            "topup_attempts": extra,
            "n_valid_total": n_direct_valid,
            "n_valid_hist_1k": n_hist_valid,
            "n_valid_topup": n_direct_new_valid,
            "n_unique_total": n_direct_unique,
            "n_unique_hist_1k": n_hist_unique,
            "n_unique_topup_added": n_direct_new_unique,
            "strict_070_audit_failures": 0,
            "n_bb_rec_below_070": 0,
            "n_bb_intra_below_070": 0,
            "rejection_reasons_100H": dict(Counter(r["reason"] for r in merged_rows if not r["valid"])),
            "rejection_reasons_topup": dict(Counter(r["reason"] for r in merged_rows[HISTORICAL_ATTEMPTS:] if not r["valid"])),
            "receptor_frame_max_diff_A": frame_max_diff,
            "declared_epitope_residues": len(epitope_ids),
        }
        write_json_atomic(direct_target_dir / "summary.json", direct_target_summary)

        # 4. Load V3 Frozen pool
        v3 = load_v3_frozen_pool(pdb, rec_xyz, rec_ids, epitope_ids)
        v3_bb = v3["backbones"]

        # 5. Compute L1 orderings & L1 cluster distributions
        # Direct Readout 1 (historical 0..999 IID anchor)
        d_hist_unique_indices = [idx for idx in d_valid_unique_indices if idx < HISTORICAL_ATTEMPTS]
        d_sel_first100 = d_hist_unique_indices[: min(TOP_K, len(d_hist_unique_indices))]
        # Parity assertion against locked 20261201 direct_first100 selection_manifest.json
        hist_ref = sorted(hist_first100_by_pdb[pdb], key=lambda r: int(r["rank"]))
        if [int(r["cand_idx"]) for r in hist_ref] != d_sel_first100:
            raise AssertionError(f"{pdb}: direct_first100 cand_idx differs from locked historical manifest")
        if [r["sequence"] for r in hist_ref] != [d_seq_by_idx[i] for i in d_sel_first100]:
            raise AssertionError(f"{pdb}: direct_first100 sequences differ from locked historical manifest")

        # Exact v3.1 selection.py epitope_coverage order for Direct 100H_t: (-C5, cand_idx) — label-free!
        d_order_epcov = sorted(d_valid_unique_indices, key=lambda i: (-d_c5_map[i], i))

        d_l1_gen_lbl, _, _ = greedy_cluster_indices(d_valid_unique_indices, merged_bb, CLUSTER_RADIUS_A)
        d_l1_epcov_lbl, _, _ = greedy_cluster_indices(d_order_epcov, merged_bb, CLUSTER_RADIUS_A)
        v3_l1_sbb_lbl, _, _ = greedy_cluster_indices(v3["order_sbb"], v3_bb, CLUSTER_RADIUS_A)
        v3_l1_epcov_lbl, _, _ = greedy_cluster_indices(v3["order_epcov"], v3_bb, CLUSTER_RADIUS_A)

        d_epcov_counts = Counter(d_l1_epcov_lbl)
        v3_epcov_counts = Counter(v3_l1_epcov_lbl)
        v3_sbb_counts = Counter(v3_l1_sbb_lbl)

        # Shared dynamic cluster cap via exact fragment_stitch_v3.score.selection.resolve_dynamic_cluster_cap!
        m_t_epcov_shared = resolve_dynamic_cluster_cap(
            {"direct_epcov": d_epcov_counts, "v3_epcov": v3_epcov_counts},
            top_k=TOP_K,
            min_cap=MIN_DYNAMIC_CAP,
        )
        m_t_sbb_shared = resolve_dynamic_cluster_cap(
            {"direct_epcov": d_epcov_counts, "v3_sbb": v3_sbb_counts},
            top_k=TOP_K,
            min_cap=MIN_DYNAMIC_CAP,
        )
        m_t_direct_self = resolve_dynamic_cluster_cap({"direct_epcov": d_epcov_counts}, top_k=TOP_K, min_cap=MIN_DYNAMIC_CAP)
        m_t_v3_epcov_self = resolve_dynamic_cluster_cap({"v3_epcov": v3_epcov_counts}, top_k=TOP_K, min_cap=MIN_DYNAMIC_CAP)
        m_t_v3_sbb_self = resolve_dynamic_cluster_cap({"v3_sbb": v3_sbb_counts}, top_k=TOP_K, min_cap=MIN_DYNAMIC_CAP)

        # 6. Produce all 8 Top-100 selections (all strictly full_070 audited)
        d_f100_lbl, _, _ = greedy_cluster_indices(d_sel_first100, merged_bb, CLUSTER_RADIUS_A)
        d_ep_glob_sel = d_order_epcov[: min(TOP_K, len(d_order_epcov))]
        d_ep_glob_lbl, _, _ = greedy_cluster_indices(d_ep_glob_sel, merged_bb, CLUSTER_RADIUS_A)
        d_ep_cap_sel, d_ep_cap_lbl, d_ep_cap_bf_set, d_ep_cap_bf = allocate_cluster_cap(
            d_order_epcov, merged_bb, TOP_K, m_t_epcov_shared, radius=CLUSTER_RADIUS_A, backfill=True
        )
        if d_ep_cap_bf != 0:
            raise AssertionError(f"{pdb}: direct_epcov_cap had non-zero backfill ({d_ep_cap_bf}) under dynamic m_t={m_t_epcov_shared}")

        v3_sbb_glob_sel = v3["sel_sbb_global"]
        v3_sbb_glob_lbl, _, _ = greedy_cluster_indices(v3_sbb_glob_sel, v3_bb, CLUSTER_RADIUS_A)
        v3_ep_glob_sel = v3["order_epcov"][: min(TOP_K, len(v3["order_epcov"]))]
        v3_ep_glob_lbl, _, _ = greedy_cluster_indices(v3_ep_glob_sel, v3_bb, CLUSTER_RADIUS_A)
        v3_ep_cap_sel, v3_ep_cap_lbl, v3_ep_cap_bf_set, v3_ep_cap_bf = allocate_cluster_cap(
            v3["order_epcov"], v3_bb, TOP_K, m_t_epcov_shared, radius=CLUSTER_RADIUS_A, backfill=True
        )
        if v3_ep_cap_bf != 0:
            raise AssertionError(f"{pdb}: v3_epcov_cap had non-zero backfill ({v3_ep_cap_bf}) under dynamic m_t={m_t_epcov_shared}")

        v3_sbb_cap_sel, v3_sbb_cap_lbl, v3_sbb_cap_bf_set, v3_sbb_cap_bf = allocate_cluster_cap(
            v3["order_sbb"], v3_bb, TOP_K, m_t_sbb_shared, radius=CLUSTER_RADIUS_A, backfill=True
        )
        if v3_sbb_cap_bf != 0:
            raise AssertionError(f"{pdb}: v3_sbb_cap had non-zero backfill ({v3_sbb_cap_bf}) under dynamic m_t={m_t_sbb_shared}")

        v3_sbb_q80_sel, v3_sbb_q80_lbl, v3_sbb_q80_bf_set, v3_sbb_q80_bf = allocate_quota_80_20(
            v3["order_sbb"], v3_bb, TOP_K, primary_fraction=0.8, radius=CLUSTER_RADIUS_A, backfill=True
        )

        # Symmetric self-capped cap=10 arms (backfill=True identically applied per arm)
        d_ep_cap10_sel, d_ep_cap10_lbl, d_ep_cap10_bf_set, _ = allocate_cluster_cap(
            d_order_epcov, merged_bb, TOP_K, MIN_DYNAMIC_CAP, radius=CLUSTER_RADIUS_A, backfill=True
        )
        v3_ep_cap10_sel, v3_ep_cap10_lbl, v3_ep_cap10_bf_set, _ = allocate_cluster_cap(
            v3["order_epcov"], v3_bb, TOP_K, MIN_DYNAMIC_CAP, radius=CLUSTER_RADIUS_A, backfill=True
        )
        v3_sbb_cap10_sel, v3_sbb_cap10_lbl, v3_sbb_cap10_bf_set, _ = allocate_cluster_cap(
            v3["order_sbb"], v3_bb, TOP_K, MIN_DYNAMIC_CAP, radius=CLUSTER_RADIUS_A, backfill=True
        )

        # Plan 03 / E2b: L12-15 within-cluster soft-displacement rerank + offline hard-filter diagnostic
        is_l12_15 = pdb in L12_15_TARGETS
        softdisp_meta: dict[int, dict] = {}
        if is_l12_15:
            v3_sd_sel, v3_sd_fixed_cids, softdisp_meta, e2b_diag = rerank_within_clusters_softdisp(
                pdb,
                v3["order_sbb"],
                v3_l1_sbb_lbl,
                v3_sbb_cap10_sel,
                v3_sbb_cap10_lbl,
                v3["sbb_soft_map"],
                v3["donor_disp_map"],
            )
            e2b_diagnostics_by_pdb[pdb] = e2b_diag
        else:
            v3_sd_sel, v3_sd_fixed_cids = [], []

        arm_specs = {
            "direct_first100": ("direct", d_sel_first100, d_f100_lbl, set(), None, True),
            "direct_epcov_global": ("direct", d_ep_glob_sel, d_ep_glob_lbl, set(), None, True),
            "direct_epcov_cap": ("direct", d_ep_cap_sel, d_ep_cap_lbl, d_ep_cap_bf_set, m_t_epcov_shared, True),
            "direct_epcov_cap10_self": ("direct", d_ep_cap10_sel, d_ep_cap10_lbl, d_ep_cap10_bf_set, MIN_DYNAMIC_CAP, True),
            "v3_sbb_global": ("v3", v3_sbb_glob_sel, v3_sbb_glob_lbl, set(), None, True),
            "v3_epcov_global": ("v3", v3_ep_glob_sel, v3_ep_glob_lbl, set(), None, True),
            "v3_epcov_cap": ("v3", v3_ep_cap_sel, v3_ep_cap_lbl, v3_ep_cap_bf_set, m_t_epcov_shared, True),
            "v3_epcov_cap10_self": ("v3", v3_ep_cap10_sel, v3_ep_cap10_lbl, v3_ep_cap10_bf_set, MIN_DYNAMIC_CAP, True),
            "v3_sbb_cap": ("v3", v3_sbb_cap_sel, v3_sbb_cap_lbl, v3_sbb_cap_bf_set, m_t_sbb_shared, True),
            "v3_sbb_cap10_self": ("v3", v3_sbb_cap10_sel, v3_sbb_cap10_lbl, v3_sbb_cap10_bf_set, MIN_DYNAMIC_CAP, True),
            "v3_sbb_quota80": ("v3", v3_sbb_q80_sel, v3_sbb_q80_lbl, v3_sbb_q80_bf_set, None, True),
            "v3_sbb_cap10_softdisp": ("v3", v3_sd_sel, v3_sd_fixed_cids, set(), MIN_DYNAMIC_CAP, is_l12_15),
        }

        arm_stats: dict[str, dict] = {}
        for arm, (source_kind, sel_ids, sel_lbls, bf_set, cap_used, applicable) in arm_specs.items():
            if not applicable:
                arm_stats[arm] = {
                    "applicable": False,
                    "selected": 0,
                    "fill_rate": None,
                    "n_clusters_2p5A": 0,
                    "top1_cluster_share": None,
                    "top3_cluster_share": None,
                    "effective_clusters_shannon": None,
                    "n_backfilled": 0,
                    "cap_used": None,
                    "n_from_e0_topup": 0,
                    "sequences": [],
                }
                continue

            st = cluster_stats(sel_lbls)
            arm_rows = []
            for rank, (cand_idx, cid) in enumerate(zip(sel_ids, sel_lbls, strict=True), start=1):
                if source_kind == "direct":
                    seq = d_seq_by_idx[cand_idx]
                    c5_v = d_c5_map[cand_idx]
                    cb8_v = d_cb8_map[cand_idx]
                    sbb_v = None
                    donor_disp_v = None
                    softdisp_v = None
                    bb_path = str(direct_bb_path)
                    source_wave = merged_rows[cand_idx]["source_wave"]
                    native_rmsd = merged_rows[cand_idx]["native_bbRMSD_A"]
                    owners = None
                else:
                    seq = v3["rep_seq_by_idx"][cand_idx]
                    c5_v = v3["c5_map"][cand_idx]
                    cb8_v = v3["cb8_map"][cand_idx]
                    sbb_v = v3["sbb_soft_map"][cand_idx]
                    donor_disp_v = v3["donor_disp_map"].get(cand_idx)
                    softdisp_v = softdisp_meta[cand_idx]["softdisp_score"] if arm == "v3_sbb_cap10_softdisp" else None
                    bb_path = v3["backbones_path"]
                    source_wave = f"v3_frozen_{stage}"
                    native_rmsd = None
                    owners = v3["owners_by_idx"].get(cand_idx)

                entry = {
                    "entry_id": f"{arm}__{pdb}__r{rank:03d}",
                    "arm": arm,
                    "source_family": source_kind,
                    "pdb": pdb,
                    "task_id": task["task_id"],
                    "stage": stage,
                    "target_length": target_length,
                    "length_bucket": bucket,
                    "rank": rank,
                    "cand_idx": int(cand_idx),
                    "sequence": seq,
                    "full_070": True,
                    "C5": float(c5_v),
                    "Cbeta8": float(cb8_v),
                    "sbb_soft_score": sbb_v,
                    "donor_max_disp_A": donor_disp_v,
                    "softdisp_score": softdisp_v,
                    "preselect_cluster_id": int(cid),
                    "backfilled": cand_idx in bf_set,
                    "cap_used": cap_used,
                    "source_wave": source_wave,
                    "design_native_bbRMSD_A": native_rmsd,
                    "backbones_path": bb_path,
                    "owners": owners,
                }
                arm_rows.append(entry)
                all_selection_entries.append(entry)
                union_seqs_by_pdb[pdb].add(seq)
                if arm not in seq_arms_by_key[(pdb, seq)]:
                    seq_arms_by_key[(pdb, seq)].append(arm)

            # Write clean per-arm CSV for inspection
            arm_csv_fields = [
                "entry_id", "arm", "pdb", "rank", "cand_idx", "sequence", "full_070",
                "C5", "Cbeta8", "sbb_soft_score", "donor_max_disp_A", "softdisp_score",
                "preselect_cluster_id", "backfilled", "cap_used", "source_wave",
            ]
            write_csv_atomic(out_dir / "selections" / arm / f"{pdb}.csv", arm_rows, arm_csv_fields)
            arm_stats[arm] = {
                "applicable": True,
                "selected": len(sel_ids),
                "fill_rate": float(len(sel_ids) / TOP_K),
                "n_clusters_2p5A": st["n_clusters_2p5A"],
                "top1_cluster_share": st["top1_cluster_share"],
                "top3_cluster_share": st["top3_cluster_share"],
                "effective_clusters_shannon": st["effective_clusters_shannon"],
                "n_backfilled": len(bf_set),
                "cap_used": cap_used,
                "n_from_e0_topup": sum(1 for r in arm_rows if r["source_wave"] == "e0_topup"),
                "sequences": [r["sequence"] for r in arm_rows],
            }

        per_target_summary.append({
            "pdb": pdb,
            "task_id": task["task_id"],
            "stage": stage,
            "target_length": target_length,
            "length_bucket": bucket,
            "H_t": h_t,
            "attempt_budget_100H": total_100h,
            "direct_1k_valid": n_hist_valid,
            "direct_1k_unique": n_hist_unique,
            "direct_100h_valid": n_direct_valid,
            "direct_100h_unique": n_direct_unique,
            "direct_100h_l1_clusters_gen": cluster_stats(d_l1_gen_lbl)["n_clusters_2p5A"],
            "direct_100h_l1_clusters_epcov": cluster_stats(d_l1_epcov_lbl)["n_clusters_2p5A"],
            "direct_100h_l1_top1_share_epcov": cluster_stats(d_l1_epcov_lbl)["top1_cluster_share"],
            "direct_100h_strict_070_failures": 0,
            "v3_logical_records": v3["n_logical_records"],
            "v3_unique": len(v3["indices_disc"]),
            "v3_l1_clusters_sbb": cluster_stats(v3_l1_sbb_lbl)["n_clusters_2p5A"],
            "v3_l1_clusters_epcov": cluster_stats(v3_l1_epcov_lbl)["n_clusters_2p5A"],
            "v3_l1_top1_share_sbb": cluster_stats(v3_l1_sbb_lbl)["top1_cluster_share"],
            "v3_strict_070_failures": 0,
            "receptor_frame_max_diff_A": frame_max_diff,
            "declared_epitope_residues": len(epitope_ids),
            "m_t_epcov_shared": int(m_t_epcov_shared),
            "m_t_sbb_shared": int(m_t_sbb_shared),
            "m_t_direct_self": int(m_t_direct_self),
            "m_t_v3_epcov_self": int(m_t_v3_epcov_self),
            "m_t_v3_sbb_self": int(m_t_v3_sbb_self),
            "arms": arm_stats,
        })

    # 7. Deduplicate exact union of unique (pdb, sequence) and verify ALL read-only AF3 caches in parallel!
    total_union_pairs = sum(len(s) for s in union_seqs_by_pdb.values())
    own_cache_root = paths.prediction_cache(out_dir)
    own_work_dir = out_dir / "_work_af3"
    cache_chunks: list[tuple[str, list[str], str | None, str | None, list[str]]] = []
    cache_chunk_size = 20
    ro_strs = [str(p) for p in READONLY_AF3_CACHE_ROOTS]
    for pdb in targets:
        seqs = sorted(union_seqs_by_pdb[pdb])
        for start in range(0, len(seqs), cache_chunk_size):
            cache_chunks.append((
                pdb,
                seqs[start : start + cache_chunk_size],
                str(own_cache_root),
                str(own_work_dir),
                ro_strs,
            ))

    print(
        f"[step1] verifying AF3 cache coverage for {total_union_pairs} unique (pdb, sequence) pairs "
        f"across {len(READONLY_AF3_CACHE_ROOTS)} read-only cache roots...",
        flush=True,
    )
    t_cache = time.monotonic()
    cache_index: dict[str, dict[str, dict]] = {p: {} for p in targets}
    cache_root_hits: Counter[str] = Counter()
    rejected_cache_records: list[dict] = []
    if cache_chunks:
        with ProcessPoolExecutor(max_workers=min(workers, len(cache_chunks))) as pool:
            for chunk_res in pool.map(_worker_verify_cache_chunk, cache_chunks):
                for rec in chunk_res:
                    pdb, seq = rec["pdb"], rec["sequence"]
                    cache_index[pdb][seq] = {
                        "status": rec["status"],
                        "prediction_dir": rec["prediction_dir"],
                        "cache_root": rec["cache_root"],
                        "input_paths": rec["input_paths"],
                        "sample_count": rec["sample_count"],
                    }
                    if rec["status"] == "cached":
                        cache_root_hits[rec["cache_root"]] += 1
                    elif rec.get("rejected"):
                        for rej in rec["rejected"]:
                            rejected_cache_records.append({"pdb": pdb, "sequence": seq, **rej})
    cache_wall_s = time.monotonic() - t_cache
    print(f"[step1] AF3 cache verification complete in {cache_wall_s:.2f}s", flush=True)

    # 8. Attach per-arm and per-target cache/missing counts + build af3_missing_manifest.json
    missing_manifest_items: list[dict] = []
    csv_rows: list[dict] = []
    for t_rec in per_target_summary:
        pdb = t_rec["pdb"]
        t_union = sorted(union_seqs_by_pdb[pdb])
        t_cached = sum(1 for seq in t_union if cache_index[pdb][seq]["status"] == "cached")
        t_missing = len(t_union) - t_cached
        t_rec["union_unique_sequences"] = len(t_union)
        t_rec["union_af3_cached"] = t_cached
        t_rec["union_af3_missing"] = t_missing

        rec_len = int(dpep_manifest[pdb]["dpep_receptor_length"])
        target_json_path = str((DPEP_TARGET_JSON_DIR / f"{pdb}_target_data.json").resolve())
        for seq in t_union:
            if cache_index[pdb][seq]["status"] != "cached":
                bucket_len = max(128, rec_len + len(seq))
                missing_manifest_items.append({
                    "pdb": pdb,
                    "sequence": seq,
                    "target_length": len(seq),
                    "dpep_receptor_length": rec_len,
                    "token_bucket": bucket_len,
                    "token_squared_cost": bucket_len * bucket_len,
                    "arms": sorted(seq_arms_by_key[(pdb, seq)]),
                    "target_json": target_json_path,
                })

        flat_row: dict[str, Any] = {
            "pdb": pdb,
            "stage": t_rec["stage"],
            "target_length": t_rec["target_length"],
            "length_bucket": t_rec["length_bucket"],
            "H_t": t_rec["H_t"],
            "attempt_budget_100H": t_rec["attempt_budget_100H"],
            "direct_1k_unique": t_rec["direct_1k_unique"],
            "direct_100h_valid": t_rec["direct_100h_valid"],
            "direct_100h_unique": t_rec["direct_100h_unique"],
            "direct_100h_l1_clusters_epcov": t_rec["direct_100h_l1_clusters_epcov"],
            "direct_100h_strict_070_failures": t_rec["direct_100h_strict_070_failures"],
            "v3_unique": t_rec["v3_unique"],
            "v3_l1_clusters_sbb": t_rec["v3_l1_clusters_sbb"],
            "v3_l1_clusters_epcov": t_rec["v3_l1_clusters_epcov"],
            "v3_strict_070_failures": t_rec["v3_strict_070_failures"],
            "m_t_epcov_shared": t_rec["m_t_epcov_shared"],
            "m_t_sbb_shared": t_rec["m_t_sbb_shared"],
            "union_unique_sequences": t_rec["union_unique_sequences"],
            "union_af3_cached": t_rec["union_af3_cached"],
            "union_af3_missing": t_rec["union_af3_missing"],
        }

        for arm in ALL_ARMS:
            a = t_rec["arms"][arm]
            seqs = a.pop("sequences")
            if not a.get("applicable", True):
                a["af3_cached"] = 0
                a["af3_missing"] = 0
                flat_row[f"{arm}__sel"] = ""
                flat_row[f"{arm}__clust"] = ""
                flat_row[f"{arm}__top1"] = ""
                flat_row[f"{arm}__cached"] = ""
                flat_row[f"{arm}__missing"] = ""
                continue
            cached_n = sum(1 for s in seqs if cache_index[pdb][s]["status"] == "cached")
            missing_n = len(seqs) - cached_n
            a["af3_cached"] = cached_n
            a["af3_missing"] = missing_n
            # Historical anchors MUST be 100% cached!
            if arm in ("direct_first100", "v3_sbb_global") and missing_n != 0:
                raise AssertionError(
                    f"{pdb}/{arm}: historical anchor should have 0 missing AF3 predictions, got {missing_n}"
                )
            flat_row[f"{arm}__sel"] = a["selected"]
            flat_row[f"{arm}__clust"] = a["n_clusters_2p5A"]
            flat_row[f"{arm}__top1"] = round(a["top1_cluster_share"], 4)
            flat_row[f"{arm}__cached"] = cached_n
            flat_row[f"{arm}__missing"] = missing_n
            if arm == "v3_sbb_cap10_softdisp" and pdb in e2b_diagnostics_by_pdb:
                e2b_diagnostics_by_pdb[pdb]["v3_sbb_cap10_softdisp_rerank"]["af3_cached"] = cached_n
                e2b_diagnostics_by_pdb[pdb]["v3_sbb_cap10_softdisp_rerank"]["af3_missing"] = missing_n
                # Also compute incremental AF3 pairs unique to softdisp vs v3_sbb_cap10_self
                cap10_seqs = {
                    e["sequence"] for e in all_selection_entries
                    if e["pdb"] == pdb and e["arm"] == "v3_sbb_cap10_self"
                }
                extra_missing = sum(
                    1 for s in seqs
                    if s not in cap10_seqs and cache_index[pdb][s]["status"] != "cached"
                )
                e2b_diagnostics_by_pdb[pdb]["v3_sbb_cap10_softdisp_rerank"]["extra_af3_missing_vs_cap10_self"] = extra_missing

        csv_rows.append(flat_row)

    # Sort missing manifest deterministically by descending cost then (pdb, sequence)
    missing_manifest_items.sort(key=lambda x: (-x["token_squared_cost"], x["pdb"], x["sequence"]))

    # Bucket aggregates
    bucket_defs = [
        ("L6-11", lambda r: r["target_length"] <= 11),
        ("L6-9", lambda r: r["target_length"] <= 9),
        ("L10-11", lambda r: 10 <= r["target_length"] <= 11),
        ("L12-15", lambda r: 12 <= r["target_length"] <= 15),
        ("L16-20", lambda r: r["target_length"] >= 16),
        ("L<=15", lambda r: r["target_length"] <= 15),
        ("All", lambda r: True),
    ]
    bucket_aggregates: dict[str, dict] = {}
    for bname, pred in bucket_defs:
        grp = [r for r in per_target_summary if pred(r)]
        if not grp:
            continue
        arms_agg = {}
        for arm in ALL_ARMS:
            app_grp = [r for r in grp if r["arms"][arm].get("applicable", True)]
            if not app_grp:
                arms_agg[arm] = {
                    "n_applicable_targets": 0,
                    "selected_total": 0,
                    "clusters_total": 0,
                    "mean_top1_share": None,
                    "af3_cached_total": 0,
                    "af3_missing_total": 0,
                    "from_e0_topup_total": 0,
                }
            else:
                arms_agg[arm] = {
                    "n_applicable_targets": len(app_grp),
                    "selected_total": sum(r["arms"][arm]["selected"] for r in app_grp),
                    "clusters_total": sum(r["arms"][arm]["n_clusters_2p5A"] for r in app_grp),
                    "mean_top1_share": float(np.mean([r["arms"][arm]["top1_cluster_share"] for r in app_grp])),
                    "af3_cached_total": sum(r["arms"][arm]["af3_cached"] for r in app_grp),
                    "af3_missing_total": sum(r["arms"][arm]["af3_missing"] for r in app_grp),
                    "from_e0_topup_total": sum(r["arms"][arm]["n_from_e0_topup"] for r in app_grp),
                }
        bucket_aggregates[bname] = {
            "n_targets": len(grp),
            "attempt_budget_100H_total": sum(r["attempt_budget_100H"] for r in grp),
            "direct_1k_unique_total": sum(r["direct_1k_unique"] for r in grp),
            "direct_100h_unique_total": sum(r["direct_100h_unique"] for r in grp),
            "direct_100h_l1_clusters_epcov_total": sum(r["direct_100h_l1_clusters_epcov"] for r in grp),
            "v3_unique_total": sum(r["v3_unique"] for r in grp),
            "v3_l1_clusters_sbb_total": sum(r["v3_l1_clusters_sbb"] for r in grp),
            "v3_l1_clusters_epcov_total": sum(r["v3_l1_clusters_epcov"] for r in grp),
            "union_unique_sequences_total": sum(r["union_unique_sequences"] for r in grp),
            "union_af3_cached_total": sum(r["union_af3_cached"] for r in grp),
            "union_af3_missing_total": sum(r["union_af3_missing"] for r in grp),
            "arms": arms_agg,
        }

    total_wall_s = time.monotonic() - t0
    disk_bytes = sum(p.stat().st_size for p in out_dir.rglob("*") if p.is_file())

    summary_payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "dry_run": bool(args.dry_run),
        "out_dir": str(out_dir),
        "targets": targets,
        "n_targets": len(targets),
        "arms": list(ALL_ARMS),
        "selection_protocol": {
            "epitope_coverage_tie_break": "(-C5, earliest_key/cand_idx, cand_idx) [exact v3.1 selection.py label-free]",
            "cluster_radius_A": CLUSTER_RADIUS_A,
            "top_k": TOP_K,
            "min_dynamic_cap": MIN_DYNAMIC_CAP,
            "direct_first100_scope": "historical cand_idx < 1000 (Readout 1 locked anchor)",
            "direct_100h_scope": "exact 0 .. 100*H_t - 1 merged stream",
            "strict_vdw_fraction": 0.70,
        },
        "runtime_seconds": {
            "total": round(total_wall_s, 3),
            "direct_topup_audit": round(audit_wall_s, 3),
            "af3_cache_verification": round(cache_wall_s, 3),
        },
        "totals": {
            "total_100H_attempts": sum(r["attempt_budget_100H"] for r in per_target_summary),
            "total_new_e0_files_audited": total_new_files,
            "strict_070_audit_failures": 0,
            "union_unique_pairs": total_union_pairs,
            "union_af3_cached": sum(r["union_af3_cached"] for r in per_target_summary),
            "union_af3_missing": len(missing_manifest_items),
            "cache_hit_rate": float(sum(r["union_af3_cached"] for r in per_target_summary) / total_union_pairs) if total_union_pairs else 1.0,
            "cache_hits_by_root": dict(cache_root_hits.most_common()),
            "rejected_cache_entries_count": len(rejected_cache_records),
        },
        "bucket_aggregates": bucket_aggregates,
        "per_target": per_target_summary,
        "disk_footprint_MiB": round(disk_bytes / (1024 * 1024), 2),
    }

    missing_manifest = {
        "generated_utc": summary_payload["generated_utc"],
        "dry_run": bool(args.dry_run),
        "targets": targets,
        "total_union_pairs": total_union_pairs,
        "total_cached_pairs": summary_payload["totals"]["union_af3_cached"],
        "total_missing_pairs": len(missing_manifest_items),
        "by_target": {
            pdb: sorted(item["sequence"] for item in missing_manifest_items if item["pdb"] == pdb)
            for pdb in targets
        },
        "items": missing_manifest_items,
    }

    # Write Plan 03 / E2b offline displacement diagnostic CSV + JSON for all evaluated L12-15 targets
    e2b_diag_payload = None
    if e2b_diagnostics_by_pdb:
        e2b_ordered = [e2b_diagnostics_by_pdb[p] for p in L12_15_TARGETS if p in e2b_diagnostics_by_pdb]
        e2b_csv_rows = []
        for d in e2b_ordered:
            l1 = d["l1_pool"]
            b = d["v3_sbb_cap10_self_baseline"]
            sd = d["v3_sbb_cap10_softdisp_rerank"]
            e2b_csv_rows.append({
                "pdb": d["pdb"],
                "l1_unique": l1["n_total"],
                "l1_missing_d": l1["n_missing_d"],
                "l1_d_lt_049": l1["n_d_lt_049"],
                "l1_d_ge_040": l1["n_d_ge_040"],
                "l1_d_ge_049": l1["n_d_ge_049"],
                "l1_frac_ge_049": round(l1["frac_d_ge_049_of_known"], 4) if l1["frac_d_ge_049_of_known"] is not None else "",
                "l1_d_median_A": round(l1["d_median_A"], 4) if l1["d_median_A"] is not None else "",
                "l1_clusters_total": l1["n_clusters_total"],
                "l1_clusters_wiped_hard_049": l1["n_clusters_wiped_by_hard_049"],
                "l1_clusters_surviving_hard_049": l1["n_clusters_surviving_hard_049"],
                "l1_top100_slots_before": l1["top100_slots_before"],
                "l1_top100_slots_surviving_hard_049": l1["top100_slots_surviving_hard_049"],
                "l1_top100_slots_lost_hard_049": l1["top100_slots_lost_hard_049"],
                "cap10_selected": b["n_total"],
                "cap10_active_clusters": b["n_active_clusters"],
                "cap10_missing_d": b["n_missing_d"],
                "cap10_d_lt_049": b["n_d_lt_049"],
                "cap10_d_ge_049": b["n_d_ge_049"],
                "cap10_clusters_wiped_in_selected_hard_049": b["clusters_100pct_ge_049_in_selected"],
                "cap10_clusters_wiped_in_full_l1_hard_049": b["clusters_wiped_by_hard_049_in_full_l1"],
                "cap10_fixed_slots_unfillable_hard_049": b["fixed_cluster_slots_unfillable_hard_049"],
                "softdisp_selected": sd["n_total"],
                "softdisp_slots_changed": sd["slots_changed_vs_cap10_self"],
                "softdisp_d_lt_049": sd["n_d_lt_049"],
                "softdisp_d_ge_049": sd["n_d_ge_049"],
                "softdisp_gain_lt_049": sd["gain_d_lt_049_slots_vs_cap10_self"],
                "softdisp_d_mean_A": round(sd["d_mean_A"], 4) if sd["d_mean_A"] is not None else "",
                "cap10_d_mean_A": round(b["d_mean_A"], 4) if b["d_mean_A"] is not None else "",
                "softdisp_af3_missing": sd.get("af3_missing", ""),
                "softdisp_extra_af3_missing_vs_cap10": sd.get("extra_af3_missing_vs_cap10_self", ""),
            })
        e2b_agg = {
            "n_targets": len(e2b_ordered),
            "targets": [d["pdb"] for d in e2b_ordered],
            "l1_unique_total": sum(d["l1_pool"]["n_total"] for d in e2b_ordered),
            "l1_missing_d_total": sum(d["l1_pool"]["n_missing_d"] for d in e2b_ordered),
            "l1_d_lt_049_total": sum(d["l1_pool"]["n_d_lt_049"] for d in e2b_ordered),
            "l1_d_ge_049_total": sum(d["l1_pool"]["n_d_ge_049"] for d in e2b_ordered),
            "l1_clusters_total": sum(d["l1_pool"]["n_clusters_total"] for d in e2b_ordered),
            "l1_clusters_wiped_hard_049_total": sum(d["l1_pool"]["n_clusters_wiped_by_hard_049"] for d in e2b_ordered),
            "l1_top100_slots_before_total": sum(d["l1_pool"]["top100_slots_before"] for d in e2b_ordered),
            "l1_top100_slots_lost_hard_049_total": sum(d["l1_pool"]["top100_slots_lost_hard_049"] for d in e2b_ordered),
            "cap10_selected_total": sum(d["v3_sbb_cap10_self_baseline"]["n_total"] for d in e2b_ordered),
            "cap10_active_clusters_total": sum(d["v3_sbb_cap10_self_baseline"]["n_active_clusters"] for d in e2b_ordered),
            "cap10_clusters_wiped_in_full_l1_hard_049_total": sum(d["v3_sbb_cap10_self_baseline"]["clusters_wiped_by_hard_049_in_full_l1"] for d in e2b_ordered),
            "cap10_fixed_slots_unfillable_hard_049_total": sum(d["v3_sbb_cap10_self_baseline"]["fixed_cluster_slots_unfillable_hard_049"] for d in e2b_ordered),
            "cap10_d_ge_049_total": sum(d["v3_sbb_cap10_self_baseline"]["n_d_ge_049"] for d in e2b_ordered),
            "softdisp_slots_changed_total": sum(d["v3_sbb_cap10_softdisp_rerank"]["slots_changed_vs_cap10_self"] for d in e2b_ordered),
            "softdisp_d_lt_049_total": sum(d["v3_sbb_cap10_softdisp_rerank"]["n_d_lt_049"] for d in e2b_ordered),
            "softdisp_gain_lt_049_total": sum(d["v3_sbb_cap10_softdisp_rerank"]["gain_d_lt_049_slots_vs_cap10_self"] for d in e2b_ordered),
            "softdisp_extra_af3_missing_vs_cap10_total": sum(d["v3_sbb_cap10_softdisp_rerank"].get("extra_af3_missing_vs_cap10_self", 0) for d in e2b_ordered),
        }
        e2b_diag_payload = {
            "generated_utc": summary_payload["generated_utc"],
            "formula": f"r / (1.0 + (max(0.0, d - {SOFTDISP_THRESHOLD_A:.2f}) / {SOFTDISP_SCALE_A:.2f}) ** 2), r in (0, 1]",
            "hard_filter_cutoff_A": HARD_FILTER_DISP_A,
            "aggregate": e2b_agg,
            "per_target": e2b_ordered,
        }
        write_csv_atomic(out_dir / "e2b_l12_15_displacement_diagnostic.csv", e2b_csv_rows, list(e2b_csv_rows[0].keys()))
        write_json_atomic(out_dir / "e2b_l12_15_displacement_diagnostic.json", e2b_diag_payload)
        summary_payload["e2b_l12_15_diagnostic_aggregate"] = e2b_agg

    # Write all Checkpoint 1 deliverables atomically
    write_csv_atomic(out_dir / "checkpoint1_summary.csv", csv_rows, list(csv_rows[0].keys()))
    write_json_atomic(out_dir / "checkpoint1_summary.json", summary_payload)
    write_json_atomic(out_dir / "af3_cache_index.json", {
        "generated_utc": summary_payload["generated_utc"],
        "readonly_cache_roots": [str(p) for p in READONLY_AF3_CACHE_ROOTS],
        "own_cache_root": str(own_cache_root),
        "targets": cache_index,
        "rejected": rejected_cache_records,
    })
    write_json_atomic(out_dir / "af3_missing_manifest.json", missing_manifest)
    write_json_gz_atomic(out_dir / "selections_manifest.json.gz", {
        "generated_utc": summary_payload["generated_utc"],
        "targets": targets,
        "arms": list(ALL_ARMS),
        "entries": all_selection_entries,
    })

    # Recompute final disk footprint after writing manifests
    final_disk_mib = round(sum(p.stat().st_size for p in out_dir.rglob("*") if p.is_file()) / (1024 * 1024), 2)
    summary_payload["disk_footprint_MiB"] = final_disk_mib
    write_json_atomic(out_dir / "checkpoint1_summary.json", summary_payload)

    # Print crisp Checkpoint 1 console report
    print("\n=== CHECKPOINT 1 SUMMARY ===", flush=True)
    print(
        f"Targets: {len(targets)} | Arms: {len(ALL_ARMS)} | Total 100*H_t attempts: {summary_payload['totals']['total_100H_attempts']} "
        f"(+{total_new_files} E0 audited) | Strict 0.70 failures: 0 | Disk: {final_disk_mib:.2f} MiB | Wall: {total_wall_s:.2f}s",
        flush=True,
    )
    print(
        f"AF3 Union: {total_union_pairs} unique pairs | Cached: {summary_payload['totals']['union_af3_cached']} "
        f"({100.0 * summary_payload['totals']['cache_hit_rate']:.1f}%) | Missing: {len(missing_manifest_items)}",
        flush=True,
    )
    print("Cache hits by root:", json.dumps(dict(cache_root_hits.most_common())), flush=True)
    print(
        f"{'PDB':<5} {'L':>2} {'100H':>5} {'D_U':>5} {'D_C':>3} {'V_U':>5} {'V_C':>3} {'m_ep':>4} "
        f"{'Union':>5} {'Hit':>4} {'Miss':>4} | "
        f"{'D_c10':>6} {'V_ep10':>6} {'V_sb10':>6} {'V_q80':>6} {'V_sd10':>6}",
        flush=True,
    )
    for r in per_target_summary:
        a = r["arms"]
        sd_str = (
            f"{a['v3_sbb_cap10_softdisp']['n_clusters_2p5A']:>2}/{a['v3_sbb_cap10_softdisp']['af3_missing']:<3}"
            if a["v3_sbb_cap10_softdisp"].get("applicable", False)
            else "  N/A "
        )
        print(
            f"{r['pdb']:<5} {r['target_length']:>2} {r['attempt_budget_100H']:>5} "
            f"{r['direct_100h_unique']:>5} {r['direct_100h_l1_clusters_epcov']:>3} "
            f"{r['v3_unique']:>5} {r['v3_l1_clusters_epcov']:>3} "
            f"{r['m_t_epcov_shared']:>4} "
            f"{r['union_unique_sequences']:>5} {r['union_af3_cached']:>4} {r['union_af3_missing']:>4} | "
            f"{a['direct_epcov_cap10_self']['n_clusters_2p5A']:>2}/{a['direct_epcov_cap10_self']['af3_missing']:<3} "
            f"{a['v3_epcov_cap10_self']['n_clusters_2p5A']:>2}/{a['v3_epcov_cap10_self']['af3_missing']:<3} "
            f"{a['v3_sbb_cap10_self']['n_clusters_2p5A']:>2}/{a['v3_sbb_cap10_self']['af3_missing']:<3} "
            f"{a['v3_sbb_quota80']['n_clusters_2p5A']:>2}/{a['v3_sbb_quota80']['af3_missing']:<3} "
            f"{sd_str}",
            flush=True,
        )
    if e2b_diag_payload:
        print("\n=== E2b L12-15 DISPLACEMENT DIAGNOSTIC (hard filter d >= 0.49 A vs softdisp rerank) ===", flush=True)
        for d in e2b_diag_payload["per_target"]:
            l1, b, sd = d["l1_pool"], d["v3_sbb_cap10_self_baseline"], d["v3_sbb_cap10_softdisp_rerank"]
            print(
                f"  {d['pdb']}: L1 U={l1['n_total']} (miss_d={l1['n_missing_d']}, d>=0.49: {l1['n_d_ge_049']}/{l1['n_known_d']}, "
                f"L1_clust_wiped={l1['n_clusters_wiped_by_hard_049']}/{l1['n_clusters_total']}, "
                f"L1_slots_lost={l1['top100_slots_lost_hard_049']}/{l1['top100_slots_before']}) | "
                f"cap10 active_clust={b['n_active_clusters']} (wiped_in_L1={b['clusters_wiped_by_hard_049_in_full_l1']}, "
                f"fixed_slots_unfillable={b['fixed_cluster_slots_unfillable_hard_049']}/{b['n_total']}, "
                f"cap10 d<0.49={b['n_d_lt_049']}) -> "
                f"softdisp changed={sd['slots_changed_vs_cap10_self']}, d<0.49={sd['n_d_lt_049']} "
                f"(+{sd['gain_d_lt_049_slots_vs_cap10_self']}), mean_d={b['d_mean_A']:.4f}->{sd['d_mean_A']:.4f} A, "
                f"extra_AF3_miss={sd.get('extra_af3_missing_vs_cap10_self', 0)}",
                flush=True,
            )
    print(f"\nWritten outputs to: {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
