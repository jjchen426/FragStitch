#!/usr/bin/env python3
"""Plan 00 (E0) + Plan 01 (E2) Step 2: 8-GPU Persistent-Worker AF3 Dispatcher
and Full Checkpoint-2 Unified-Frame Evaluator.

Runs ONLY the missing unique `(pdb, sequence)` pairs from `af3_missing_manifest.json`
using V3's persistent `--worker` protocol (`fragment_stitch_v3.evaluate.predictors.af3`),
storing compressed predictions strictly inside `e0_e2_equal_budget_eval/af3_cache/`
(NEVER mutating any historical read-only cache!).

Supports:
  --dry-run        ZERO GPU usage! Validates inputs, prints exact 8-GPU shard schedule,
                   and runs cache-only evaluation parity check on all cached arms.
  --evaluate-only  ZERO GPU usage! Re-verifies caches + `af3_cache/` and generates
                   Checkpoint-2 tables & REPORT.md.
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
import time
from typing import Any

# Keep host process BLAS/OMP single-threaded for clean multiprocessing & worker dispatch.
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

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

REPO = paths.REPO
V3_SRC = paths.ENGINE / 'src'
if str(V3_SRC) not in sys.path:
    sys.path.insert(0, str(V3_SRC))

import step1_audit_and_select as s1  # noqa: E402
from fragment_stitch_v3.common import read_json  # noqa: E402
from fragment_stitch_v3.evaluate.metrics import (  # noqa: E402
    OUTCOMES,
    _align_to_reference,
    _model_backbones,
    _reference,
    classify_outcome,
    classify_wrong_pose_mechanism,
    compute_sequence_features,
    decompose_pose_geometry,
    hit_clusters,
    select_primary,
)
from fragment_stitch_v3.evaluate.predictors import af3 as v3_af3  # noqa: E402
from fragment_stitch_v3.prepare.structures import resolve_epitope  # noqa: E402

AF3_PYTHON = str(Path.home() / 'miniforge3/envs/alphafold3/bin/python')
MACHINE_JSON = REPO / "configs/machine.json"
HIST_DIRECT_PER_TARGET = s1.HIST_DIRECT_RUN / "per_target_comparison.csv"
WAVEB_PER_TARGET = s1.V2_ABLATION / "wave_b_22_23_25_af3/results_wave_b/wave_b_per_target.csv"
PLAN27_PER_TARGET = paths.BLIND / 'results_plan27_stage2/wave_b_per_target.csv'

PAIRWISE_CONTRASTS: tuple[tuple[str, str, str], ...] = (
    ("v3_sbb_global", "direct_first100", "Readout 1: Historical Anchor (V3 S_BB_soft global vs Direct 1k first100)"),
    ("v3_epcov_global", "direct_epcov_global", "Readout 2: Common Global (V3 epcov global vs Direct 100H epcov global)"),
    ("v3_epcov_cap", "direct_epcov_cap", "Readout 3: Common Cluster-Cap Shared m_t (V3 epcov cap vs Direct 100H epcov cap)"),
    ("v3_epcov_cap10_self", "direct_epcov_cap10_self", "Readout 3b: Symmetric Self-Cap10 Common (V3 epcov cap10 vs Direct 100H epcov cap10)"),
    ("v3_sbb_cap", "direct_epcov_cap", "Plan 01 E2 Shared m_t (V3 S_BB_soft cap vs Direct 100H epcov cap)"),
    ("v3_sbb_cap10_self", "direct_epcov_cap10_self", "Plan 01 E2 Symmetric Cap10 (V3 S_BB_soft cap10 vs Direct 100H epcov cap10)"),
    ("v3_sbb_quota80", "direct_epcov_cap", "Plan 01 E2 Sensitivity (V3 S_BB_soft quota_80_20 vs Direct 100H epcov cap)"),
    ("v3_sbb_cap", "v3_sbb_global", "E2 Net Effect Shared m_t (V3 S_BB_soft cap vs V3 S_BB_soft global)"),
    ("v3_sbb_cap10_self", "v3_sbb_global", "E2 Net Effect Cap10 (V3 S_BB_soft cap10 vs V3 S_BB_soft global)"),
    ("v3_epcov_cap", "v3_epcov_global", "E2 Net Effect on Common Scorer Shared m_t (V3 epcov cap vs V3 epcov global)"),
    ("v3_epcov_cap10_self", "v3_epcov_global", "E2 Net Effect on Common Scorer Cap10 (V3 epcov cap10 vs V3 epcov global)"),
    ("direct_epcov_cap", "direct_epcov_global", "Cap Net Effect on Direct 100H Shared m_t (Direct epcov cap vs Direct epcov global)"),
    ("direct_epcov_cap10_self", "direct_epcov_global", "Cap10 Net Effect on Direct 100H (Direct epcov cap10 vs Direct epcov global)"),
    ("v3_sbb_cap10_softdisp", "v3_sbb_cap10_self", "Plan 03 E2b L12-15 Within-Cluster Soft-Displacement Rerank (softdisp vs cap10_self)"),
    ("v3_sbb_cap", "direct_first100", "Plan 01 E2 Shared m_t vs Historical Direct (V3 S_BB_soft cap vs Direct 1k first100)"),
    ("v3_sbb_cap10_self", "direct_first100", "Plan 01 E2 Cap10 vs Historical Direct (V3 S_BB_soft cap10 vs Direct 1k first100)"),
)

PARTITION_CONTRASTS: tuple[tuple[str, str, str], ...] = (
    ("v3_sbb_global", "direct_first100", "readout1_historical"),
    ("v3_epcov_global", "direct_epcov_global", "readout2_epcov_global"),
    ("v3_epcov_cap", "direct_epcov_cap", "readout3_epcov_cap_shared"),
    ("v3_epcov_cap10_self", "direct_epcov_cap10_self", "readout3b_epcov_cap10_self"),
    ("v3_sbb_cap", "direct_epcov_cap", "e2_sbb_cap_shared_vs_direct_epcov_cap"),
    ("v3_sbb_cap10_self", "direct_epcov_cap10_self", "e2_sbb_cap10_self_vs_direct_epcov_cap10"),
    ("v3_sbb_quota80", "direct_epcov_cap", "e2_quota80_vs_direct_epcov_cap"),
    ("v3_sbb_cap10_self", "direct_first100", "e2_sbb_cap10_self_vs_direct_first100"),
    ("v3_sbb_cap10_softdisp", "direct_epcov_cap10_self", "e2b_softdisp_vs_direct_epcov_cap10"),
)

# Process-local reference receptor cache for fast multi-process AF3 parsing
_REF_CACHE: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, set[int], list[tuple[int, int]]]] = {}


def load_machine_config(jax_cache_dir: Path) -> dict:
    raw = json.loads(MACHINE_JSON.read_text(encoding="utf-8"))
    af3_py = Path(AF3_PYTHON)
    if not af3_py.exists():
        af3_py = Path(raw["af3_python"])
    machine = {
        "af3_python": str(af3_py),
        "af3_root": str(Path(raw["af3_root"]).resolve()),
        "model_dir": str(Path(raw["model_dir"]).resolve()),
        "jax_cache_dir": str(jax_cache_dir.resolve()),
        "cpu_threads": 1,
        "min_bucket": 128,
    }
    for key in ("af3_python", "af3_root", "model_dir"):
        if not Path(machine[key]).exists():
            raise FileNotFoundError(f"Configured AF3 {key} does not exist: {machine[key]}")
    return machine


def assert_writable_paths_isolated(owned_paths: list[Path], readonly_roots: tuple[Path, ...]) -> None:
    """Strictly forbid any overlap or symlink pointing into read-only historical caches."""
    resolved_ro = [r.resolve() for r in readonly_roots if r.exists()]
    for path in owned_paths:
        rp = path.resolve()
        for ro in resolved_ro:
            if rp.is_relative_to(ro) or ro.is_relative_to(rp):
                raise ValueError(f"Writable path overlaps read-only cache: {path} vs {ro}")
        if path.is_symlink():
            raise ValueError(f"Writable path must not be a symlink: {path}")
        if path.exists() and path.is_dir():
            for child in path.rglob("*"):
                if child.is_symlink():
                    raise ValueError(f"Unexpected symlink inside owned writable tree: {child}")


def build_af3_shard_plan(
    pending_by_pdb: dict[str, list[str]],
    dpep_manifest: dict,
    gpus: list[int],
    min_bucket: int = 128,
) -> tuple[list[dict], dict[int, int]]:
    """Build exact V3 largest-cost-first shard schedule (max 8 sequences/shard)."""
    total = sum(len(v) for v in pending_by_pdb.values())
    if total == 0:
        return [], {g: 0 for g in gpus}
    shard_size = min(8, max(1, (total + len(gpus) - 1) // len(gpus)))
    plan = []
    for pdb, seqs in sorted(pending_by_pdb.items()):
        if not seqs:
            continue
        ordered = sorted(set(seqs), key=lambda x: (len(x), x))
        rec_len = int(dpep_manifest[pdb]["dpep_receptor_length"])
        for shard_idx, start in enumerate(range(0, len(ordered), shard_size)):
            chunk = ordered[start : start + shard_size]
            bucket = max(min_bucket, rec_len + max(len(s) for s in chunk))
            cost = len(chunk) * (bucket ** 2)
            plan.append({
                "pdb": pdb,
                "shard": shard_idx,
                "sequences": chunk,
                "count": len(chunk),
                "bucket": bucket,
                "token_squared_cost": cost,
            })
    plan.sort(key=lambda item: (-item["token_squared_cost"], item["pdb"], item["shard"]))
    loads = {g: 0 for g in gpus}
    for item in plan:
        gpu = min(loads, key=lambda g: (loads[g], g))
        item["estimated_gpu"] = gpu
        loads[gpu] += item["token_squared_cost"]
    return plan, loads


def run_missing_af3_on_gpus(
    out_dir: Path,
    pending_by_pdb: dict[str, list[str]],
    dpep_manifest: dict,
    gpus: list[int],
) -> dict:
    """Dispatch ONLY missing (pdb, sequence) pairs via V3 persistent AF3 workers."""
    af3_cache = paths.prediction_cache(out_dir)
    work_dir = out_dir / "_work_af3"
    jax_cache = work_dir / "jax_cache"
    assert_writable_paths_isolated([af3_cache, work_dir, jax_cache], s1.READONLY_AF3_CACHE_ROOTS)

    af3_cache.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    machine = load_machine_config(jax_cache)
    shard_plan, est_loads = build_af3_shard_plan(pending_by_pdb, dpep_manifest, gpus, min_bucket=machine["min_bucket"])
    if not shard_plan:
        return {
            "status": "no_missing_pairs",
            "dispatched_pairs": 0,
            "shards": [],
            "workers_started": 0,
            "wall_seconds": 0.0,
        }

    # Prepare immutable receptor assets once per target & durable input provenance JSONs
    worker_templates: dict[str, dict] = {}
    for pdb, seqs in sorted(pending_by_pdb.items()):
        if not seqs:
            continue
        template = v3_af3.expanded_input(s1.DPEP_TARGET_JSON_DIR / f"{pdb}_target_data.json")
        v3_af3._validate_receptor(template)
        template["sequences"][0]["protein"]["id"] = "A"
        receptors_dir = work_dir / "receptors" / pdb
        receptors_dir.mkdir(parents=True, exist_ok=True)
        w_tmpl = v3_af3._worker_template(template, receptors_dir)
        worker_templates[pdb] = w_tmpl

        for seq in sorted(set(seqs)):
            tag = "lin_" + seq.lower()
            dst = af3_cache / pdb / tag
            if dst.is_symlink() or not dst.resolve().is_relative_to(af3_cache.resolve()):
                raise ValueError(f"Invalid owned AF3 destination: {dst}")
            if dst.exists():
                # Preserve interrupted partial directory before retry
                prev = work_dir / "incomplete" / pdb / f"{tag}_{time.time_ns()}"
                prev.parent.mkdir(parents=True, exist_ok=True)
                dst.rename(prev)
            prep_path = paths.prepared_inputs(af3_cache, work_dir) / pdb / f"{tag}.json"
            v3_af3.write_json(prep_path, v3_af3.expected_input(w_tmpl, seq))

    jobs = [
        (item["pdb"], item["shard"], item["sequences"], worker_templates[item["pdb"]], af3_cache / item["pdb"])
        for item in shard_plan
    ]

    t0 = time.monotonic()
    shard_results = v3_af3._run_persistent_shards(
        jobs,
        gpus,
        work_dir,
        machine["cpu_threads"],
        machine=machine,
        min_bucket=machine["min_bucket"],
        record_tag=True,
    )
    wall_s = time.monotonic() - t0
    return {
        "status": "completed",
        "gpus": gpus,
        "dispatched_pairs": sum(item["count"] for item in shard_plan),
        "estimated_gpu_loads": est_loads,
        "workers_started": machine.get("workers_started", 0),
        "wall_seconds": round(wall_s, 2),
        "shards": shard_results,
    }


def _get_target_reference(pdb: str, matched_pairs: list[list[int]]):
    cached = _REF_CACHE.get(pdb)
    if cached is not None:
        return cached
    stage = "stage1" if pdb in s1.STAGE1_TARGETS else "stage2"
    search_dir = (s1.S1_SEARCH_ROOT if stage == "stage1" else s1.S2_SEARCH_ROOT) / pdb
    settings = json.loads((search_dir / "settings.json").read_text(encoding="utf-8"))
    rec_doc = read_json(paths.stored_path(settings["neutral_receptor"]))
    receptor = rec_doc["receptor"]
    ref_bb, rec_xyz, rec_ids = _reference(receptor)
    epi_ids = set(resolve_epitope(receptor, settings["epitope_hotspots"]))
    pairs = [(int(a), int(b)) for a, b in matched_pairs]
    val = (ref_bb, rec_xyz, rec_ids, epi_ids, pairs)
    _REF_CACHE[pdb] = val
    return val


def _worker_parse_af3_chunk(
    payload: tuple[str, list[list[int]], list[tuple[str, str]]],
) -> list[dict]:
    """Parse 15 AF3 models per unique (pdb, sequence), select primary, and align to receptor frame."""
    pdb, matched_pairs, items = payload
    ref_bb, _, _, _, pairs = _get_target_reference(pdb, matched_pairs)
    out = []
    for seq, pred_dir_str in items:
        pred_dir = Path(pred_dir_str)
        models = []
        for seed, sample in v3_af3.MODEL_GRID:
            sample_dir = pred_dir / f"seed-{seed}_sample-{sample}"
            cif_path, summary_path = v3_af3._sample_files(sample_dir)
            _, _, plddt = v3_af3.read_model_sample(cif_path, seq)
            conf = v3_af3.confidence(json.loads(v3_af3.read_text(summary_path)))
            models.append({
                "seed": seed,
                "sample": sample,
                "structure": str(cif_path.resolve()),
                "summary": str(summary_path.resolve()),
                "peptide_plddt": float(plddt),
                **conf,
            })
        primary = select_primary(models, grid=v3_af3.MODEL_GRID)
        rec_bb_pred, pep_bb_pred = _model_backbones(primary["structure"], seq)
        aligned_pep = _align_to_reference(rec_bb_pred, pep_bb_pred, ref_bb, pairs)
        out.append({
            "pdb": pdb,
            "sequence": seq,
            "prediction_dir": str(pred_dir.resolve()),
            "primary": primary,
            "aligned_pep_bb": aligned_pep,
        })
    return out


def greedy_cluster_arrays(bb_list: list[np.ndarray], radius: float = 2.5):
    r2 = float(radius) ** 2
    centers: list[np.ndarray] = []
    labels: list[int] = []
    for xyz in bb_list:
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
        labels.append(cid)
    return labels, centers


def min_rmsd_to_array(ref_bb: np.ndarray, pool_bb: np.ndarray) -> float:
    if len(pool_bb) == 0:
        return float("inf")
    d2 = np.mean(np.sum((pool_bb - ref_bb[None, ...]) ** 2, axis=-1), axis=(-1, -2))
    return float(np.sqrt(np.min(d2)))


def count_reps_covered(reps: list[np.ndarray], pool_bb: np.ndarray, radius: float = 2.5) -> int:
    if not reps or len(pool_bb) == 0:
        return 0
    return sum(min_rmsd_to_array(r, pool_bb) < radius for r in reps)


def partition_union_hits(
    stitch_hit_bb: list[np.ndarray],
    direct_hit_bb: list[np.ndarray],
    radius: float = 2.5,
) -> dict:
    """Exact unified receptor-frame Shared / Stitch-Only / Direct-Only AF3 hit-cluster partition."""
    n_st = len(stitch_hit_bb)
    n_di = len(direct_hit_bb)

    lbl_sf, _ = greedy_cluster_arrays(stitch_hit_bb + direct_hit_bb, radius)
    st_sf, di_sf = set(lbl_sf[:n_st]), set(lbl_sf[n_st:])
    union_sf = {
        "total": len(st_sf | di_sf),
        "shared": len(st_sf & di_sf),
        "stitch_only": len(st_sf - di_sf),
        "direct_only": len(di_sf - st_sf),
    }

    lbl_df, _ = greedy_cluster_arrays(direct_hit_bb + stitch_hit_bb, radius)
    di_df, st_df = set(lbl_df[:n_di]), set(lbl_df[n_di:])
    union_df = {
        "total": len(st_df | di_df),
        "shared": len(st_df & di_df),
        "stitch_only": len(st_df - di_df),
        "direct_only": len(di_df - st_df),
    }

    _, st_reps = greedy_cluster_arrays(stitch_hit_bb, radius)
    _, di_reps = greedy_cluster_arrays(direct_hit_bb, radius)
    st_arr = np.stack(stitch_hit_bb) if stitch_hit_bb else np.empty((0, 0, 4, 3))
    di_arr = np.stack(direct_hit_bb) if direct_hit_bb else np.empty((0, 0, 4, 3))
    st_match = count_reps_covered(st_reps, di_arr, radius)
    di_match = count_reps_covered(di_reps, st_arr, radius)
    return {
        "stitch_hit_clusters": len(st_reps),
        "direct_hit_clusters": len(di_reps),
        "union_stitch_first": union_sf,
        "union_direct_first": union_df,
        "stitch_reps_matched_to_direct_hits": st_match,
        "stitch_reps_only": len(st_reps) - st_match,
        "direct_reps_matched_to_stitch_hits": di_match,
        "direct_reps_only": len(di_reps) - di_match,
    }


def sign_flip_pvalue(delta: list[float]) -> float:
    """Exact two-sided paired sign-flip p-value (handles up to 23 targets exactly)."""
    vals = np.asarray([x for x in delta if abs(x) > 1e-12], dtype=float)
    n = len(vals)
    if n == 0:
        return 1.0
    observed = abs(float(vals.sum()))
    if n <= 23:
        extreme = 0
        total = 1 << n
        for start in range(0, total, 65536):
            ints = np.arange(start, min(start + 65536, total), dtype=np.uint64)
            signs = ((ints[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(float) * 2.0 - 1.0
            extreme += int(np.count_nonzero(np.abs(signs @ vals) >= observed - 1e-12))
        return float(extreme / total)
    rng = np.random.default_rng(42)
    signs = rng.choice([-1.0, 1.0], size=(100000, n))
    return float((np.count_nonzero(np.abs(signs @ vals) >= observed - 1e-12) + 1) / 100001)


def paired_bootstrap_ci(delta: list[float], draws: int = 10000, seed: int = 42) -> tuple[float, float]:
    vals = np.asarray(delta, dtype=float)
    if len(vals) == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(draws, len(vals)))
    means = vals[idx].mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return float(lo), float(hi)


def verify_historical_anchor_parity(per_target_arm_rows: list[dict]) -> dict:
    """Verify exact 0-discrepancy parity on Readout 1 historical anchors (`direct_first100`, `v3_sbb_global`)."""
    direct_ref = {}
    if HIST_DIRECT_PER_TARGET.is_file():
        with HIST_DIRECT_PER_TARGET.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["arm"] == "direct_first100":
                    direct_ref[r["pdb"].lower()] = r
    v3_ref = {}
    if WAVEB_PER_TARGET.is_file():
        with WAVEB_PER_TARGET.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["arm"] == "07_06_S0_base":
                    v3_ref[r["pdb"].lower()] = r
    if PLAN27_PER_TARGET.is_file():
        with PLAN27_PER_TARGET.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                v3_ref[r["pdb"].lower()] = r

    checked = 0
    mismatches = []
    for row in per_target_arm_rows:
        arm, pdb = row["arm"], row["pdb"]
        if row["incomplete_entries"] != 0:
            continue
        ref = direct_ref.get(pdb) if arm == "direct_first100" else (v3_ref.get(pdb) if arm == "v3_sbb_global" else None)
        if ref is None:
            continue
        checked += 1
        for field in ("hit_count", "high_count", "hit_clusters_2p5A"):
            got = int(row[field])
            exp = int(ref[field])
            if got != exp:
                mismatches.append({"arm": arm, "pdb": pdb, "field": field, "got": got, "expected": exp})
    return {"checked_arm_targets": checked, "mismatches": mismatches, "passed": len(mismatches) == 0}


def render_report(summary: dict, out_path: Path) -> None:
    """Render concise, publication-grade Checkpoint 2 REPORT.md with English table headers."""
    lines = [
        "# Plan 00 (E0) + Plan 01 (E2) Equal-Budget 100*H_t & Shared Cluster-Cap Checkpoint-2 Report",
        "",
        f"Generated: `{summary['generated_utc']}` | Mode: `{summary['mode']}` | Targets: `{summary['n_targets']}`",
        "",
        "## 1. Evaluation Protocol & Verification",
        "",
        "- **AF3 Grid**: 3 seeds `[42, 43, 44]` x 5 diffusion samples = 15 models per unique `(pdb, sequence)`.",
        "- **Primary Model Selection**: `min((-peptide_plddt, -iptm, min_pae, seed, sample))` (exact `fragment_stitch_v3/evaluate/metrics.py`).",
        "- **Exact Thresholds (verified from `metrics.py` & `af3_analysis.py`)**:",
        "  - `Hit`: `full_070 == True` AND `peptide_plddt > 70` AND `iptm > 0.70` AND `bb_rmsd_A < 2.5`.",
        "  - `High`: `Hit` AND `peptide_plddt > 85` AND `iptm > 0.85`.",
        "  - `Hit Clusters`: Greedy strict `< 2.5 A` receptor-frame N/CA/C/O design-backbone RMSD in rank order.",
        f"- **Historical Anchor Parity (`direct_first100` & `v3_sbb_global`)**: "
        f"`{'PASS' if summary['historical_parity']['passed'] else 'FAIL'}` "
        f"({summary['historical_parity']['checked_arm_targets']} target-arms checked, "
        f"{len(summary['historical_parity']['mismatches'])} mismatches).",
        "",
        f"## 2. Bucket Summary Across All {len(s1.ALL_ARMS)} Arms",
        "",
        "| Bucket (N) | Arm | App N | Slots | Complete | Hits | Hit@100 | High | High@100 | Hit Clusters (2.5A) | Wrong Pose |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for bname, bdata in summary["bucket_aggregates"].items():
        n_t = bdata["n_targets"]
        for arm in s1.ALL_ARMS:
            a = bdata["arms"][arm]
            if a["n_targets"] == 0:
                continue
            lines.append(
                f"| `{bname}` ({n_t}) | `{arm}` | {a['n_targets']} | {a['selected_slots']} | {a['complete_entries']} | "
                f"{a['hit_count']} | {100.0 * a['macro_hit_at_k']:.2f}% | "
                f"{a['high_count']} | {100.0 * a['macro_high_at_k']:.2f}% | "
                f"**{a['hit_clusters_total']}** | {a['wrong_pose_count']} |"
            )

    lines.extend([
        "",
        "## 3. Unified Receptor-Frame Hit-Cluster Partition (Shared / Stitch-Only / Direct-Only)",
        "",
        "| Bucket | Contrast | N | Stitch Clust | Direct Clust | Union SF (Sh/St/Di) | Union DF (Sh/St/Di) | Stitch Reps (Match/Only) | Direct Reps (Match/Only) |",
        "| :--- | :--- | ---: | ---: | ---: | :---: | :---: | :---: | :---: |",
    ])
    for bname, bdata in summary["bucket_aggregates"].items():
        for cname, pdata in bdata["partitions"].items():
            if pdata["n_targets"] == 0:
                continue
            sf = pdata["union_stitch_first"]
            df = pdata["union_direct_first"]
            lines.append(
                f"| `{bname}` | `{cname}` | {pdata['n_targets']} | {pdata['stitch_hit_clusters']} | {pdata['direct_hit_clusters']} | "
                f"{sf['shared']}/{sf['stitch_only']}/{sf['direct_only']} | "
                f"{df['shared']}/{df['stitch_only']}/{df['direct_only']} | "
                f"{pdata['stitch_reps_matched_to_direct_hits']}/{pdata['stitch_reps_only']} | "
                f"{pdata['direct_reps_matched_to_stitch_hits']}/{pdata['direct_reps_only']} |"
            )

    if summary.get("plan01_l6_11_gate"):
        g = summary["plan01_l6_11_gate"]
        lines.extend([
            "",
            "## 4. Plan 01 `L6-11` Short-Peptide Promotion Gate Audit",
            "",
            f"- Evaluated `L6-11` targets: `{g['n_targets']}` (complete={g['all_complete']})",
            f"- `direct_epcov_cap` (shared `m_t`) Hit Clusters: `{g['direct_epcov_cap_hit_clusters']}` | "
            f"`direct_epcov_cap10_self` (cap=10) Hit Clusters: `{g['direct_epcov_cap10_self_hit_clusters']}`",
            "",
            "| V3 Arm | Ref Direct Arm | Hit Clusters | >=54 Abs | >=90% E0 Direct | Delta Hit@100 vs v3_epcov_global | Delta High@100 vs Ref Direct | Gate Pass |",
            "| :--- | :--- | ---: | :---: | :---: | ---: | ---: | :---: |",
        ])
        for arm, rec in g["arms"].items():
            lines.append(
                f"| `{arm}` | `{rec['ref_direct_arm']}` | **{rec['hit_clusters']}** | `{rec['pass_abs_54']}` | "
                f"`{rec['pass_rel_90pct_e0']}` ({100.0 * rec['ratio_vs_e0_direct']:.1f}%) | "
                f"{100.0 * rec['delta_hit_at_k_vs_v3_epcov_global']:+.2f} pp | "
                f"{100.0 * rec['delta_high_at_k_vs_ref_direct']:+.2f} pp | **`{rec['gate_pass']}`** |"
            )

    short_labels = {
        "direct_first100": "D_f100",
        "direct_epcov_global": "D_epG",
        "direct_epcov_cap": "D_epC",
        "direct_epcov_cap10_self": "D_c10",
        "v3_sbb_global": "V3_sbG",
        "v3_epcov_global": "V3_epG",
        "v3_epcov_cap": "V3_epC",
        "v3_epcov_cap10_self": "V3_ep10",
        "v3_sbb_cap": "V3_sbC",
        "v3_sbb_cap10_self": "V3_sb10",
        "v3_sbb_quota80": "V3_q80",
        "v3_sbb_cap10_softdisp": "V3_sd10",
    }
    lines.extend([
        "",
        "## 5. Per-Target Breakdown (Hit / High / Hit-Clusters)",
        "",
        "| PDB | L | Bucket | " + " | ".join(short_labels[a] for a in s1.ALL_ARMS) + " |",
        "| :---: | ---: | :---: | " + " | ".join(":---:" for _ in s1.ALL_ARMS) + " |",
    ])
    by_pdb_arm = {(r["pdb"], r["arm"]): r for r in summary["per_target_arm"]}
    for pdb in summary["targets"]:
        ref_r = by_pdb_arm[(pdb, s1.ALL_ARMS[0])]
        cells = []
        for arm in s1.ALL_ARMS:
            r = by_pdb_arm[(pdb, arm)]
            if not r.get("applicable", True):
                cells.append("N/A")
            elif r["incomplete_entries"] > 0:
                cells.append(f"{r['hit_count']}/{r['high_count']}/{r['hit_clusters_2p5A']}*({r['incomplete_entries']}m)")
            else:
                cells.append(f"{r['hit_count']}/{r['high_count']}/{r['hit_clusters_2p5A']}")
        lines.append(f"| `{pdb}` | {ref_r['target_length']} | `{ref_r['length_bucket']}` | " + " | ".join(cells) + " |")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with s1.atomic_file(out_path) as fh:
        fh.write(("\n".join(lines) + "\n").encode("utf-8"))


def main(argv: list[str] | None = None) -> int:
    t0 = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--in-dir", type=Path, default=None,
                        help="Directory containing Step 1 outputs (default: trial root, or _dry_run with --dry-run)")
    parser.add_argument("--gpus", nargs="+", type=int, default=list(range(8)),
                        help="Distinct GPU IDs for persistent AF3 workers (default: 0..7)")
    parser.add_argument("--workers", type=int, default=min(64, os.cpu_count() or 16),
                        help="CPU workers for cache verification & Checkpoint-2 analysis")
    parser.add_argument("--dry-run", action="store_true",
                        help="ZERO GPU: print 8-GPU dispatch plan and run cache-only evaluation parity check")
    parser.add_argument("--evaluate-only", "--cache-only", dest="evaluate_only", action="store_true",
                        help="ZERO GPU: skip AF3 inference and evaluate all available cached predictions")
    parser.add_argument("--allow-incomplete", action="store_true",
                        help="Allow summarizing when some sequences are still missing AF3 predictions")
    args = parser.parse_args(argv)

    if args.dry_run or args.evaluate_only:
        os.environ["CUDA_VISIBLE_DEVICES"] = ""

    out_dir = (args.in_dir if args.in_dir is not None
               else (s1.TRIAL_ROOT / "_dry_run" if args.dry_run else s1.TRIAL_ROOT)).resolve()
    if not out_dir.is_relative_to(s1.TRIAL_ROOT.resolve()):
        raise ValueError(f"Directory must stay inside {s1.TRIAL_ROOT}: {out_dir}")

    sel_path = out_dir / "selections_manifest.json.gz"
    if not sel_path.is_file():
        raise FileNotFoundError(f"Missing Step 1 selections_manifest.json.gz in {out_dir}. Run step1_audit_and_select.py first.")

    with gzip.open(sel_path, "rt", encoding="utf-8") as fh:
        sel_doc = json.load(fh)
    targets: list[str] = sel_doc["targets"]
    entries: list[dict] = sel_doc["entries"]
    workers = max(1, min(64, int(args.workers)))
    dpep_manifest = json.loads(s1.DPEP_MANIFEST_PATH.read_text(encoding="utf-8"))

    # Collect unique (pdb, sequence) union across all 8 arms
    union_seqs_by_pdb: dict[str, set[str]] = {p: set() for p in targets}
    for e in entries:
        union_seqs_by_pdb[e["pdb"]].add(e["sequence"])

    # Step 2A: Re-verify cache coverage (including owned af3_cache/ for safe resume!)
    def refresh_cache_index() -> tuple[dict[str, dict[str, dict]], dict[str, list[str]]]:
        own_cache = paths.prediction_cache(out_dir)
        own_work = out_dir / "_work_af3"
        ro_strs = [str(p) for p in s1.READONLY_AF3_CACHE_ROOTS]
        chunks = []
        for pdb in targets:
            seqs = sorted(union_seqs_by_pdb[pdb])
            for start in range(0, len(seqs), 20):
                chunks.append((pdb, seqs[start : start + 20], str(own_cache), str(own_work), ro_strs))
        idx_map: dict[str, dict[str, dict]] = {p: {} for p in targets}
        pend_map: dict[str, list[str]] = {p: [] for p in targets}
        if chunks:
            with ProcessPoolExecutor(max_workers=min(workers, len(chunks))) as pool:
                for chunk_res in pool.map(s1._worker_verify_cache_chunk, chunks):
                    for rec in chunk_res:
                        pdb, seq = rec["pdb"], rec["sequence"]
                        idx_map[pdb][seq] = rec
                        if rec["status"] != "cached":
                            pend_map[pdb].append(seq)
        return idx_map, pend_map

    cache_index, pending_by_pdb = refresh_cache_index()
    n_union = sum(len(v) for v in union_seqs_by_pdb.values())
    n_pending = sum(len(v) for v in pending_by_pdb.values())
    n_cached = n_union - n_pending

    shard_plan, est_loads = build_af3_shard_plan(pending_by_pdb, dpep_manifest, args.gpus)
    print(
        f"[step2] targets={len(targets)} union={n_union} cached={n_cached} pending={n_pending} "
        f"planned_shards={len(shard_plan)} gpus={args.gpus} dry_run={args.dry_run} evaluate_only={args.evaluate_only}",
        flush=True,
    )
    if shard_plan:
        print(f"[step2] estimated token^2 load per GPU: {json.dumps(est_loads)}", flush=True)

    af3_run_summary: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": "dry_run" if args.dry_run else ("evaluate_only" if args.evaluate_only else "full_run"),
        "targets": targets,
        "total_union_pairs": n_union,
        "pre_run_cached_pairs": n_cached,
        "pre_run_pending_pairs": n_pending,
        "planned_shards": len(shard_plan),
        "estimated_gpu_loads": est_loads,
    }

    # Step 2B: Launch persistent 8-GPU AF3 workers ONLY when authorized (neither --dry-run nor --evaluate-only)
    if not args.dry_run and not args.evaluate_only and n_pending > 0:
        if not args.gpus or len(set(args.gpus)) != len(args.gpus) or min(args.gpus) < 0:
            raise ValueError(f"Invalid GPU list: {args.gpus}")
        dispatch_res = run_missing_af3_on_gpus(out_dir, pending_by_pdb, dpep_manifest, args.gpus)
        af3_run_summary["dispatch"] = dispatch_res
        # Post-run full 15-model verification
        cache_index, pending_by_pdb = refresh_cache_index()
        remaining = sum(len(v) for v in pending_by_pdb.values())
        af3_run_summary["post_run_missing_pairs"] = remaining
        af3_run_summary["complete"] = remaining == 0
        s1.write_json_atomic(out_dir / "af3_run_summary.json", af3_run_summary)
        if remaining > 0 and not args.allow_incomplete:
            raise RuntimeError(f"AF3 finished with {remaining} incomplete predictions; see {out_dir / 'af3_run_summary.json'}")
    else:
        af3_run_summary["post_run_missing_pairs"] = n_pending
        af3_run_summary["complete"] = n_pending == 0
        s1.write_json_atomic(out_dir / "af3_run_summary.json", af3_run_summary)
        if n_pending > 0 and not args.dry_run and not args.allow_incomplete:
            raise RuntimeError(
                f"{n_pending} AF3 predictions are missing in --evaluate-only mode (pass --allow-incomplete to summarize partial cache)"
            )

    # Step 2C: Parse all available 15-model AF3 predictions in parallel (deduplicated by unique (pdb, seq))
    parse_chunks = []
    for pdb in targets:
        avail_items = [
            (seq, rec["prediction_dir"])
            for seq, rec in sorted(cache_index[pdb].items())
            if rec["status"] == "cached"
        ]
        pairs = dpep_manifest[pdb]["matched_residue_pairs"]
        for start in range(0, len(avail_items), 12):
            parse_chunks.append((pdb, pairs, avail_items[start : start + 12]))

    t_parse = time.monotonic()
    parsed_af3: dict[tuple[str, str], dict] = {}
    if parse_chunks:
        with ProcessPoolExecutor(max_workers=min(workers, len(parse_chunks))) as pool:
            for chunk_res in pool.map(_worker_parse_af3_chunk, parse_chunks):
                for rec in chunk_res:
                    parsed_af3[(rec["pdb"], rec["sequence"])] = rec
    parse_wall_s = time.monotonic() - t_parse
    print(f"[step2] parsed {len(parsed_af3)} unique 15-model AF3 predictions in {parse_wall_s:.2f}s", flush=True)

    # Step 2D: Score every (arm, pdb, rank) entry against its exact design backbone in the unified receptor frame
    bb_cache: dict[str, np.ndarray] = {}

    def get_design_bb(path_str: str, cand_idx: int) -> np.ndarray:
        arr = bb_cache.get(path_str)
        if arr is None:
            with np.load(paths.stored_path(path_str), allow_pickle=False) as archive:
                arr = np.asarray(archive["backbones"], dtype=np.float64)
            bb_cache[path_str] = arr
        return arr[cand_idx]

    entries_by_pdb_arm: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for e in entries:
        entries_by_pdb_arm[(e["pdb"], e["arm"])].append(e)

    all_metric_rows: list[dict] = []
    per_target_arm_rows: list[dict] = []
    hit_bb_by_pdb_arm: dict[tuple[str, str], list[np.ndarray]] = {}

    for pdb in targets:
        _, rec_xyz, rec_ids, epi_ids, _ = _get_target_reference(pdb, dpep_manifest[pdb]["matched_residue_pairs"])
        for arm in s1.ALL_ARMS:
            arm_entries = sorted(entries_by_pdb_arm[(pdb, arm)], key=lambda r: int(r["rank"]))
            evaluated_rows = []
            hit_rows: list[tuple[int, np.ndarray]] = []
            n_incomplete = 0

            for e in arm_entries:
                key = (pdb, e["sequence"])
                pred = parsed_af3.get(key)
                if pred is None:
                    n_incomplete += 1
                    continue
                des_bb = get_design_bb(e["backbones_path"], int(e["cand_idx"]))
                aligned_pep = pred["aligned_pep_bb"]
                primary = pred["primary"]

                geom = decompose_pose_geometry(
                    des_bb,
                    aligned_pep,
                    rec_heavy_xyz=rec_xyz,
                    rec_heavy_res_ids=rec_ids,
                    declared_epitope_res_ids=epi_ids,
                    contact_cutoff_A=5.0,
                )
                rmsd = float(geom["recomputed_bb_rmsd_A"])
                outcome = classify_outcome(
                    full_070=bool(e["full_070"]),
                    plddt=float(primary["peptide_plddt"]),
                    iptm=float(primary["iptm"]),
                    bb_rmsd_A=rmsd,
                )
                is_hit = outcome == "hit"
                is_high = bool(is_hit and primary["peptide_plddt"] > 85.0 and primary["iptm"] > 0.85)
                mech = (
                    classify_wrong_pose_mechanism(
                        self_bb_rmsd_A=geom["self_bb_rmsd_A"],
                        nc_axis_cos=geom["nc_axis_cos"],
                        bb_contact_jaccard=geom["bb_contact_jaccard"],
                        pred_on_declared_epitope_frac=geom["pred_on_declared_epitope_frac"],
                    )
                    if outcome == "wrong_pose"
                    else ""
                )
                seq_feats = compute_sequence_features(e["sequence"], e.get("owners"))
                row_idx = len(evaluated_rows)
                if is_hit:
                    hit_rows.append((row_idx, des_bb))

                evaluated_rows.append({
                    "entry_id": e["entry_id"],
                    "arm": arm,
                    "pdb": pdb,
                    "stage": e["stage"],
                    "target_length": e["target_length"],
                    "length_bucket": e["length_bucket"],
                    "rank": int(e["rank"]),
                    "cand_idx": int(e["cand_idx"]),
                    "sequence": e["sequence"],
                    "full_070": bool(e["full_070"]),
                    "C5": float(e["C5"]),
                    "Cbeta8": float(e["Cbeta8"]),
                    "sbb_soft_score": e["sbb_soft_score"],
                    "preselect_cluster_id": int(e["preselect_cluster_id"]),
                    "source_wave": e["source_wave"],
                    "seed": int(primary["seed"]),
                    "sample": int(primary["sample"]),
                    "peptide_plddt": float(primary["peptide_plddt"]),
                    "iptm": float(primary["iptm"]),
                    "min_pae": float(primary["min_pae"]),
                    "ipae": float(primary["ipae"]),
                    "ranking_score": float(primary["ranking_score"]),
                    "peptide_backbone_rmsd_A": rmsd,
                    "self_bb_rmsd_A": float(geom["self_bb_rmsd_A"]),
                    "com_shift_A": float(geom["com_shift_A"]),
                    "nc_axis_cos": geom["nc_axis_cos"],
                    "bb_contact_jaccard": float(geom["bb_contact_jaccard"]),
                    "pred_on_declared_epitope_frac": geom["pred_on_declared_epitope_frac"],
                    "hit": is_hit,
                    "high": is_high,
                    "outcome": outcome,
                    "wrong_pose_mechanism": mech,
                    "hit_cluster": None,
                    **seq_feats,
                })

            labels = hit_clusters(bb for _, bb in hit_rows)
            for (r_idx, _), lbl in zip(hit_rows, labels, strict=True):
                evaluated_rows[r_idx]["hit_cluster"] = int(lbl)
            hit_bb_by_pdb_arm[(pdb, arm)] = [bb for _, bb in hit_rows]
            all_metric_rows.extend(evaluated_rows)

            counts = Counter(r["outcome"] for r in evaluated_rows)
            hits = counts["hit"]
            wrong = counts["wrong_pose"]
            highs = sum(1 for r in evaluated_rows if r["high"])
            n_hit_clust = len(set(labels))
            n_selected = len(arm_entries)
            n_complete = len(evaluated_rows)
            target_len = arm_entries[0]["target_length"] if arm_entries else int(
                s1.ALL_23_ORDERED.index(pdb)
            )
            # Get authoritative target metadata even if an arm (e.g. 3plu v3 or non-L12-15 softdisp) has 0 entries
            ref_stage = "stage1" if pdb in s1.STAGE1_TARGETS else "stage2"
            if not arm_entries:
                for other_arm in s1.ALL_ARMS:
                    if entries_by_pdb_arm[(pdb, other_arm)]:
                        target_len = int(entries_by_pdb_arm[(pdb, other_arm)][0]["target_length"])
                        break
            applicable = (arm not in s1.L12_15_ONLY_ARMS) or (pdb in s1.L12_15_TARGETS)
            per_target_arm_rows.append({
                "pdb": pdb,
                "arm": arm,
                "applicable": applicable,
                "stage": ref_stage,
                "target_length": target_len,
                "length_bucket": s1.length_bucket(target_len),
                "requested_slots": s1.TOP_K if applicable else 0,
                "selected_slots": n_selected,
                "complete_entries": n_complete,
                "incomplete_entries": n_incomplete,
                "hit_count": hits,
                "high_count": highs,
                "hit_at_k": float(hits / s1.TOP_K) if applicable else None,
                "high_at_k": float(highs / s1.TOP_K) if applicable else None,
                "hit_fraction_evaluated": float(hits / n_complete) if n_complete else None,
                "high_fraction_evaluated": float(highs / n_complete) if n_complete else None,
                "hit_clusters_2p5A": n_hit_clust,
                "hit_cluster_density": float(n_hit_clust / hits) if hits else None,
                "conf_pass_count": hits + wrong,
                "conf_pass_wrong_pose_count": wrong,
                "wrong_pose_frac_of_conf_pass": float(wrong / (hits + wrong)) if (hits + wrong) else 0.0,
                **{f"n_{k}": counts[k] for k in OUTCOMES},
            })

    # Step 2E: Historical anchor parity check
    parity = verify_historical_anchor_parity(per_target_arm_rows)
    if not parity["passed"]:
        raise AssertionError(f"Historical anchor parity mismatch: {parity['mismatches'][:5]}")

    # Step 2F: Per-target & bucket unified-frame partitions + paired statistics
    by_pdb_arm = {(r["pdb"], r["arm"]): r for r in per_target_arm_rows}
    partitions_by_pdb: dict[str, dict[str, dict]] = {}
    for pdb in targets:
        partitions_by_pdb[pdb] = {}
        for st_arm, di_arm, cname in PARTITION_CONTRASTS:
            if not (by_pdb_arm[(pdb, st_arm)]["applicable"] and by_pdb_arm[(pdb, di_arm)]["applicable"]):
                continue
            partitions_by_pdb[pdb][cname] = partition_union_hits(
                hit_bb_by_pdb_arm[(pdb, st_arm)],
                hit_bb_by_pdb_arm[(pdb, di_arm)],
                radius=2.5,
            )

    bucket_defs = [
        ("L6-11", lambda p: by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] <= 11),
        ("L6-9", lambda p: by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] <= 9),
        ("L10-11", lambda p: 10 <= by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] <= 11),
        ("L12-15", lambda p: 12 <= by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] <= 15),
        ("L16-20", lambda p: by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] >= 16),
        ("L<=15", lambda p: by_pdb_arm[(p, s1.ALL_ARMS[0])]["target_length"] <= 15),
        ("Stage1", lambda p: p in s1.STAGE1_TARGETS),
        ("Stage2", lambda p: p in s1.STAGE2_TARGETS),
        ("All", lambda p: True),
    ]

    bucket_aggregates: dict[str, dict] = {}
    paired_stats_rows: list[dict] = []

    for bname, pred in bucket_defs:
        pdbs = [p for p in targets if pred(p)]
        if not pdbs:
            continue
        arms_agg = {}
        for arm in s1.ALL_ARMS:
            rows = [by_pdb_arm[(p, arm)] for p in pdbs if by_pdb_arm[(p, arm)]["applicable"]]
            if not rows:
                arms_agg[arm] = {
                    "n_targets": 0,
                    "selected_slots": 0,
                    "complete_entries": 0,
                    "incomplete_entries": 0,
                    "hit_count": 0,
                    "high_count": 0,
                    "macro_hit_at_k": None,
                    "macro_high_at_k": None,
                    "hit_clusters_total": 0,
                    "macro_hit_clusters": None,
                    "wrong_pose_count": 0,
                }
            else:
                arms_agg[arm] = {
                    "n_targets": len(rows),
                    "selected_slots": sum(r["selected_slots"] for r in rows),
                    "complete_entries": sum(r["complete_entries"] for r in rows),
                    "incomplete_entries": sum(r["incomplete_entries"] for r in rows),
                    "hit_count": sum(r["hit_count"] for r in rows),
                    "high_count": sum(r["high_count"] for r in rows),
                    "macro_hit_at_k": float(np.mean([r["hit_at_k"] for r in rows])),
                    "macro_high_at_k": float(np.mean([r["high_at_k"] for r in rows])),
                    "hit_clusters_total": sum(r["hit_clusters_2p5A"] for r in rows),
                    "macro_hit_clusters": float(np.mean([r["hit_clusters_2p5A"] for r in rows])),
                    "wrong_pose_count": sum(r["conf_pass_wrong_pose_count"] for r in rows),
                }

        part_agg = {}
        for _, _, cname in PARTITION_CONTRASTS:
            parts = [partitions_by_pdb[p][cname] for p in pdbs if cname in partitions_by_pdb[p]]
            part_agg[cname] = {
                "n_targets": len(parts),
                "stitch_hit_clusters": sum(x["stitch_hit_clusters"] for x in parts),
                "direct_hit_clusters": sum(x["direct_hit_clusters"] for x in parts),
                "union_stitch_first": {
                    k: sum(x["union_stitch_first"][k] for x in parts)
                    for k in ("total", "shared", "stitch_only", "direct_only")
                },
                "union_direct_first": {
                    k: sum(x["union_direct_first"][k] for x in parts)
                    for k in ("total", "shared", "stitch_only", "direct_only")
                },
                "stitch_reps_matched_to_direct_hits": sum(x["stitch_reps_matched_to_direct_hits"] for x in parts),
                "stitch_reps_only": sum(x["stitch_reps_only"] for x in parts),
                "direct_reps_matched_to_stitch_hits": sum(x["direct_reps_matched_to_stitch_hits"] for x in parts),
                "direct_reps_only": sum(x["direct_reps_only"] for x in parts),
            }

        bucket_aggregates[bname] = {"n_targets": len(pdbs), "arms": arms_agg, "partitions": part_agg}

        for left, right, desc in PAIRWISE_CONTRASTS:
            paired_pdbs = [
                p for p in pdbs
                if by_pdb_arm[(p, left)]["applicable"] and by_pdb_arm[(p, right)]["applicable"]
            ]
            if not paired_pdbs:
                continue
            for metric in ("hit_at_k", "high_at_k", "hit_clusters_2p5A"):
                delta = [float(by_pdb_arm[(p, left)][metric] - by_pdb_arm[(p, right)][metric]) for p in paired_pdbs]
                lo, hi = paired_bootstrap_ci(delta)
                paired_stats_rows.append({
                    "bucket": bname,
                    "left_arm": left,
                    "right_arm": right,
                    "description": desc,
                    "metric": metric,
                    "n_targets": len(paired_pdbs),
                    "mean_diff_left_minus_right": float(np.mean(delta)),
                    "sum_diff_left_minus_right": float(np.sum(delta)),
                    "ci95_lower": lo,
                    "ci95_upper": hi,
                    "two_sided_sign_flip_p": sign_flip_pvalue(delta),
                })

    # Plan 01 L6-11 Promotion Gate Check (evaluates both shared-m_t and symmetric cap=10 arms!)
    plan01_gate = None
    if "L6-11" in bucket_aggregates:
        b = bucket_aggregates["L6-11"]
        dir_shared = b["arms"]["direct_epcov_cap"]
        dir_cap10 = b["arms"]["direct_epcov_cap10_self"]
        v3_base = b["arms"]["v3_epcov_global"]
        gate_specs = (
            ("v3_epcov_cap", "direct_epcov_cap", dir_shared),
            ("v3_sbb_cap", "direct_epcov_cap", dir_shared),
            ("v3_sbb_quota80", "direct_epcov_cap", dir_shared),
            ("v3_epcov_cap10_self", "direct_epcov_cap10_self", dir_cap10),
            ("v3_sbb_cap10_self", "direct_epcov_cap10_self", dir_cap10),
        )
        gate_arms = {}
        for arm, ref_name, dir_ref in gate_specs:
            a = b["arms"][arm]
            ratio = (a["hit_clusters_total"] / dir_ref["hit_clusters_total"]) if dir_ref["hit_clusters_total"] else 0.0
            d_hit = a["macro_hit_at_k"] - v3_base["macro_hit_at_k"]
            d_high = a["macro_high_at_k"] - dir_ref["macro_high_at_k"]
            pass_abs = a["hit_clusters_total"] >= 54
            pass_rel = ratio >= 0.90
            pass_hit = d_hit >= -0.02
            pass_high = d_high >= -0.02
            gate_arms[arm] = {
                "ref_direct_arm": ref_name,
                "hit_clusters": a["hit_clusters_total"],
                "ratio_vs_e0_direct": float(ratio),
                "delta_hit_at_k_vs_v3_epcov_global": float(d_hit),
                "delta_high_at_k_vs_ref_direct": float(d_high),
                "pass_abs_54": pass_abs,
                "pass_rel_90pct_e0": pass_rel,
                "pass_hit_drop_le_2pp": pass_hit,
                "pass_high_vs_direct_ge_m2pp": pass_high,
                "gate_pass": bool(pass_abs and pass_rel and pass_hit and pass_high),
            }
        plan01_gate = {
            "n_targets": b["n_targets"],
            "all_complete": all(
                b["arms"][arm]["incomplete_entries"] == 0
                for arm in s1.ALL_ARMS
                if b["arms"][arm]["n_targets"] > 0
            ),
            "direct_epcov_cap_hit_clusters": dir_shared["hit_clusters_total"],
            "direct_epcov_cap10_self_hit_clusters": dir_cap10["hit_clusters_total"],
            "arms": gate_arms,
        }

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": af3_run_summary["mode"],
        "out_dir": str(out_dir),
        "targets": targets,
        "n_targets": len(targets),
        "arms": list(s1.ALL_ARMS),
        "thresholds": {
            "hit": {"full_070": True, "peptide_plddt_gt": 70.0, "iptm_gt": 0.70, "bb_rmsd_A_lt": 2.5},
            "high": {"full_070": True, "peptide_plddt_gt": 85.0, "iptm_gt": 0.85, "bb_rmsd_A_lt": 2.5},
            "hit_cluster_radius_A": 2.5,
        },
        "runtime_seconds": {
            "total": round(time.monotonic() - t0, 3),
            "af3_parse": round(parse_wall_s, 3),
        },
        "af3_run_summary": af3_run_summary,
        "historical_parity": parity,
        "plan01_l6_11_gate": plan01_gate,
        "bucket_aggregates": bucket_aggregates,
        "paired_statistics": paired_stats_rows,
        "partitions_per_target": partitions_by_pdb,
        "per_target_arm": per_target_arm_rows,
    }

    # Write all Checkpoint 2 deliverables atomically
    s1.write_csv_atomic(out_dir / "checkpoint2_summary.csv", per_target_arm_rows, list(per_target_arm_rows[0].keys()))
    s1.write_json_atomic(out_dir / "checkpoint2_summary.json", summary)
    if all_metric_rows:
        s1.write_csv_gz_atomic(out_dir / "all_entries_metrics.csv.gz", all_metric_rows, list(all_metric_rows[0].keys()))
    render_report(summary, out_dir / "REPORT.md")

    print("\n=== CHECKPOINT 2 SUMMARY ===", flush=True)
    print(
        f"Mode: {summary['mode']} | Targets: {len(targets)} | Historical parity: "
        f"{'PASS' if parity['passed'] else 'FAIL'} ({parity['checked_arm_targets']} checked, 0 mismatches) | "
        f"Wall: {summary['runtime_seconds']['total']:.2f}s",
        flush=True,
    )
    for arm in s1.ALL_ARMS:
        a = bucket_aggregates["All"]["arms"][arm]
        if a["n_targets"] == 0:
            print(f"  {arm:<24} N/A (0 applicable targets)", flush=True)
            continue
        print(
            f"  {arm:<24} n={a['n_targets']:>2} sel={a['selected_slots']:>4} comp={a['complete_entries']:>4} "
            f"miss={a['incomplete_entries']:>4} | hits={a['hit_count']:>4} ({100*a['macro_hit_at_k']:5.1f}%) "
            f"high={a['high_count']:>4} ({100*a['macro_high_at_k']:5.1f}%) clust={a['hit_clusters_total']:>3}",
            flush=True,
        )
    print(f"Written Checkpoint-2 deliverables to: {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
