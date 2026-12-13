#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261211_decoupled_backbone_evaluation_and_calibration."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261211_decoupled_backbone_evaluation_and_calibration",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "da0a8179cbb22d52212aff6eca73688f7082d655",
    "engine_tag": "archive/fragment-stitch-v3-1211-20261212",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave2_live_base",
    "default_stage": "stage1",
    "stages": {
        "stage1": "run_stage1_calibration_and_replay.py",
        "stage2a": "run_stage2a_local_closure.py",
        "stage2b": "run_stage2b_rigid_body.py",
        "stage2b_5seed": "run_stage2b_5seed_confirm.py",
        "stage2c": "run_stage2c_source_anchored_closure.py",
        "stage3_scaling": "run_stage3_budget_scaling.py",
        "direct5_backfill": "run_backfill_direct5_100h.py",
        "l6_9_comp": "run_l6_9_fair_competition.py",
        "stage4a_af3": "run_stage4_designability_af3.py",
        "stage4b_af3": "run_stage4b_production_ranking_and_designers.py",
        "cao2022_prep": "prepare_cao2022_denovo_bundle.py",
        "cao2022_apo_check": "run_cao2022_apo_af3_check.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
