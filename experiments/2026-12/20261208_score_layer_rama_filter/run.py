#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261208_score_layer_rama_filter."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261208_score_layer_rama_filter",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "a322c96b306c6e2e93c6525d2f3f76db464db5ac",
    "engine_tag": "v3.3-rama-score-ready",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1",
    "default_stage": "phase1_cpu",
    "stages": {
        "phase1_cpu": "run_checkpoint1_score_rama.py",
        "phase1_af3": "run_checkpoint2_af3_and_torsion.py",
        "phase2_stitch_cpu": "run_phase2_checkpoint1_stitch_rama.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
