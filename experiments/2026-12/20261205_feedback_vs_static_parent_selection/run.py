#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261205_feedback_vs_static_parent_selection."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261205_feedback_vs_static_parent_selection",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "37707d833b5ea9b677366fb2610637050793580a",
    "engine_tag": "v3.2-stage1-frozen",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1",
    "default_stage": "pilot_cp1",
    "stages": {
        "pilot_cp1": "pilot/run_checkpoint1.py",
        "pilot_cp2": "pilot/run_checkpoint2.py",
        "pilot_full_cp2": "pilot/run_full_checkpoint2.py",
        "probe_exp1": "probe/run_exp1.py",
        "diagnose_boundary": "probe/diagnose_window_boundary.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
