#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261205_partial_diffusion_vs_original_backbones."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261205_partial_diffusion_vs_original_backbones",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "37707d833b5ea9b677366fb2610637050793580a",
    "engine_tag": "v3.2-stage1-frozen",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1",
    "default_stage": "run_partial",
    "stages": {
        "run_partial": "run_partial_and_audit.py",
        "build_inputs": "build_inputs.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
