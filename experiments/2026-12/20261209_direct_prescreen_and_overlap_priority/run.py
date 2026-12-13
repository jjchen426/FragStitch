#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261209_direct_prescreen_and_overlap_priority."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261209_direct_prescreen_and_overlap_priority",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "653849a8199bfaa59f045865b079b7ab7959b2ae",
    "engine_tag": "v3.4-strain-tier-ready",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave2_live_base",
    "default_stage": "cp1_cpu",
    "stages": {
        "cp1_cpu": "run_checkpoint1_cpu.py",
        "cp2_af3": "run_checkpoint2_af3.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
