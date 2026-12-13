#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261210_typed_dp_navigation_and_trimmed_roots."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261210_typed_dp_navigation_and_trimmed_roots",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "f65d6d49299f975fab89eb0bcbef9f06d01ba339",
    "engine_tag": "feat/upstream-graph-corridor-refactor@f65d6d4 (B1=8c8d8a6)",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1_drop_b2_v1",
    "default_stage": "b1_cpu",
    "stages": {
        "b1_cpu": "run_stage_b1_benchmark.py",
        "b2_cpu": "run_stage_b2_benchmark.py",
        "cp1_af3": "run_stage_b_cp1_af3.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
