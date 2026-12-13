#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261205_bridging_gaps_between_fragments."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261205_bridging_gaps_between_fragments",
    "month": "2026-12",
    "status": "paused",
    "engine_commit": "37707d833b5ea9b677366fb2610637050793580a",
    "engine_tag": "v3.2-stage1-frozen",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "deleted_paused_raw",
    "default_stage": "checkpoint1",
    "stages": {
        "checkpoint1": "run_checkpoint1.py",
        "prepare": "prepare_inputs.py",
        "audit": "audit.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
