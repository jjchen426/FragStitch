#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261205_search_rules_and_candidate_yield."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261205_search_rules_and_candidate_yield",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "37707d833b5ea9b677366fb2610637050793580a",
    "engine_tag": "v3.2-stage1-frozen",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1",
    "default_stage": "actions_cpu",
    "stages": {
        "actions_cpu": "actions/run_plan02_cpu.py",
        "actions_analyze": "actions/analyze_plan02_checkpoint1.py",
        "puct_cpu": "puct/run_plan04_e6_cpu.py",
        "puct_analyze": "puct/analyze_plan04_e6.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
