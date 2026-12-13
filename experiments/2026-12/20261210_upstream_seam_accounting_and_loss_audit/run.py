#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261210_upstream_seam_accounting_and_loss_audit."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261210_upstream_seam_accounting_and_loss_audit",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "575b4662ab3b14df26cf80af7c1f9daea86b812f",
    "engine_tag": "feat/upstream-graph-corridor-refactor@575b466",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave1",
    "default_stage": "audit_21",
    "stages": {
        "audit_21": "run_stage_a_complete_21tasks.py",
        "audit_base": "run_stage_a_audit.py",
        "replay_160cpu": "run_stage_a_replay_160cpu.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
