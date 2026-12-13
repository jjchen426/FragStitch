#!/usr/bin/env python3
"""Single reproducible entry point for historical experiment 20261208_af3_validation_across_peptide_lengths."""

from __future__ import annotations

from pathlib import Path
import sys

FRAGSTITCH_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(FRAGSTITCH_ROOT / "shared"))

from historical_repro import run_historical_experiment

SPEC = {
    "experiment_id": "20261208_af3_validation_across_peptide_lengths",
    "month": "2026-12",
    "status": "locked",
    "engine_commit": "a322c96b306c6e2e93c6525d2f3f76db464db5ac",
    "engine_tag": "v3.3-rama-score-ready",
    "source_commit": "84a4879aa6d0461c27bd4cf241e4da4bae346766",
    "python_env": "/home/junjiechen/miniforge3/envs/foundry/bin/python",
    "runs_disposition": "retain_wave2_live_base",
    "default_stage": "stitch_rep14",
    "stages": {
        "precheck": "stage0_mainline_a_precheck.py",
        "regen_missing": "stage1_generate_rfd4_missing_lengths.py",
        "outer_5fml": "run_rfd4_outer8a_5fml.py",
        "outer_4uqy_4dg3": "run_rfd4_outer8a_4uqy_4dg3.py",
        "stitch_rep14": "stage2_stitch_l6_19_rep14.py",
        "af3_rep14": "stage3_af3_and_eval_l6_19_rep14.py"
    }
}

if __name__ == "__main__":
    raise SystemExit(run_historical_experiment(SPEC))
