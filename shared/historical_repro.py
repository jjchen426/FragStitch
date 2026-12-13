"""Shared reproducible launcher for frozen historical fragment-stitching experiments.

Each historical experiment under `experiments/2026-12/<E>/` keeps a thin `run.py`
declaring its exact provenance (engine commit/tag, source repo commit, original script
paths, Python environment, and stage map) and delegates execution here so that:
  1. Active `FragStitch/engine/` is never checked out or modified; exact historical
     engine code is exported via `git archive <engine_commit>` into a temp directory.
  2. Original historical experiment scripts are exported from the pinned source commit
     via `git archive` (defaulting to `/home/junjiechen/work/AFscreening@84a4879...`).
  3. Reruns write strictly into a fresh isolated `FragStitch/runs/<month>/<E>/<R>/`
     directory and refuse to overwrite existing runs or write inside `FragStitch/final/`.
"""

from __future__ import annotations

import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile


FRAGSTITCH_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE_REPO = Path("/home/junjiechen/work/AFscreening")
DEFAULT_SOURCE_COMMIT = "84a4879aa6d0461c27bd4cf241e4da4bae346766"


def _extract_git_archive(repo: Path, commit: str, dest: Path, subpaths: list[str] | None = None) -> None:
    cmd = ["git", "-C", str(repo), "archive", "--format=tar", commit]
    if subpaths:
        cmd.append("--")
        cmd.extend(subpaths)
    proc = subprocess.run(cmd, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"git archive failed for {repo}@{commit} ({subpaths or 'full'}): {proc.stderr.decode(errors='replace').strip()}"
        )
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(suffix=".tar") as tmp_tar:
        tmp_tar.write(proc.stdout)
        tmp_tar.flush()
        with tarfile.open(tmp_tar.name, "r") as tf:
            tf.extractall(dest, filter="data")


def _guard_output_dir(out_dir: Path, allow_existing: bool) -> None:
    resolved = out_dir.expanduser().resolve()
    final_root = (FRAGSTITCH_ROOT / "final").resolve()
    if resolved == final_root or resolved.is_relative_to(final_root):
        raise PermissionError(f"Refusing to write rerun outputs inside FragStitch/final/: {resolved}")
    if resolved.exists() and not allow_existing:
        raise FileExistsError(
            f"Refusing to overwrite existing run directory: {resolved}. "
            "Pass a fresh --run-id / --output-dir or --allow-existing to resume intentionally."
        )


def run_historical_experiment(spec: dict, argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=f"Reproducible launcher for historical experiment {spec['experiment_id']}"
    )
    parser.add_argument("--info", action="store_true", help="Print full provenance and stage table as JSON and exit")
    parser.add_argument("--dry-run", action="store_true", help="Verify pinned engine/source commits and print resolved command without executing")
    parser.add_argument("--stage", choices=sorted(spec["stages"].keys()) if spec["stages"] else None,
                        default=spec.get("default_stage"), help="Named stage script to invoke")
    parser.add_argument("--run-id", default=None, help="Isolated run ID under runs/<month>/<experiment_id>/<run_id>")
    parser.add_argument("--output-dir", type=Path, default=None, help="Explicit isolated output directory")
    parser.add_argument("--source-repo", type=Path, default=DEFAULT_SOURCE_REPO,
                        help="Path to Git repo containing the archived original scripts at source_commit")
    parser.add_argument("--allow-existing", action="store_true", help="Allow reusing an existing output directory")
    parser.add_argument("extra_args", nargs=argparse.REMAINDER, help="Extra arguments forwarded after `--` to the original script")
    args = parser.parse_args(argv)

    if args.info:
        print(json.dumps(spec, ensure_ascii=False, indent=2))
        return 0

    engine_repo = FRAGSTITCH_ROOT / "engine"
    engine_commit = spec["engine_commit"]
    chk_eng = subprocess.run(
        ["git", "-C", str(engine_repo), "rev-parse", "--verify", f"{engine_commit}^{{commit}}"],
        capture_output=True, text=True,
    )
    if chk_eng.returncode != 0:
        raise RuntimeError(f"Pinned engine commit {engine_commit} not found in {engine_repo}")

    stage_name = args.stage
    if not spec["stages"]:
        print(f"[info] {spec['experiment_id']} has no standalone driver script (engine-CLI / fixture-only experiment).")
        print(f"       Pinned engine commit verified in {engine_repo}: {engine_commit} ({spec['engine_tag']})")
        return 0

    script_rel = spec["stages"][stage_name]
    source_commit = spec.get("source_commit", DEFAULT_SOURCE_COMMIT)
    orig_dir_rel = f"method_development/rfdscreening/fragment_stitch/experiments/{spec['experiment_id']}"

    run_id = args.run_id or f"repro_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    out_dir = (
        args.output_dir.expanduser().resolve()
        if args.output_dir is not None
        else (FRAGSTITCH_ROOT / "runs" / spec["month"] / spec["experiment_id"] / run_id).resolve()
    )
    _guard_output_dir(out_dir, args.allow_existing)

    extra = list(args.extra_args)
    if extra and extra[0] == "--":
        extra = extra[1:]

    if args.dry_run:
        chk_src = subprocess.run(
            ["git", "-C", str(args.source_repo), "cat-file", "-e", f"{source_commit}:{orig_dir_rel}/{script_rel}"],
            capture_output=True, text=True,
        )
        print(json.dumps({
            "experiment_id": spec["experiment_id"],
            "status": spec["status"],
            "stage": stage_name,
            "script": f"{orig_dir_rel}/{script_rel}",
            "engine_commit": engine_commit,
            "engine_tag": spec["engine_tag"],
            "engine_verified_in_fragstitch": True,
            "source_commit": source_commit,
            "source_script_verified": chk_src.returncode == 0,
            "python_env": spec["python_env"],
            "isolated_output_dir": str(out_dir),
            "forwarded_args": extra,
        }, ensure_ascii=False, indent=2))
        return 0 if chk_src.returncode == 0 else 2

    with tempfile.TemporaryDirectory(prefix=f"fragstitch_repro_{spec['experiment_id']}_") as tmp:
        tmp_path = Path(tmp)
        eng_dir = tmp_path / "engine"
        src_dir = tmp_path / "source"
        _extract_git_archive(engine_repo, engine_commit, eng_dir)
        _extract_git_archive(
            args.source_repo,
            source_commit,
            src_dir,
            [orig_dir_rel, "method_development/rfdscreening/fragment_stitch/experiments/_shared"],
        )
        target_script = src_dir / orig_dir_rel / script_rel
        if not target_script.exists():
            raise FileNotFoundError(f"Expected archived script missing after extraction: {target_script}")
        env = dict(os.environ)
        py_entries = [
            str(eng_dir / "src"),
            str(src_dir / orig_dir_rel),
            str(FRAGSTITCH_ROOT / "shared/historical_helpers"),
        ]
        if env.get("PYTHONPATH"):
            py_entries.append(env["PYTHONPATH"])
        env["PYTHONPATH"] = os.pathsep.join(py_entries)
        env["FRAGSTITCH_REPRO_OUTPUT_DIR"] = str(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [spec["python_env"], "-B", str(target_script), *extra]
        print(f"[repro] Running {spec['experiment_id']}:{stage_name} @ engine={engine_commit[:7]} -> {out_dir}", flush=True)
        return subprocess.run(cmd, env=env, cwd=str(out_dir)).returncode
