"""Archive one stopped execution owner's attempt without changing its inputs."""

from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import fcntl
import glob
import gzip
import os
from pathlib import Path
import re
import shutil

import yaml

from benchmark_common import analysis_root


DETAIL_TABLES = (
    "samples.csv", "sample_residue_rmsd.csv.gz", "sample_window_rmsd.csv.gz",
    "hotspot_residue_coverage.csv", "hotspot_window_recall.csv",
)
TARGET_AGGREGATES = (
    "coverage.csv", "recall.csv", "residue_coverage.csv", "window_recall.csv",
    "complete_rmsd.npz",
)


def _save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w") as handle:
        yaml.safe_dump(value, handle, sort_keys=False)
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)


def _relative(root, path):
    path = Path(path).absolute()
    relative = path.relative_to(root)
    # Archive recovery must never move external targets through a symlink.
    path.resolve().relative_to(root.resolve())
    if relative.parts[0] in ("archive", "final"):
        raise ValueError(f"Attempt artifacts must remain outside archive/final: {path}")
    return str(relative)


def _journals(root, model=None):
    base = Path(root) / "archive"
    return sorted(base.glob(f"{model or '*' }/*/attempt-*/journal.yaml"))


def has_archived_attempts(root, model=None):
    return bool(_journals(root, model))


def has_pending_archive(root, model=None):
    return any(yaml.safe_load(path.read_text())["status"] == "pending"
               for path in _journals(root, model))


@contextmanager
def _analysis_lock(root, model):
    path = root / "_work" / model / "analysis_tables.lock"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def _argument(command, name):
    return next((value.split("=", 1)[1] for value in command
                 if value.startswith(name + "=")), None)


def _anchor(pattern):
    parts = []
    for part in Path(pattern).parts:
        if glob.has_magic(part):
            break
        parts.append(part)
    path = Path(*parts)
    return path.parent if path.is_file() else path


def _minimal_paths(paths):
    chosen = []
    selected = set()
    for path in sorted(set(paths), key=lambda value: (len(value.parts), str(value))):
        if not any(parent in selected for parent in path.parents):
            chosen.append(path)
            selected.add(path)
    return chosen


def _rfd4_completion_marker(command, *, owner=None):
    """Resolve the pinned native early-exit CSV, including its parent directory."""
    output = _argument(command, "out_dir")
    if not output:
        return None
    effective = {}
    hydra = _argument(command, "hydra.run.dir")
    if hydra:
        saved = Path(hydra) / ".hydra/config.yaml"
        if saved.exists():
            effective = yaml.safe_load(saved.read_text()) or {}
    for name in ("run_name_", "job_id"):
        for argument in command:
            if argument.lstrip("+").startswith(name + "="):
                effective[name] = yaml.safe_load(argument.split("=", 1)[1])
    run_name = effective.get("run_name_", "inference")
    if owner is not None and run_name != owner:
        return None
    job_id = effective.get("job_id")
    if job_id is None:
        job_id = 0
    return Path(output).parent / f"results_{run_name}_{job_id}.csv"


def _owned_moves(root, job, tasks):
    model = job["key"][0]
    paths = set()
    for task in tasks:
        pattern = task.get("generated_glob")
        if not pattern:
            continue
        key = f"{task['row']['complex_id']}_{task['row']['hotspot_id']}"
        matches = [Path(value) for value in glob.glob(pattern, recursive=True)]
        paths.update(matches)
        if model == "rfd":
            prefix = _argument(task["command"], "inference.output_prefix")
            prefix = Path(prefix) if prefix else Path(pattern).parent / "design"
            paths.update(prefix.parent.glob(prefix.name + "_*"))
        elif model == "boltzgen":
            paths.update(_anchor(pattern).glob(key + "_*"))
        else:
            anchor = _anchor(pattern)
            if anchor.exists():
                for directory in anchor.rglob("*"):
                    if (directory.is_dir() and directory.parent.name == "inference_samples"
                            and re.fullmatch(re.escape(key) + r"_\d+(?:_s\d+)?(?:_job\d+)?", directory.name)):
                        paths.add(directory)
            # Flat historical outputs can have non-CIF companions next to the sample.
            for match in matches:
                stem = match.name.split("_generated", 1)[0]
                paths.update(match.parent.glob(stem + "_*"))
        summary = task.get("summary_path")
        if summary and Path(summary).exists():
            paths.add(Path(summary))
    work = Path(job["work"])
    command = tasks[0]["command"]
    for field, default in (("log_path", work / "model.log"),
                           ("attempts_path", work / "generation_attempts.yaml")):
        path = Path(job.get(field, default))
        if path.exists():
            paths.add(path)
    hydra = _argument(command, "hydra.run.dir")
    if hydra and Path(hydra).exists():
        paths.add(Path(hydra))
    if model == "boltzgen":
        group = command[command.index("--group") + 1] if "--group" in command else None
        history = work / (f"{group}.batch_attempts.yaml" if group else "batch_attempts.yaml")
        if history.exists():
            paths.add(history)
    if model == "rfd4":
        output = _argument(command, "out_dir")
        if output:
            metrics = Path(output) / "inference_metrics"
            if metrics.exists():
                paths.add(metrics)
        marker = _rfd4_completion_marker(command, owner=job["key"][1])
        if marker is not None and marker.exists():
            paths.add(marker)
    paths = _minimal_paths(path for path in paths
                           if root / "archive" not in path.absolute().parents)
    for path in paths:
        _relative(root, path)
    return paths


def _copy_once(source, destination):
    if destination.exists():
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    shutil.copy2(source, temporary)
    temporary.replace(destination)


def _move(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if source.exists():
            raise RuntimeError(f"Both active and archived artifacts exist: {source}")
        return
    if not source.exists():
        raise FileNotFoundError(f"Attempt artifact missing from active and archive paths: {source}")
    source.rename(destination)


def _prune_table(source, evidence, hotspots):
    if not source.exists():
        return
    opener = gzip.open if source.name.endswith(".gz") else open
    with opener(source, "rt", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        rows = list(reader)
    if not fields or "hotspot_id" not in fields:
        raise ValueError(f"Shared analysis table has no hotspot identity: {source}")
    kept = [row for row in rows if row["hotspot_id"] not in hotspots]
    if len(kept) == len(rows):
        return
    _copy_once(source, evidence)
    temporary = source.with_name(source.name + ".restart.tmp")
    with opener(temporary, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(kept)
    temporary.replace(source)


def _execute(root, journal_path):
    journal = yaml.safe_load(journal_path.read_text())
    attempt = journal_path.parent
    for relative in journal["snapshots"]:
        _copy_once(root / relative, attempt / "snapshots" / relative)
    for relative in journal["moves"]:
        _move(root / relative, attempt / "files" / relative)
    for item in journal["prune"]:
        _prune_table(root / item["path"], attempt / "analysis_before" / item["path"],
                     set(item["hotspots"]))
    # Derived summaries may be regenerated by another owner after a crash. Preserve
    # each encountered copy, while ensuring stale aggregates cannot remain active.
    for relative in journal["invalidate"]:
        source = root / relative
        if not source.exists():
            continue
        destination = attempt / "derived_before" / relative
        index = 1
        while destination.exists():
            destination = attempt / "derived_before" / (relative + f".recovery-{index}")
            index += 1
        _move(source, destination)
    journal["status"] = "completed"
    journal["completed_at"] = datetime.now(timezone.utc).isoformat()
    _save(journal_path, journal)


def recover_pending_archives(root):
    root = Path(root).absolute()
    for path in _journals(root):
        journal = yaml.safe_load(path.read_text())
        if journal["status"] == "pending":
            with _analysis_lock(root, journal["model"]):
                _execute(root, path)


def archive_group(root, job, *, reason, record=None):
    """Archive a stopped owner's attempt; retain its task and group definitions.

    The caller must confirm that the owner process has exited. No process is
    signalled, no model is run, and no generation parameter is modified here.
    Restarted RFD4 commands must use run_name_=task_id to avoid legacy shared
    completion markers; only that owner's unique marker can be moved here.
    """
    root = Path(root).absolute()
    model, owner = job["key"]
    for name in (model, owner):
        if not isinstance(name, str) or name in ("", ".", "..") or Path(name).name != name:
            raise ValueError("Model and owner must be single path components")
    tasks = [yaml.safe_load(Path(path).read_text()) for path in job["paths"]]
    identities = {(task["row"]["complex_id"], task.get("model", model)) for task in tasks}
    if not tasks or len(identities) != 1 or next(iter(identities))[1] != model:
        raise ValueError("One execution owner must contain one model and target")
    cid = tasks[0]["row"]["complex_id"]
    hotspots = sorted({task["row"]["hotspot_id"] for task in tasks})
    parent = root / "archive" / model / owner
    with _analysis_lock(root, model):
        for path in _journals(root, model):
            pending = yaml.safe_load(path.read_text())
            if pending["status"] == "pending":
                _execute(root, path)
                if pending["task_id"] == owner:
                    return path.parent
        previous = sorted(parent.glob("attempt-*/journal.yaml"))
        moves = _owned_moves(root, job, tasks)
        if previous and not moves:
            return previous[-1].parent
        # A crash before publishing the journal cannot have moved any artifact.
        # Leave that empty reservation behind and choose the next attempt number.
        reserved = [int(path.name.split("-", 1)[1]) for path in parent.glob("attempt-*")
                    if path.is_dir() and re.fullmatch(r"attempt-\d+", path.name)]
        number = max(reserved + [0]) + 1
        attempt = parent / f"attempt-{number:04d}"
        work = Path(job["work"])
        snapshots = [*map(Path, job["paths"]), work / "hotspot_groups.yaml", work / "input.yaml",
                     root / "settings.yaml", root / "run.yaml"]
        if model == "rfd4":
            command = tasks[0]["command"]
            marker = _rfd4_completion_marker(command)
            if marker is not None and _rfd4_completion_marker(command, owner=owner) is None:
                # Legacy run names share a parent-level skip marker across shards.
                # Preserve evidence, but leave it for siblings. The caller assigns
                # run_name_=task_id before restarting this owner.
                snapshots.append(marker)
        snapshots = sorted({_relative(root, path) for path in snapshots if path.exists()})
        destination = analysis_root(root) / cid
        prune = []
        invalidated = []
        for task in tasks:
            if not task["row"].get("run_root"):
                directory = destination / task["row"]["hotspot_id"]
                if directory.exists():
                    moves.append(directory)
        if all(task["row"].get("run_root") for task in tasks):
            prune = [{"path": _relative(root, destination / name), "hotspots": hotspots}
                     for name in DETAIL_TABLES if (destination / name).exists()]
        for path in [*(destination / name for name in TARGET_AGGREGATES),
                     destination.parent / "coverage.csv", destination.parent / "recall.csv"]:
            if path.exists():
                invalidated.append(_relative(root, path))
        journal = dict(status="pending", model=model, task_id=owner, reason=reason,
                       created_at=datetime.now(timezone.utc).isoformat(), record=dict(record or {}),
                       snapshots=snapshots, moves=[_relative(root, path) for path in _minimal_paths(moves)],
                       prune=prune, invalidate=invalidated)
        attempt.mkdir(parents=True, exist_ok=False)
        journal_path = attempt / "journal.yaml"
        _save(journal_path, journal)
        _execute(root, journal_path)
        return attempt
