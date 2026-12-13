"""Measure complete per-sample native-window RMSD in the receptor frame."""

import fnmatch
import glob
import json
from pathlib import Path
import re

import numpy as np
import yaml

import analysis
import benchmark_common as common
from reference import native_runs, reference_data


def reference_windows(peptide_length, edges, generated_length, records):
    """Enumerate all directed native runs, including non-interface windows."""
    maximum = min(peptide_length, generated_length)
    if maximum < 1 or len(edges) != peptide_length or len(records) != peptide_length:
        raise ValueError("Reference lengths and topology must agree")
    runs = [(length, indices) for length in range(1, maximum + 1)
            for indices in native_runs(peptide_length, edges, length)]
    indices = np.full((len(runs), maximum), -1, dtype=np.int32)
    interface = np.asarray([r["is_interface"] in (True, "True") for r in records])
    cid = records[0]["complex_id"]
    for i, (_, run) in enumerate(runs):
        indices[i, :len(run)] = run
    return {
        "window_id": np.asarray([f"{cid}:L{length}:start{run[0] + 1}" for length, run in runs]),
        "window_length": np.asarray([length for length, _ in runs], dtype=np.int16),
        "native_indices": indices,
        "interface_count": np.asarray([int(interface[run].sum()) for _, run in runs], dtype=np.int16),
    }


def _window_groups(windows):
    return [(int(length), np.flatnonzero(windows["window_length"] == length),
             windows["native_indices"][windows["window_length"] == length, :length])
            for length in np.unique(windows["window_length"])]


def whole_window_rmsds(native, generated, windows, *, groups=None):
    """Return whole-4L-atom minima and zero-based forward generated starts."""
    if (native.ndim != 3 or generated.ndim != 3 or native.shape[1:] != (4, 3)
            or generated.shape[1:] != (4, 3) or not np.isfinite(native).all()
            or not np.isfinite(generated).all()):
        raise ValueError("Backbones must contain finite N/CA/C/O coordinates")
    squared = np.mean(np.sum((generated[:, None] - native[None]) ** 2, axis=-1), axis=-1)
    best = np.full(len(windows["window_length"]), np.inf)
    starts = np.full(len(best), -1, dtype=np.int16)
    for length, positions, indices in groups if groups is not None else _window_groups(windows):
        if length > len(generated):
            continue
        candidates = np.zeros((len(generated) - length + 1, len(positions)))
        generated_starts = np.arange(len(candidates))[:, None]
        for offset in range(length):
            candidates += squared[generated_starts + offset, indices[None, :, offset]]
        selected = candidates.argmin(axis=0)
        best[positions] = np.sqrt(candidates[selected, np.arange(len(positions))] / length)
        starts[positions] = selected
    return best, starts


def _matches_path(parts, pattern):
    if not pattern:
        return not parts
    if pattern[0] == "**":
        return any(_matches_path(parts[n:], pattern[1:]) for n in range(len(parts) + 1))
    return bool(parts and fnmatch.fnmatchcase(parts[0], pattern[0])
                and _matches_path(parts[1:], pattern[1:]))


def sample_paths(tasks, sample_count):
    """Scan each raw target tree once and retain the task's glob/regex semantics."""
    trees, task_roots = {}, []
    for task in tasks:
        parts = Path(task["generated_glob"]).parts
        if "raw" in parts:
            root = Path(*parts[:parts.index("raw") + 1])
        else:
            stop = next((i for i, part in enumerate(parts) if glob.has_magic(part)), len(parts) - 1)
            root = Path(*parts[:stop])
        task_roots.append(root)
        if root not in trees:
            trees[root] = [(path, path.relative_to(root).parts) for path in root.rglob("*")
                           if path.is_file() and not any(part.startswith(".")
                                                         for part in path.relative_to(root).parts)]
    results = []
    for task, root in zip(tasks, task_roots):
        pattern = Path(task["generated_glob"]).relative_to(root).parts
        expression = re.compile(task["sample_regex"])
        slots = {}
        for path, parts in trees[root]:
            match = expression.fullmatch(path.name)
            if match is None or not _matches_path(parts, pattern):
                continue
            index = int(match[1]) - int(task.get("sample_offset", 0))
            if not 0 <= index < sample_count or index in slots:
                raise ValueError(f"Duplicate or out-of-budget sample: {path}")
            slots[index] = str(path)
        results.append(slots)
    return results


def _reference(row, cutoff, *, model=None):
    if row.get("reference_json"):
        with np.load(row["reference_npz"], allow_pickle=False) as arrays:
            receptor, peptide = arrays["receptor"], arrays["peptide"]
        saved = reference_data(row["reference_json"])
        return receptor, peptide, saved["peptide_records"], saved["peptide_edges"]
    if model is None:
        model = common.read_structure(row["pdb_path"])[0]
    receptor = common.backbone_residues(model[row["receptor_chain"]])
    peptide = common.backbone_residues(model[row["peptide_chain"]])
    records = analysis.native_residue_records(row, receptor, peptide, cutoff)
    return (common.backbone([receptor[i] for i in common.retained_indices(row)]),
            common.backbone(peptide), records, [True] * (len(peptide) - 1) + [False])


def measure_target(task_paths, settings, *, filter_geometry=False):
    """Return a pickle-free NPZ bundle; missing/invalid samples retain their slots.

    Task paths select exactly one pool per hotspot, optionally across source runs.
    Array axes are hotspot, sample slot, native window; all indices are zero-based.
    The caller selects complete targets and writes the returned data.
    """
    if not task_paths:
        raise ValueError("At least one hotspot task is required")
    loaded = [(str(path), yaml.safe_load(Path(path).read_text())) for path in task_paths]
    loaded.sort(key=lambda pair: pair[1]["row"]["hotspot_id"])
    paths, tasks = zip(*loaded)
    identities = {(task["model"], task["row"]["complex_id"]) for task in tasks}
    hotspots = [task["row"]["hotspot_id"] for task in tasks]
    if len(identities) != 1 or len(hotspots) != len(set(hotspots)):
        raise ValueError("Tasks must have one target/model and unique hotspots")
    model, cid = next(iter(identities))
    length = common.get_peptide_length(settings)
    count = settings.get("samples_per_hotspot", 100)
    if type(count) is not int or count < 1:
        raise ValueError("samples_per_hotspot must be a positive integer")
    if filter_geometry:
        from geometric_filter import (THRESHOLDS, check_backbone, diffused_receptor_clash_data,
                                      receptor_clash_index, receptor_clash_source)
        clash_source = receptor_clash_source(model)
        use_diffused_receptor = clash_source == "diffused_output"
    else:
        clash_source = None
        use_diffused_receptor = False
    references, mappings, prepared = {}, {}, []
    for task in tasks:
        row = task["row"]
        key = tuple(row.get(field) for field in (
            "reference_npz", "reference_json", "pdb_path", "receptor_chain", "peptide_chain",
            "retained_ranges", "receptor_length", "receptor_sequence", "source_protein"))
        if key not in references:
            reference_model = (common.read_structure(row["pdb_path"])[0]
                               if filter_geometry and not use_diffused_receptor and row.get("pdb_path") else None)
            reference = _reference(row, settings.get("native_interface_cutoff_A", 5.0), model=reference_model)
            clash_index = (receptor_clash_index(row, reference_model, reference[0])
                           if filter_geometry and not use_diffused_receptor else None)
            references[key] = reference, clash_index
        reference, clash_index = references[key]
        if prepared and (not np.array_equal(reference[1], prepared[0][0][1])
                         or reference[2:] != prepared[0][0][2:]):
            raise ValueError("Hotspot tasks disagree on the native peptide reference")
        mapping_path = row.get("model_residue_mapping")
        if mapping_path and mapping_path not in mappings:
            mappings[mapping_path] = common.read_csv(mapping_path)
        prepared.append((reference, mappings.get(mapping_path), clash_index))
    _, native, records, edges = prepared[0][0]
    windows = reference_windows(len(native), edges, length, records)
    groups = _window_groups(windows)
    shape = (len(tasks), count)
    errors = np.full((*shape, len(windows["window_length"])), np.inf)
    starts = np.full(errors.shape, -1, dtype=np.int16)
    receptor_errors = np.full(shape, np.inf)
    statuses = [["missing"] * count for _ in tasks]
    messages = [[""] * count for _ in tasks]
    generated_paths = [[""] * count for _ in tasks]
    sequences = [[""] * count for _ in tasks]
    if filter_geometry:
        geometry_status = np.full(shape, "missing", dtype="U8")
        filter_rows = []
    for hi, (task, (reference, mapping, clash_index), slots) in enumerate(
            zip(tasks, prepared, sample_paths(tasks, count))):
        receptor = reference[0]
        for index, path in sorted(slots.items()):
            generated_paths[hi][index] = path
            if filter_geometry:
                report_start = len(filter_rows)
            try:
                if use_diffused_receptor:
                    xyz, fit, sequence, raw_xyz, diffused_chains = analysis.sample_backbone(
                        path, task["row"], receptor, peptide_length=length, mapping=mapping,
                        allow_unknown=True, return_diffused_receptor=True)
                else:
                    xyz, fit, sequence = analysis.sample_backbone(
                        path, task["row"], receptor, peptide_length=length, mapping=mapping,
                        allow_unknown=filter_geometry)
                if not np.isfinite(fit):
                    raise ValueError("Non-finite receptor alignment")
                receptor_errors[hi, index], sequences[hi][index] = fit, sequence
                if filter_geometry:
                    if use_diffused_receptor:
                        sample_clash = diffused_receptor_clash_data(diffused_chains, path)
                        violations = check_backbone(raw_xyz, receptor=sample_clash)
                    else:
                        violations = check_backbone(xyz, receptor=clash_index)
                    state = "filtered" if violations else "passed"
                    geometry_status[hi, index] = state
                    filter_rows.extend((hotspots[hi], index, state, name, value, allowed)
                                       for name, value, allowed in violations or [("", "", "")])
                    if violations:
                        statuses[hi][index] = "invalid"
                        messages[hi][index] = "Geometry filter: " + "; ".join(item[0] for item in violations)
                        continue
                values, witnesses = whole_window_rmsds(native, xyz, windows, groups=groups)
                errors[hi, index], starts[hi, index] = values, witnesses
                statuses[hi][index] = "ok"
            except Exception as error:
                statuses[hi][index] = "invalid"
                messages[hi][index] = f"{type(error).__name__}: {error}"
                if filter_geometry:
                    geometry_status[hi, index] = "invalid"
                    del filter_rows[report_start:]
                    filter_rows.append((hotspots[hi], index, "invalid", "Read_or_alignment_error",
                                        messages[hi][index], "Complete finite backbone and valid receptor mapping"))
    minima = errors.min(axis=(0, 1))
    metadata = {"complex_id": cid, "model": model, "generated_length": length,
                "index_base": 0, "atoms": list(common.BACKBONE), "settings": settings,
                "native_records": records, "peptide_edges": edges, "task_paths": list(paths),
                "task_rows": [task["row"] for task in tasks]}
    extra = {}
    if filter_geometry:
        receptor_desc = ("all non-water heavy atoms of the same diffused output receptor"
                         if use_diffused_receptor else
                         "all non-water heavy atoms of the full-length crystal reference receptor")
        metadata["geometry_filter"] = {
            "thresholds": THRESHOLDS, "allow_unknown": True, "receptor_source": clash_source,
            "scope": (f"Internal geometry of the complete generated linear peptide backbone and clashes of its "
                      f"N/CA/C/O atoms with {receptor_desc} "
                      f"at distances below {THRESHOLDS['receptor_vdw_fraction']:.2f} times the sum of van der Waals radii."),
        }
        extra = {"geometry_status": geometry_status, "filter_rows": np.asarray(filter_rows, dtype=str).reshape(-1, 6)}
    return {**windows, **extra, "rmsd_A": errors, "best_generated_start": starts,
            "receptor_rmsd_A": receptor_errors, "hotspot_id": np.asarray(hotspots),
            "sample_index": np.arange(count), "status": np.asarray(statuses),
            "error": np.asarray(messages), "generated_path": np.asarray(generated_paths),
            "sequence": np.asarray(sequences), "window_min_rmsd": minima,
            "residue_min_rmsd": minima[windows["window_length"] == 1],
            "metadata_json": np.asarray(json.dumps(metadata, default=str))}
