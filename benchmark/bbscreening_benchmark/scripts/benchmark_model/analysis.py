"""Analyze generated backbones and summarize native-reference coverage."""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import fcntl
import glob
from pathlib import Path
import re

import numpy as np
import yaml

from benchmark_common import (STANDARD_AA3_TO_AA1, read_structure, backbone_residues, analysis_root, backbone,
                    get_peptide_length, group_hotspots, heavy_xyz, inputs_root, model_mapping,
                    read_csv, read_hotspots, read_run_settings, retained_indices, run_root, write_csv, write_yaml)
from reference import native_runs, reference_data, residues


def align_peptide(generated, reference, peptide):
    moving, fixed = generated.reshape(-1, 3), reference.reshape(-1, 3)
    if moving.shape != fixed.shape:
        raise ValueError("Generated receptor length differs from the reference")
    center, target = moving.mean(0), fixed.mean(0)
    u, _, v = np.linalg.svd((moving - center).T @ (fixed - target))
    correction = np.diag([1.0, 1.0, np.linalg.det(u @ v)])
    rotation = u @ correction @ v
    receptor_rmsd = float(np.sqrt(np.mean(np.sum(((moving - center) @ rotation + target - fixed) ** 2, axis=-1))))
    return (peptide - center) @ rotation + target, receptor_rmsd


def sample_backbone(path, row, native_receptor, *, peptide_length, mapping=None, allow_unknown=False,
                    return_diffused_receptor=False):
    model = read_structure(path)[0]
    amino_acids = {**STANDARD_AA3_TO_AA1, **({"UNK": "X"} if allow_unknown else {})}
    if row.get("reference_json"):
        if mapping is None:
            mapping = read_csv(row["model_residue_mapping"])
        output = {(chain.name, residue.seqid.num, str(residue.seqid.icode).strip()): residue
                  for chain in model for residue in residues(chain)}
        keys = [(item["output_chain"], int(item["output_residue"]), item["output_insertion_code"])
                for item in mapping]
        receptor = [output[key] for key in keys]
        if "".join(STANDARD_AA3_TO_AA1[residue.name] for residue in receptor) != row["receptor_sequence"]:
            raise ValueError("Mapped output receptor sequence differs from the prepared target")
        retained = set(keys)
        generated = [(key, residue) for key, residue in output.items() if key not in retained]
        pep_chains = {key[0] for key, _ in generated}
        if len(pep_chains) != 1:
            raise ValueError("Expected one generated peptide chain")
        if len(generated) != peptide_length:
            raise ValueError(f"Generated peptide length is not {peptide_length}")
        raw_peptide = backbone([residue for _, residue in generated])
        peptide, error = align_peptide(backbone(receptor), native_receptor, raw_peptide)
        seq = "".join(amino_acids[residue.name] for _, residue in generated)
        if return_diffused_receptor:
            pep_chain = next(iter(pep_chains))
            rec_chains = [chain for chain in model if chain.name != pep_chain]
            return peptide, error, seq, raw_peptide, rec_chains
        return peptide, error, seq
    nonempty = [(c, backbone_residues(c, allow_unknown=allow_unknown)) for c in model]
    nonempty = [(c, res) for c, res in nonempty if res]
    chains = [res for _, res in nonempty]
    sequences = ["".join(amino_acids[r.name] for r in c) for c in chains]
    if len(chains) != 2 or sequences.count(row["receptor_sequence"]) != 1:
        raise ValueError("Expected unchanged receptor sequence and one generated peptide")
    rec = sequences.index(row["receptor_sequence"])
    if len(chains[1 - rec]) != peptide_length:
        raise ValueError(f"Generated peptide length is not {peptide_length}")
    receptor = chains[rec]
    if row.get("model_residue_mapping"):
        if mapping is None:
            mapping = read_csv(row["model_residue_mapping"])
        if [int(r["source_index"]) - 1 for r in mapping] != retained_indices(row):
            raise ValueError("Model residue mapping differs from the native retained positions")
        output = {(chain.name, r.seqid.num, str(r.seqid.icode).strip()): r
                  for chain in model for r in backbone_residues(chain, allow_unknown=allow_unknown)}
        receptor = [output[(r["output_chain"], int(r["output_residue"]), r["output_insertion_code"])]
                    for r in mapping]
        if "".join(STANDARD_AA3_TO_AA1[r.name] for r in receptor) != row["receptor_sequence"]:
            raise ValueError("Mapped output receptor sequence differs from the reference")
    raw_peptide = backbone(chains[1 - rec])
    peptide, error = align_peptide(backbone(receptor), native_receptor, raw_peptide)
    if return_diffused_receptor:
        pep_chain_name = nonempty[1 - rec][0].name
        rec_chains = [chain for chain in model if chain.name != pep_chain_name]
        return peptide, error, sequences[1 - rec], raw_peptide, rec_chains
    return peptide, error, sequences[1 - rec]


def five_mer_rmsds(native_windows, generated):
    """Compare forward five-residue windows in the shared receptor frame."""
    best = np.full(len(native_windows), np.inf)
    if len(native_windows):
        for start in range(len(generated) - 4):
            errors = np.sqrt(np.mean(np.sum(
                (native_windows - generated[start:start + 5]) ** 2, axis=-1), axis=(1, 2)))
            np.minimum(best, errors, out=best)
    return best


def window_statistics(matrix, windows, prefix, threshold):
    selected = matrix[:prefix]
    return [{"window_id": window["window_id"], "prefix": prefix, "threshold_A": threshold,
             "best_rmsd_A": float(selected[:, i].min()) if np.isfinite(selected[:, i]).any() else "",
             "hit_count": int(np.sum(selected[:, i] < threshold))}
            for i, window in enumerate(windows)]


def subsegment_errors(errors, edges=None):
    """Best worst-residue error for a monotonic run covering each native position."""
    generated_length, native_length = errors.shape
    result = np.full((generated_length, native_length), np.inf)
    errors = np.where(np.isfinite(errors), errors, np.inf)
    if edges is not None:
        for length in range(1, min(generated_length, native_length) + 1):
            for indices in native_runs(native_length, edges, length):
                for start in range(generated_length - length + 1):
                    worst = max(errors[start + offset, index] for offset, index in enumerate(indices))
                    result[length - 1, indices] = np.minimum(result[length - 1, indices], worst)
        return result
    for length in range(1, min(generated_length, native_length) + 1):
        starts = native_length - length + 1
        for generated_start in range(generated_length - length + 1):
            worst = np.maximum.reduce([
                errors[generated_start + offset, offset:offset + starts]
                for offset in range(length)])
            for offset in range(length):
                target = result[length - 1, offset:offset + starts]
                np.minimum(target, worst, out=target)
    return result


def native_residue_records(row, receptor=None, peptide=None, cutoff=5.0):
    if row.get("reference_json"):
        return reference_data(row["reference_json"])["peptide_records"]
    if receptor is None or peptide is None:
        reference = read_structure(row["pdb_path"])[0]
        receptor = backbone_residues(reference[row["receptor_chain"]])
        peptide = backbone_residues(reference[row["peptide_chain"]])
    receptor_xyz = heavy_xyz(receptor)
    records = []
    for index, residue in enumerate(peptide, 1):
        distance = float(np.sqrt(np.min(np.sum(
            (heavy_xyz([residue])[:, None] - receptor_xyz[None]) ** 2, axis=-1))))
        records.append({"complex_id": row["complex_id"], "native_index": index,
                        "chain": row["peptide_chain"], "source_residue": residue.seqid.num,
                        "source_insertion_code": str(residue.seqid.icode).strip(),
                        "amino_acid": STANDARD_AA3_TO_AA1[residue.name], "distance_A": distance,
                        "is_interface": distance < cutoff})
    return records


def write_task_table(destination, row, name, records, fields=None):
    """Replace this hotspot's rows; callers serialize analysis with the model lock."""
    if not row.get("run_root"):
        write_csv(destination / name, records, fields)
        return
    if name in ("window_recall.csv", "residue_coverage.csv"):
        name = "hotspot_" + name
    path = destination / name
    incoming = [{"hotspot_id": row["hotspot_id"], **record} for record in records]
    previous = read_csv(path) if path.exists() else []
    merged, inserted = [], False
    for record in previous:
        if record["hotspot_id"] == row["hotspot_id"]:
            if not inserted:
                merged.extend(incoming)
                inserted = True
        else:
            merged.append(record)
    if not inserted:
        merged.extend(incoming)
    fields = list(dict.fromkeys(["hotspot_id", *(fields or (list(records[0]) if records else [])),
                                 *(key for record in previous[:1] for key in record)]))
    temporary = path.with_name(".tmp." + path.name)
    write_csv(temporary, merged, fields)
    temporary.replace(path)


def task_tables(destination, sites, name):
    if sites[0].get("run_root"):
        if name in ("window_recall.csv", "residue_coverage.csv"):
            name = "hotspot_" + name
        path = destination / name
        tables = defaultdict(list)
        if path.exists():
            for record in read_csv(path):
                tables[record["hotspot_id"]].append(record)
        return tables
    return {site["hotspot_id"]: read_csv(path) if path.exists() else []
            for site in sites for path in [destination / site["hotspot_id"] / name]}


def analysis_prefixes(config):
    samples = config.get("samples_per_hotspot", 100)
    return sorted({prefix for prefix in config.get("prefixes", []) if 0 < prefix <= samples} | {samples})


def write_task_coverage(destination, row, config, residues, errors, samples):
    columns = [f"best_run{length}_max_rmsd_A" for length in range(1, 6)]
    evidence = [{"sample_index": sample["sample_index"], "native_index": residue["native_index"],
                 **{name: float(errors[index, length, position]) for length, name in enumerate(columns)}}
                for index, sample in enumerate(samples) if sample["status"] == "ok"
                for position, residue in enumerate(residues)]
    write_task_table(destination, row, "sample_residue_rmsd.csv.gz", evidence,
              ["sample_index", "native_index", *columns])
    statistics = []
    for prefix in analysis_prefixes(config):
        output_count = sum(s["status"] != "missing" for s in samples[:prefix])
        valid_count = sum(s["status"] == "ok" for s in samples[:prefix])
        best = errors[:prefix].min(axis=0)
        for threshold in config["recall_thresholds_A"]:
            hits = (errors[:prefix] < threshold).sum(axis=0)
            for length in range(1, 6):
                for position, residue in enumerate(residues):
                    value = best[length - 1, position]
                    statistics.append({**residue, "hotspot_id": row["hotspot_id"],
                                       "prefix": prefix, "threshold_A": threshold, "min_run_length": length,
                                       "best_max_residue_rmsd_A": float(value) if np.isfinite(value) else "",
                                       "covered": bool(hits[length - 1, position]),
                                       "hit_count": int(hits[length - 1, position]),
                                       "output_count": output_count, "valid_count": valid_count})
    write_task_table(destination, row, "residue_coverage.csv", statistics)


def analyze_task(task_path, model_returncode=0, *, coverage_only=False, summarize=True):
    task = yaml.safe_load(Path(task_path).read_text())
    row = task["row"]
    root = run_root(row)
    # Saved tasks may still name the old final directory after a delivery migration.
    destination = analysis_root(root) / row["complex_id"]
    if not row.get("run_root"):
        destination /= row["hotspot_id"]
    destination.mkdir(parents=True, exist_ok=True)
    config = read_run_settings(root)
    peptide_length = get_peptide_length(config)
    sample_count = config.get("samples_per_hotspot", 100)
    windows = [w for w in read_csv(inputs_root(root) / "native_windows.csv") if w["complex_id"] == row["complex_id"]]
    edges = None
    if row.get("reference_json"):
        with np.load(row["reference_npz"]) as arrays:
            receptor, peptide = arrays["receptor"], arrays["peptide"]
        edges = reference_data(row["reference_json"])["peptide_edges"]
        records = native_residue_records(row)
        native = np.asarray([peptide[[int(index) for index in window["indices"].split(";")]]
                             for window in windows])
    else:
        reference = read_structure(row["pdb_path"])[0]
        receptor_residues = backbone_residues(reference[row["receptor_chain"]])
        peptide_residues = backbone_residues(reference[row["peptide_chain"]])
        receptor = backbone([receptor_residues[i] for i in retained_indices(row)])
        peptide = backbone(peptide_residues)
        records = native_residue_records(row, receptor_residues, peptide_residues,
                                        config.get("native_interface_cutoff_A", 5.0))
        native = np.asarray([peptide[int(w["start_index"]) - 1:int(w["end_index"])] for w in windows])
    files = {}
    previous = read_csv(destination / "samples.csv") if coverage_only else None
    if coverage_only and row.get("run_root"):
        previous = [r for r in previous if r["hotspot_id"] == row["hotspot_id"]]
    paths = ([s["generated_path"] for s in previous if s["status"] != "missing"]
             if coverage_only else glob.glob(task["generated_glob"], recursive=True))
    for path in paths:
        match = re.fullmatch(task["sample_regex"], Path(path).name)
        if match is None:
            continue
        index = int(match[1]) - int(task.get("sample_offset", 0))
        if not 0 <= index < sample_count or index in files:
            raise ValueError(f"Duplicate or out-of-budget sample: {path}")
        files[index] = path
    matrix = np.full((sample_count, len(windows)), np.inf)
    residue_errors = np.full((sample_count, 5, len(peptide)), np.inf)
    samples, pairs = [], []
    for index in range(sample_count):
        sample = {"sample_index": index, "status": "missing", "generated_path": files.get(index, ""),
                  "sequence": "", "receptor_rmsd_A": "", "best_rmsd_A": "", "best_window_id": "", "error": ""}
        if coverage_only:
            sample = dict(previous[index])
            if int(sample["sample_index"]) != index:
                raise ValueError(f"Saved samples must preserve slots 0..{sample_count - 1}")
        if index in files and (not coverage_only or sample["status"] == "ok"):
            try:
                xyz, receptor_rmsd, sequence = sample_backbone(
                    files[index], row, receptor, peptide_length=peptide_length)
                local_errors = np.sqrt(np.mean(np.sum(
                    (xyz[:, None] - peptide[None]) ** 2, axis=-1), axis=-1))
                run_errors = subsegment_errors(local_errors, edges)[:5]
                residue_errors[index, :len(run_errors)] = run_errors
                if coverage_only:
                    samples.append(sample)
                    continue
                matrix[index] = five_mer_rmsds(native, xyz)
                sample.update(status="ok", sequence=sequence, receptor_rmsd_A=receptor_rmsd)
                if np.isfinite(matrix[index]).any():
                    best = int(np.argmin(matrix[index]))
                    sample.update(best_rmsd_A=float(matrix[index, best]), best_window_id=windows[best]["window_id"])
                pairs.extend({"sample_index": index, "window_id": window["window_id"],
                              "rmsd_A": float(matrix[index, w]) if peptide_length >= 5 else "",
                              **{f"recalled_{label}": bool(matrix[index, w] < threshold) if peptide_length >= 5 else ""
                                 for label, threshold in (("2p5", 2.5), ("2p0", 2), ("1p5", 1.5), ("1p0", 1))}}
                             for w, window in enumerate(windows))
            except Exception as error:
                if coverage_only:
                    raise ValueError(f"Previously valid sample cannot be reanalyzed: {files[index]}") from error
                sample.update(status="invalid", error=f"{type(error).__name__}: {error}")
                residue_errors[index] = np.inf
        samples.append(sample)
    write_task_coverage(destination, row, config, records, residue_errors, samples)
    if coverage_only:
        if summarize:
            summarize_coverage(root, task["model"], row["complex_id"])
        return dict(Counter(s["status"] for s in samples))
    statistics = []
    for prefix in analysis_prefixes(config):
        for threshold in config["recall_thresholds_A"]:
            for stats in window_statistics(matrix, windows, prefix, threshold):
                stats.update(hotspot_id=row["hotspot_id"], output_count=sum(i < prefix for i in files),
                             valid_count=sum(s["status"] == "ok" for s in samples[:prefix]))
                statistics.append(stats)
    write_task_table(destination, row, "samples.csv", samples)
    write_task_table(destination, row, "sample_window_rmsd.csv.gz", pairs,
              ["sample_index", "window_id", "rmsd_A", "recalled_2p5", "recalled_2p0", "recalled_1p5", "recalled_1p0"])
    write_task_table(destination, row, "window_recall.csv", statistics)
    counts = dict(Counter(s["status"] for s in samples))
    write_yaml(Path(task.get("summary_path", destination / "summary.yaml")), {"model_returncode": model_returncode, "sample_counts": counts,
               "status": "complete_budget" if len(files) == sample_count and model_returncode == 0 else "partial_budget"})
    if summarize:
        summarize_model(root, task["model"], row["complex_id"])
        summarize_coverage(root, task["model"], row["complex_id"])
    print(yaml.safe_dump({"task": str(task_path), "sample_counts": counts}, sort_keys=False))
    return counts


def summarize_coverage(root, model, complex_id, *, update_model=True, native_records=None):
    root = Path(root)
    config = read_run_settings(root)
    sites = group_hotspots(model_mapping(root, model),
                           run_root=root if config.get("inputs_dir") else None)[complex_id]
    model_dir = analysis_root(root)
    destination = model_dir / complex_id
    if native_records is None:
        native_records = native_residue_records(sites[0], cutoff=config.get("native_interface_cutoff_A", 5.0))
    residues = native_records
    aggregate = defaultdict(list)
    completed, analyzed = 0, 0
    tables = task_tables(destination, sites, "residue_coverage.csv")
    for site in sites:
        records = tables.get(site["hotspot_id"], [])
        if not records:
            continue
        analyzed += 1
        for r in records:
            aggregate[(int(r["native_index"]), int(r["prefix"]),
                       float(r["threshold_A"]), int(r["min_run_length"]))].append(r)
        summary_path = (root / "_work" / model / complex_id / f"{site['hotspot_id']}.summary.yaml"
                        if site.get("run_root") else destination / site["hotspot_id"] / "summary.yaml")
        summary = yaml.safe_load(summary_path.read_text()) if summary_path.exists() else {}
        completed += summary.get("status") == "complete_budget"
    rows, coverage = [], []
    for prefix in analysis_prefixes(config):
        for threshold in config["recall_thresholds_A"]:
            for length in range(1, 6):
                current = []
                for residue in residues:
                    matches = aggregate[(residue["native_index"], prefix, threshold, length)]
                    best = [float(r["best_max_residue_rmsd_A"]) for r in matches
                            if r["best_max_residue_rmsd_A"]]
                    count = sum(int(r["hit_count"]) for r in matches)
                    current.append({**residue, "prefix": prefix, "threshold_A": threshold,
                                    "min_run_length": length, "best_max_residue_rmsd_A": min(best) if best else "",
                                    "covered": count > 0, "hit_count": count,
                                    "hotspot_count": sum(int(r["hit_count"]) > 0 for r in matches),
                                    "planned_samples": len(sites) * prefix,
                                    "output_count": sum(int(r["output_count"]) for r in matches),
                                    "valid_count": sum(int(r["valid_count"]) for r in matches)})
                rows.extend(current)
                interface = [r for r in current if r["is_interface"]]
                covered = sum(r["covered"] for r in interface)
                coverage.append({"complex_id": complex_id, "prefix": prefix, "threshold_A": threshold,
                                 "min_run_length": length, "interface_residues": len(interface),
                                 "covered_interface_residues": covered,
                                 "interface_coverage": covered / len(interface) if interface else "",
                                 "native_residues": len(current),
                                 "covered_native_residues": sum(r["covered"] for r in current),
                                 "hotspots": len(sites), "analyzed_hotspots": analyzed,
                                 "complete_budget": completed == len(sites),
                                 **{k: current[0][k] for k in ("planned_samples", "output_count", "valid_count")}})
    write_csv(destination / "residue_coverage.csv", rows)
    temporary = destination / "coverage.csv.tmp"
    write_csv(temporary, coverage)
    temporary.replace(destination / "coverage.csv")
    if update_model:
        summarize_model_coverage(root, model)


def summarize_model_coverage(root, model):
    root = Path(root)
    config = read_run_settings(root)
    groups = group_hotspots(model_mapping(root, model),
                            run_root=root if config.get("inputs_dir") else None)
    model_dir = analysis_root(root)
    # Draining generation and CPU reanalysis can finish different complexes together.
    with (root / "_work" / model / "coverage.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cases = []
        for cid in groups:
            path = model_dir / cid / "coverage.csv"
            if path.exists():
                cases.extend(read_csv(path))
        rows = []
        for scope in ("complete_budget", "partial_budget"):
            for prefix in analysis_prefixes(config):
                for threshold in config["recall_thresholds_A"]:
                    for length in range(1, 6):
                        values = [r for r in cases if int(r["prefix"]) == prefix
                                  and float(r["threshold_A"]) == threshold and int(r["min_run_length"]) == length
                                  and (r["complete_budget"] == "True") == (scope == "complete_budget")
                                  and int(r["output_count"]) > 0]
                        count = sum(int(r["interface_residues"]) for r in values)
                        covered = sum(int(r["covered_interface_residues"]) for r in values)
                        rows.append({"model": model, "scope": scope, "prefix": prefix, "threshold_A": threshold,
                                     "min_run_length": length, "complexes": len(groups), "included_complexes": len(values),
                                     "interface_residues": count, "covered_interface_residues": covered,
                                     "macro_coverage": (sum(float(r["interface_coverage"]) for r in values) / len(values)
                                                        if values and all(r["interface_coverage"] for r in values) else ""),
                                     "micro_coverage": covered / count if count else "",
                                     "fully_covered_complexes": sum(0 < int(r["interface_residues"]) == int(r["covered_interface_residues"])
                                                                    for r in values),
                                     **{k: sum(int(r[k]) for r in values)
                                        for k in ("planned_samples", "output_count", "valid_count")}})
        temporary = model_dir / "coverage.csv.tmp"
        write_csv(temporary, rows)
        temporary.replace(model_dir / "coverage.csv")


def summarize_model(root, model, complex_id):
    """Rebuild one complex from task tables; repeated analysis cannot double count."""
    root = Path(root)
    config = read_run_settings(root)
    sites = read_hotspots(model_mapping(root, model), run_root=root if config.get("inputs_dir") else None)
    windows = read_csv(inputs_root(root) / "native_windows.csv")
    window_applicable = get_peptide_length(config) >= 5
    model_dir = analysis_root(root)
    selected_sites = [s for s in sites if s["complex_id"] == complex_id]
    selected_windows = [w for w in windows if w["complex_id"] == complex_id]
    aggregate = defaultdict(list)
    tables = task_tables(model_dir / complex_id, selected_sites, "window_recall.csv")
    for site in selected_sites:
        for r in tables.get(site["hotspot_id"], []):
            aggregate[(r["window_id"], int(r["prefix"]), float(r["threshold_A"]))].append(r)
    samples = []
    if not selected_windows:
        tables = task_tables(model_dir / complex_id, selected_sites, "samples.csv")
        samples = [r for site in selected_sites for r in tables.get(site["hotspot_id"], [])]
    rows, recalls = [], []
    for prefix in analysis_prefixes(config):
        for threshold in config["recall_thresholds_A"]:
            current = []
            for window in selected_windows:
                matches = aggregate[(window["window_id"], prefix, threshold)]
                best = [float(r["best_rmsd_A"]) for r in matches if r["best_rmsd_A"]]
                count = sum(int(r["hit_count"]) for r in matches)
                result = {"complex_id": complex_id, "window_id": window["window_id"], "prefix": prefix,
                          "threshold_A": threshold, "best_rmsd_A": min(best) if best else "",
                          "recalled": (count > 0) if window_applicable else "",
                          "hit_count": count, "hotspot_count": sum(int(r["hit_count"]) > 0 for r in matches),
                          "planned_samples": len(selected_sites) * prefix,
                          "output_count": sum(int(r["output_count"]) for r in matches),
                          "valid_count": sum(int(r["valid_count"]) for r in matches)}
                current.append(result)
            rows.extend(current)
            counts = current[0] if current else {
                "output_count": sum(int(r["sample_index"]) < prefix and r["status"] != "missing" for r in samples),
                "valid_count": sum(int(r["sample_index"]) < prefix and r["status"] == "ok" for r in samples)}
            recovered = sum(r["recalled"] is True for r in current)
            recalls.append({"complex_id": complex_id, "prefix": prefix, "threshold_A": threshold,
                            "windows": len(current), "recovered_windows": recovered,
                            "recall": recovered / len(current) if window_applicable and current else "",
                            "planned_samples": len(selected_sites) * prefix, "output_count": counts["output_count"],
                            "valid_count": counts["valid_count"]})
    window_fields = ("complex_id window_id prefix threshold_A best_rmsd_A recalled hit_count hotspot_count "
                     "planned_samples output_count valid_count").split()
    write_csv(model_dir / complex_id / "window_recall.csv", rows, window_fields)
    write_csv(model_dir / complex_id / "recall.csv", recalls)
    completed = {}
    case_ids = list(dict.fromkeys(s["complex_id"] for s in sites))
    for cid in case_ids:
        path = model_dir / cid / "recall.csv"
        if path.exists():
            completed[cid] = read_csv(path)
    all_rows, total_windows = [], len(windows)
    macro_applicable = window_applicable and set(case_ids).issubset(w["complex_id"] for w in windows)
    for prefix in analysis_prefixes(config):
        for threshold in config["recall_thresholds_A"]:
            values = [r for case in completed.values() for r in case
                      if int(r["prefix"]) == prefix and float(r["threshold_A"]) == threshold]
            all_rows.append({"model": model, "prefix": prefix, "threshold_A": threshold,
                             "complexes": len(case_ids), "analyzed_complexes": len(values),
                             "windows": total_windows, "recovered_windows": sum(int(r["recovered_windows"]) for r in values),
                             "macro_recall": sum(float(r["recall"]) for r in values) / len(case_ids) if macro_applicable else "",
                             "micro_recall": (sum(int(r["recovered_windows"]) for r in values) / total_windows
                                              if window_applicable and total_windows else ""),
                             "planned_samples": len(sites) * prefix,
                             "output_count": sum(int(r["output_count"]) for r in values),
                             "valid_count": sum(int(r["valid_count"]) for r in values),
                             "scope_status": "complete" if sum(int(r["output_count"]) for r in values) == len(sites) * prefix else "partial"})
    write_csv(model_dir / "recall.csv", all_rows)


def analyze_tasks(task_paths, model_returncode=0):
    tasks = [(Path(path), yaml.safe_load(Path(path).read_text())) for path in task_paths]
    complexes = {(run_root(task["row"]), task["model"], task["row"]["complex_id"])
                 for _, task in tasks}
    # Legacy RFD shell scripts may already hold analysis.lock.
    lock_paths = {root / "_work" / model / "analysis_tables.lock" for root, model, _ in complexes}
    with ExitStack() as locks:
        for path in sorted(lock_paths):
            lock = locks.enter_context(path.open("a"))
            fcntl.flock(lock, fcntl.LOCK_EX)
        for path, _ in tasks:
            analyze_task(path, model_returncode, summarize=False)
        for root, model, complex_id in sorted(complexes):
            summarize_model(root, model, complex_id)
            summarize_coverage(root, model, complex_id)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analyze", nargs="+", type=Path, required=True)
    parser.add_argument("--model-returncode", type=int, default=0)
    args = parser.parse_args()
    analyze_tasks(args.analyze, args.model_returncode)
