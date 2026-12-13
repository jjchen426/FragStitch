"""Measure complete targets explicitly and export compact cached benchmark results."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import json
import os
from pathlib import Path
import shutil

import numpy as np
import yaml

from benchmark_common import (MODELS, analysis_root, get_peptide_length, model_mapping,
                              read_csv, read_run_settings, retained_indices, write_csv)


RESIDUE = ["Position", "Residue", "Interface", "Min_RMSD_A"]
WINDOW = ["Length", "Start", "End", "Interface_residues", "Min_RMSD_A"]
COVERAGE = ["Target", "Interface_residues", "Coverage_1p0A_pct", "Coverage_1p5A_pct", "Coverage_2p0A_pct"]
RECALL = ["Target", "Length", "Recall_1p0A_pct", "Recall_1p5A_pct", "Recall_2p0A_pct", "Recall_2p5A_pct"]
WINDOW_COVERAGE = ["Target", "Length", "Coverage_1p0A_pct", "Coverage_1p5A_pct", "Coverage_2p0A_pct", "Coverage_2p5A_pct"]


def expected_targets(root, model):
    root = Path(root)
    if not (root / "_work" / model).is_dir() and not any((analysis_root(root)).glob("*/complete_rmsd.npz")):
        return {}
    settings = read_run_settings(root)
    models = [settings["model"]] if settings.get("model") else settings.get("models", MODELS)
    if model not in models:
        return {}
    path = model_mapping(root, model)
    groups = {}
    for row in read_csv(path) if path.exists() else []:
        groups.setdefault(row["complex_id"], {})[row["hotspot_id"]] = row
    return groups


def _replace_csv(path, rows, fields):
    temporary = path.with_name(path.name + ".tmp")
    write_csv(temporary, rows, fields)
    temporary.replace(path)


def _number(value):
    return float(value) if np.isfinite(value) else ""


def _percent(values, threshold):
    return 100 * float(np.count_nonzero(values < threshold)) / len(values) if len(values) else ""


_PARENTS = Path(__file__).resolve().parents
REPO_ROOT = _PARENTS[4] if len(_PARENTS) > 4 and (_PARENTS[4] / ".git").exists() else None


def _guard_final_publish(destination, allow_final_publish):
    if REPO_ROOT is None:
        return
    final_root = (REPO_ROOT / "final").resolve()
    resolved = Path(destination).expanduser().resolve()
    if (resolved == final_root or resolved.is_relative_to(final_root)) and not (
        allow_final_publish or os.environ.get("FRAGSTITCH_ALLOW_FINAL_PUBLISH") == "1"
    ):
        raise PermissionError(
            f"Refusing to publish inside repo final/ ({resolved}) without explicit "
            "--allow-final-publish or FRAGSTITCH_ALLOW_FINAL_PUBLISH=1"
        )


def export_final(root, destination=None, *, filtered=False, allow_final_publish=False):
    """Export cached complete targets; automatic callers never read raw structures."""
    root = Path(root)
    destination = Path(destination) if destination is not None else root / ("results/review/filtered" if filtered else "results/review")
    _guard_final_publish(destination, allow_final_publish)
    source = analysis_root(root)
    if filtered:
        from geometric_filter import (FILTER_FIELDS, SUMMARY_FIELDS, THRESHOLDS,
                                      receptor_clash_source, summary_rows)
        source = root / "results/analysis_filtered"
    caches = sorted(source.glob("*/complete_rmsd.npz"))
    if not caches:
        action = "geometric_filter.py RUN --model MODEL" if filtered else "--recompute"
        print(f"No compact RMSD caches in {source}; use {action} to prepare targets.", flush=True)
        return destination
    destination.mkdir(parents=True, exist_ok=True)
    work = root / "_work"
    work.mkdir(parents=True, exist_ok=True)
    with (work / "compact_export.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        settings = read_run_settings(root)
        audit = []
        filter_settings = None
        for model in MODELS:
            expected = expected_targets(root, model)
            coverage, recall, included = [], [], []
            filter_summary, window_coverage = [], []
            for cache in caches:
                with np.load(cache, allow_pickle=False) as bundle:
                    metadata = json.loads(str(bundle["metadata_json"]))
                    if metadata["model"] != model:
                        continue
                    cid = metadata["complex_id"]
                    target = destination / cid
                    if filtered:
                        recorded = metadata["geometry_filter"]["thresholds"]
                        if recorded != THRESHOLDS:
                            raise ValueError(f"Geometry thresholds changed; rerun geometric_filter.py for {root} --model {model}")
                        recorded_source = metadata["geometry_filter"].get("receptor_source", "reference_crystal")
                        if recorded_source != receptor_clash_source(model):
                            raise ValueError(
                                f"Receptor clash source changed ({recorded_source} -> {receptor_clash_source(model)}); "
                                f"rerun geometric_filter.py for {root} --model {model}"
                            )
                        filter_settings = recorded
                        if cid not in expected or not set(bundle["hotspot_id"]) <= set(expected[cid]):
                            raise ValueError(f"Filtered hotspot membership differs from current inputs: {cache}")
                        if np.all(bundle["geometry_status"] == "missing"):
                            continue
                        target.mkdir(parents=True, exist_ok=True)
                        _replace_csv(target / "filter.csv", [dict(zip(FILTER_FIELDS, row)) for row in bundle["filter_rows"]], FILTER_FIELDS)
                        filter_summary.extend(summary_rows(bundle, cid))
                    if not metadata.get("complete_budget"):
                        if filtered:
                            for name in ("residue_min_rmsd.csv", "window_min_rmsd.csv", "complete_rmsd.npz"):
                                (target / name).unlink(missing_ok=True)
                        continue
                    if cid not in expected or set(bundle["hotspot_id"].tolist()) != set(expected[cid]):
                        raise ValueError(f"Cached hotspot membership differs from current inputs: {cache}")
                    records = metadata["native_records"]
                    interface = np.asarray([r["is_interface"] in (True, "True") for r in records])
                    best_residue = bundle["residue_min_rmsd"]
                    best_window = bundle["window_min_rmsd"]
                    lengths, indices, counts = bundle["window_length"], bundle["native_indices"], bundle["interface_count"]
                    residue_rows = [{"Position": r["native_index"],
                                     "Residue": f"{r['chain']}:{r['source_residue']}{r.get('source_insertion_code', '')}:{r.get('resname', r['amino_acid'])}",
                                     "Interface": int(interface[i]), "Min_RMSD_A": _number(best_residue[i])}
                                    for i, r in enumerate(records)]
                    window_rows = [{"Length": int(length), "Start": int(indices[i, 0]) + 1,
                                    "End": int(indices[i, length - 1]) + 1,
                                    "Interface_residues": int(counts[i]), "Min_RMSD_A": _number(best_window[i])}
                                   for i, length in enumerate(lengths) if length >= 2]
                    target.mkdir(parents=True, exist_ok=True)
                    _replace_csv(target / "residue_min_rmsd.csv", residue_rows, RESIDUE)
                    _replace_csv(target / "window_min_rmsd.csv", window_rows, WINDOW)
                    output = target / "complete_rmsd.npz"
                    if not output.exists() or not os.path.samefile(cache, output):
                        temporary = output.with_name(output.name + ".tmp")
                        temporary.unlink(missing_ok=True)
                        try:
                            os.link(cache, temporary)
                        except OSError:
                            shutil.copyfile(cache, temporary)
                        temporary.replace(output)
                    coverage.append(dict(zip(COVERAGE, [cid, int(interface.sum()),
                        *[_percent(best_residue[interface], t) for t in (1.0, 1.5, 2.0)]])))
                    for length in sorted(set(lengths.tolist()) - {1}):
                        values = best_window[(lengths == length) & (counts > 0)]
                        recall.append(dict(zip(RECALL, [cid, length,
                            *[_percent(values, t) for t in (1.0, 1.5, 2.0, 2.5)]])))
                        if filtered:
                            fractions = []
                            for threshold in (1.0, 1.5, 2.0, 2.5):
                                matched = (lengths == length) & (best_window < threshold)
                                positions = np.unique(indices[matched, :length])
                                fractions.append(100 * float(interface[positions].sum()) / interface.sum()
                                                 if interface.any() else "")
                            window_coverage.append(dict(zip(WINDOW_COVERAGE, [cid, length, *fractions])))
                    included.append(cid)
            if included or (filtered and filter_summary):
                _replace_csv(destination / "coverage.csv", coverage, COVERAGE)
                _replace_csv(destination / "recall.csv", recall, RECALL)
                if filtered:
                    _replace_csv(destination / "window_coverage.csv", window_coverage, WINDOW_COVERAGE)
            if filtered and filter_summary:
                _replace_csv(destination / "filter_summary.csv", filter_summary, SUMMARY_FIELDS)
            if expected:
                missing = sorted(set(expected) - set(included))
                audit.append(f"| {model} | {len(included)} / {len(expected)} | {', '.join(missing) or '—'} |")
        lines = ["# 骨架覆盖与连续窗口召回", "",
                 f"来源运行：`{root}`。参考：{settings.get('reference_type', 'linear')}；生成长度：{get_peptide_length(settings)}；每热点样本数：{settings['samples_per_hotspot']}。", "",
                 "每靶点保留逐残基最小RMSD、连续窗口最小RMSD和完整NPZ记录；模型根目录保存覆盖率与召回率。全部CSV数值为每热点完整样本池的终点结果，比例单位为%。", "",
                 "GraphPad导入：coverage.csv用Target作行标签、所选阈值的Coverage列作Y；recall.csv先筛选Length，再用对应Recall列作Y。逐残基最小值可按Interface筛选；窗口最小值按Length和Interface_residues筛选。覆盖率与召回率使用0–100百分数。", "",
                 "逐残基默认阈值为1.5 Å，补充1和2 Å；整窗口默认阈值为2.5 Å，补充2、1.5和1 Å，均使用严格小于。受体N/CA/C/O拟合后，在同一坐标系计算肽主链RMSD。窗口按N→C对应，环肽仅沿已保存的主链连接跨末端。", "",
                 "覆盖率分母为天然界面残基数；窗口召回分母为相应长度且包含至少一个界面残基的连续窗口数。窗口CSV同时保留非界面窗口。Start/End为天然肽1起始位置，跨末端窗口可出现Start大于End。Residue保存原始链号、残基号、插入码和残基名。空值表示无有效匹配或分母为零。", "",
                 "仅纳入全部计划热点均完成完整预算且样本文件齐全的靶点；不可评价样本保留预算、状态及错误记录。NPZ保存全部样本的逐窗口RMSD、最优生成起点、天然拓扑、原始路径及参数；原始结构保存在来源运行。10/20/30/50/75/100采样点的五次随机重采样可从NPZ重新计算。", "",
                 "| Model | Complete / Expected | Omitted targets |", "| --- | ---: | --- |", *audit, ""]
        if filtered:
            lines[0] = "# 几何筛选后的骨架覆盖与连续窗口召回"
            lines[4] = "每个完整靶点保留逐残基最小RMSD、连续窗口最小RMSD、完整NPZ和filter.csv；模型根目录汇总覆盖率、窗口覆盖率、窗口召回率与筛选计数。全部比例为每热点原始样本预算下的终点结果，单位为%。"
            lines.extend([
                "## Geometry filter", "",
                "整条生成肽主链通过内部几何检查和受体冲突检查后才计算参考RMSD。RFD4 与 BoltzGen 逐一检查生成肽主链 N/CA/C/O 与同一扩散产物自带受体的全部非水重原子（含侧链）；初代 RFD（仅输出主链受体）对齐至完整晶体参考受体的全部非水重原子。"
                f"只要一对原子的距离严格小于两者范德华半径和的 {THRESHOLDS['receptor_vdw_fraction']:.2f} 倍，就过滤该样本。"
                "不合格及无法评价样本保留原预算槽位，RMSD记录为inf。主链完整的UNK也参与检查。", "",
                "filter.csv为每个passed样本保留一行，为filtered样本列出内部几何违规，并为每个发生受体冲突的肽原子保留距离与阈值之比最小的一对。"
                "Value为实测值，Allowed为允许范围。invalid记录读取或受体映射错误。样本数见filter_summary.csv。Sample为零起始样本槽位，原始文件路径见NPZ的generated_path。", "",
                "filter_summary.csv按靶点、热点汇报Generated、Passed、Geometry_failed及Invalid，满足Generated=Passed+Geometry_failed+Invalid。缺失文件不计入Generated；未完成预算的靶点只导出筛选明细，不进入覆盖率汇总。", "",
                "window_coverage.csv按合格连续窗口覆盖的天然界面残基并集计算比例，分母为全部天然界面残基；recall.csv继续按命中的连续窗口数量计算比例。", "",
                "筛选阈值在backbone_geometry.py的THRESHOLDS中定义，允许范围包含边界。修改阈值后需重新筛选，导出时核对缓存与当前阈值一致。", "",
                "```json", json.dumps(filter_settings, ensure_ascii=False, indent=2), "```", ""])
        temporary = destination / "README.md.tmp"
        temporary.write_text("\n".join(lines), encoding="utf-8")
        temporary.replace(destination / "README.md")
    return destination


def _complete_task(path):
    task = yaml.safe_load(path.read_text())
    summary_path = Path(task.get("summary_path", str(Path(task["results_dir"]) / "summary.yaml")))
    beside_task = path.with_name(path.name.replace(".task.yaml", ".summary.yaml"))
    if not summary_path.exists() and path.name.endswith(".task.yaml") and beside_task.exists():
        summary_path = beside_task
    summary = yaml.safe_load(summary_path.read_text()) if summary_path.exists() else {}
    return task, summary.get("status") == "complete_budget"


def _measure_target(root, model, cid, paths, settings):
    from compact_rmsd import measure_target
    bundle = measure_target(paths, settings)
    if np.any(bundle["status"] == "missing"):
        return f"Skipped {model}/{cid}: missing sample files"
    metadata = json.loads(str(bundle["metadata_json"]))
    metadata["complete_budget"] = True
    bundle["metadata_json"] = np.asarray(json.dumps(metadata, ensure_ascii=False))
    destination = analysis_root(root) / cid
    destination.mkdir(parents=True, exist_ok=True)
    temporary = destination / "complete_rmsd.npz.tmp"
    with temporary.open("wb") as handle:
        np.savez_compressed(handle, **bundle)
    temporary.replace(destination / "complete_rmsd.npz")
    return f"Cached {model}/{cid}"


def _validate_hotspot(row, reference, model, path):
    fields = ["receptor_sequence", "receptor_chain", "peptide_chain", "internal_residue",
              "source_residue", "source_insertion_code", "source_chain", "input_chain"]
    if model == "rfd4":
        fields.extend(["hotspot_rule", "hotspot_atoms"])
    for field in fields:
        if str(row.get(field, "")) != str(reference.get(field, "")):
            raise ValueError(f"Task hotspot definition differs from base inputs: {path}: {field}")
    if row.get("receptor_length") or reference.get("receptor_length"):
        if retained_indices(row) != retained_indices(reference):
            raise ValueError(f"Task receptor selection differs from base inputs: {path}")
    if json.loads(row.get("segments_json") or "[]") != json.loads(reference.get("segments_json") or "[]"):
        raise ValueError(f"Task receptor segments differ from base inputs: {path}")
    if row.get("reference_json") or reference.get("reference_json"):
        for field in ("reference_json", "reference_npz", "residue_mapping"):
            first, second = row.get(field), reference.get(field)
            if first == second:
                continue
            if not first or not second:
                raise ValueError(f"Task native reference differs from base inputs: {path}: {field}")
            if field == "reference_npz":
                with np.load(first, allow_pickle=False) as a, np.load(second, allow_pickle=False) as b:
                    equal = all(np.array_equal(a[key], b[key]) for key in ("receptor", "peptide"))
            elif field == "reference_json":
                a, b = json.loads(Path(first).read_text()), json.loads(Path(second).read_text())
                equal = all(a[key] == b[key] for key in ("segments", "peptide_records", "peptide_edges"))
            else:
                equal = read_csv(first) == read_csv(second)
            if not equal:
                raise ValueError(f"Task native reference differs from base inputs: {path}: {field}")


def complete_target_jobs(root, supplement_runs=()):
    """Collect complete expected hotspot sets without measuring or writing files."""
    root = Path(root)
    settings = read_run_settings(root)
    sources = [root, *map(Path, supplement_runs)]
    scientific_keys = ("reference_type", "seed", "peptide_length", "samples_per_hotspot",
                       "native_interface_cutoff_A", "hotspot_distance_max_A", "require_positive_receptor_sasa")
    for supplement in sources[1:]:
        other = read_run_settings(supplement)
        for key in scientific_keys:
            if settings.get(key) != other.get(key):
                raise ValueError(f"Supplement scientific condition differs: {supplement}: {key}")
    jobs = []
    for model in MODELS:
        expected = expected_targets(root, model)
        if not expected:
            continue
        selected = {}
        for source in sources:
            other = read_run_settings(source)
            paths = sorted((source / "_work" / model).glob("*/*.task.yaml"))
            if source != root and paths and settings.get(model) != other.get(model):
                raise ValueError(f"Supplement model parameters differ: {source}: {model}")
            for path in paths:
                task, complete = _complete_task(path)
                row = task["row"]
                cid, hotspot = row["complex_id"], row["hotspot_id"]
                if cid not in expected or hotspot not in expected[cid]:
                    raise ValueError(f"Task hotspot is outside the base input membership: {path}")
                reference = expected[cid][hotspot]
                _validate_hotspot(row, reference, model, path)
                if complete:
                    selected.setdefault((cid, hotspot), path)
        for cid, hotspots in expected.items():
            if all((cid, hotspot) in selected for hotspot in hotspots):
                jobs.append((root, model, cid, [selected[cid, h] for h in sorted(hotspots)], settings))
    return jobs


def recompute(root, *, supplement_runs=(), workers=1):
    """Measure complete expected hotspot sets without changing generation jobs."""
    jobs = complete_target_jobs(root, supplement_runs)
    if workers == 1:
        for job in jobs:
            print(_measure_target(*job), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            futures = [executor.submit(_measure_target, *job) for job in jobs]
            for future in as_completed(futures):
                print(future.result(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--destination", type=Path, help="Exact export directory; --filtered does not append a subdirectory")
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--supplement-run", type=Path, action="append", default=[])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--filtered", action="store_true", help="Export geometry-filtered caches to the exact --destination (default: RUN/results/review/filtered)")
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize exporting into repo final/")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.supplement_run and not args.recompute:
        parser.error("--supplement-run requires --recompute")
    if args.filtered and args.recompute:
        parser.error("Run geometric_filter.py on the run directory before exporting --filtered")
    if args.destination is not None:
        _guard_final_publish(args.destination, args.allow_final_publish)
    if args.recompute:
        recompute(args.run, supplement_runs=args.supplement_run, workers=args.workers)
    export_final(args.run, args.destination, filtered=args.filtered, allow_final_publish=args.allow_final_publish)
