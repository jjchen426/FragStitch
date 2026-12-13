"""Summarize saved geometry/recall evaluations and within-hotspot diversity."""

import argparse
from collections import defaultdict
import csv
from datetime import datetime
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
from table_io import read_csv

import numpy as np


def mean_pairwise_rmsd(backbones):
    """Mean pairwise atom RMSD in the saved receptor-aligned frame."""
    coordinates = np.asarray(backbones, dtype=float)
    if len(coordinates) < 2:
        return None
    flattened = coordinates.reshape(len(coordinates), -1)
    squared_norms = np.sum(flattened ** 2, axis=1)
    squared = squared_norms[:, None] + squared_norms[None, :] - 2 * flattened @ flattened.T
    distances = np.sqrt(np.maximum(squared, 0) / np.prod(coordinates.shape[1:-1]))
    return float(distances[np.triu_indices(len(coordinates), 1)].mean())


def number(value):
    return float(value) if value not in (None, "", "NA") else None


def average(values):
    values = [number(value) for value in values if number(value) is not None]
    return float(np.mean(values)) if values else None


def fraction(rows, numerator, denominator):
    selected = [row for row in rows if row.get(numerator, "") != "" and row.get(denominator, "") != ""]
    total = sum(float(row[denominator]) for row in selected)
    return 100 * sum(float(row[numerator]) for row in selected) / total if total else None


def receptor_summary(rows):
    rmsds = [float(row["receptor_backbone_rmsd_A"]) for row in rows if row.get("receptor_backbone_rmsd_A", "") != ""]
    return {"RecMedian_A": float(np.median(rmsds)) if rmsds else None,
            "RecP95_A": float(np.quantile(rmsds, .95)) if rmsds else None,
            "RecAbove1_pct": 100 * float(np.mean(np.asarray(rmsds) > 1.0)) if rmsds else None,
            "BondBad_pct": fraction(rows, "receptor_bond_violations", "receptor_bond_count")}


def canonical_summary(rows):
    return {prefix + kind.title() + "6s_pct": fraction(
        rows, f"{source}_canonical_{kind}_6sigma_outliers", f"{source}_canonical_{kind}_count")
        for prefix, source in (("Pep", "peptide"), ("Rec", "receptor")) for kind in ("bond", "angle")}


def formatted(value):
    if value is None or value == "":
        return "NA"
    return f"{value:.3f}".rstrip("0").rstrip(".") if isinstance(value, float) else str(value)


def write_table(output, name, rows):
    if not rows:
        return ""
    fields = list(rows[0])
    assert len(fields) <= 6
    rendered = [{key: formatted(row.get(key)) for key in fields} for row in rows]
    with (output / (name + ".csv")).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rendered)
    return "\n".join(["| " + " | ".join(fields) + " |", "| " + " | ".join(["---"] * len(fields)) + " |"]
                     + ["| " + " | ".join(row[key] for key in fields) + " |" for row in rendered])


def summarize(evaluation, output, run_path=None):
    settings = json.loads((evaluation / "evaluation_settings.json").read_text())
    targets = read_csv(evaluation / "target_summary.csv")
    samples = read_csv(evaluation / "sample_metrics.csv")
    grouped = defaultdict(list)
    for row in samples:
        grouped[(row["condition"], row["target"])].append(row)
    tables = {name: [] for name in ("condition_quality", "condition_receptor", "condition_canonical",
              "condition_canonical_coverage", "condition_diversity", "target_quality", "target_receptor",
              "target_canonical", "target_canonical_coverage", "target_diversity", "runtime")}
    diversity = defaultdict(list)
    for job in settings["jobs"]:
        condition, target, hotspot = job["condition"], job["target"], job["hotspot"]
        path = evaluation / "metrics" / condition / target / (hotspot + ".npz")
        with np.load(path, allow_pickle=False) as data:
            backbone = data["backbone_A"]
            valid = np.isfinite(backbone).all(axis=(1, 2, 3))
            passing = valid & data["full_backbone_pass"]
            row = dict(Condition=condition, TargetHotspot=f"{target}/{hotspot}", AllN=int(valid.sum()),
                       AllPair_A=mean_pairwise_rmsd(backbone[valid]), GeoN=int(passing.sum()),
                       GeoPair_A=mean_pairwise_rmsd(backbone[passing]))
        tables["target_diversity"].append(row)
        diversity[condition].append(row)
    for target in targets:
        condition, identity = target["condition"], target["target"]
        selected = grouped[(condition, identity)]
        tables["target_quality"].append(dict(Condition=condition, Target=identity,
            Hotspot=";".join(dict.fromkeys(row["hotspot"] for row in selected)),
            GeoPass_pct=number(target["geometry_pass_pct"]), FilteredL1_pct=number(target["peptide_geometry_interface_L1_pct"]), N=int(target["samples"])))
        tables["target_receptor"].append(dict(Condition=condition, Target=identity, **receptor_summary(selected)))
        tables["target_canonical"].append(dict(Condition=condition, Target=identity, **canonical_summary(selected)))
        tables["target_canonical_coverage"].append(dict(Condition=condition, Target=identity,
            CanonicalN=number(target["peptide_canonical_pass"]), Canonical_pct=number(target["peptide_canonical_pass_pct"]),
            CanonicalL1_pct=number(target["peptide_canonical_interface_L1_pct"]), N=int(target["samples"])))
    for condition in dict.fromkeys(row["condition"] for row in targets):
        selected = [row for row in targets if row["condition"] == condition]
        rows = [row for row in samples if row["condition"] == condition]
        first = selected[0]
        tables["condition_quality"].append(dict(Condition=condition, K=number(first["k"]) if condition != "RFD" else None,
            Sigma=number(first["sigma"]) if condition != "RFD" else None, Steps=int(first["steps"]),
            GeoPass_pct=average(row["geometry_pass_pct"] for row in selected),
            FilteredL1_pct=average(row["peptide_geometry_interface_L1_pct"] for row in selected)))
        tables["condition_receptor"].append(dict(Condition=condition, **receptor_summary(rows)))
        tables["condition_canonical"].append(dict(Condition=condition, **canonical_summary(rows)))
        tables["condition_canonical_coverage"].append(dict(Condition=condition,
            CanonicalN=sum(int(row["peptide_canonical_pass"]) for row in selected),
            Canonical_pct=average(row["peptide_canonical_pass_pct"] for row in selected),
            CanonicalL1_pct=average(row["peptide_canonical_interface_L1_pct"] for row in selected),
            N=sum(int(row["samples"]) for row in selected)))
        d = diversity[condition]
        tables["condition_diversity"].append(dict(Condition=condition, Hotspots=len(d),
            AllPair_A=average(row["AllPair_A"] for row in d), GeoPair_A=average(row["GeoPair_A"] for row in d),
            AllN=sum(row["AllN"] for row in d), GeoN=sum(row["GeoN"] for row in d)))
    if run_path and run_path.exists():
        runtime = defaultdict(list)
        for name, job in json.loads(run_path.read_text()).get("jobs", {}).items():
            if job.get("status") == "complete" and job.get("started") and job.get("finished"):
                minutes = (datetime.fromisoformat(job["finished"]) - datetime.fromisoformat(job["started"])).total_seconds() / 60
                runtime[name.split("/")[0]].append(minutes)
        tables["runtime"] = [dict(Condition=name, Completed=len(values), JobMinSum=sum(values),
                                 JobMinMedian=float(np.median(values)), JobMinMax=max(values)) for name, values in runtime.items()]
    output.mkdir(parents=True, exist_ok=True)
    rendered = {name: write_table(output, name, rows) for name, rows in tables.items()}
    report = ["# RFD4采样参数与结构质量比较", "",
              f"本报告读取{len(targets)}个条件–靶点评价单元、{len(samples)}个声明样本槽位；来源：`{evaluation}`。",
              "几何通过率与L1覆盖率按靶点等权平均。L1覆盖要求天然界面残基与生成残基的四原子RMSD<1.5 Å；FilteredL1仅使用完整5mer通过既有几何检查的样本。",
              "Canonical筛选在既有5mer主链几何通过的基础上，要求15个残基内主链键长和10个主链键角全部可测，且均满足残基类型对应标准的|z|≤6；覆盖率据此重新计算。该筛选覆盖主链键长、残基内键角及原有肽键连接几何。",
              "受体RMSD的中位数与P95汇总有效样本。BondBad为已测受体主链键中违反既有范围的比例；6s列为全部已测残基内键长或键角的|z|>6比例，包含主链和侧链，缺失项另存逐样本表。该新增诊断保留原有几何筛选定义。",
              "多样性在已拟合受体的共同坐标系内计算20个N/CA/C/O原子的两两RMSD，保留肽间相对位置和取向；每热点取所有样本对的均值，条件表再对热点等权平均。AllN为有效样本数，GeoN为几何通过数。几何筛选后各条件样本数不同；少于2条时记NA。",
              "RFD的K与Sigma记NA。运行时间取run.json已完成作业的开始至结束时长，包含初始化；JobMinSum为跨作业时长总和。", ""]
    for name, title in (("condition_quality", "参数与肽几何"), ("condition_receptor", "受体保持与键长"),
                        ("condition_canonical", "标准键长与键角离群诊断"), ("condition_canonical_coverage", "主链键长与键角验证后的覆盖"),
                        ("condition_diversity", "同热点骨架多样性"), ("runtime", "已完成作业耗时")):
        if rendered[name]:
            report.extend(["## " + title, "", rendered[name], ""])
    report.extend(["逐靶点结果：" + " · ".join(f"[{name}]({name}.csv)" for name in tables if name.startswith("target_")), ""])
    (output / "report.md").write_text("\n".join(report))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evaluation", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--run-json", type=Path)
    args = parser.parse_args()
    if "runs" not in args.output.resolve().parts or "final" in args.output.resolve().parts:
        parser.error("Report output must be inside runs, outside final")
    example = np.zeros((3, 5, 4, 3))
    example[:, :, :, 0] = np.asarray([0, 1, 3])[:, None, None]
    assert np.isclose(mean_pairwise_rmsd(example), 2.0)
    assert mean_pairwise_rmsd(example[:1]) is None
    summarize(args.evaluation.resolve(), args.output.resolve(), args.run_json)


if __name__ == "__main__":
    main()
