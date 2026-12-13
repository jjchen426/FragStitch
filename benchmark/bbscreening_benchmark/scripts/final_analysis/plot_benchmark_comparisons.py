"""Refresh filtered benchmark and independent-seed comparisons from the current final exports."""

import argparse
import json
import os
import yaml
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
METHOD = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(METHOD / "final_analysis"), str(METHOD / "benchmark_model")]
from geometric_filter import THRESHOLDS as GEOMETRY_THRESHOLDS, receptor_clash_source
from plot_final_coverage import analyze_model, load_bundle, retained_indices, write_csv
from plot_rfd_tsr_comparison import draw

NAME = "comparisons/20261124_rfd_rfd4_boltzgen"
FINAL = ROOT / "final/bbscreening_benchmark"
WORK = ROOT / "runs/bbscreening_benchmark" / NAME
COLORS = {
    "models": ("#236192", "#9B743D", "#528779"),
    "tsr_k": ("#528779", "#8A779F", "#9B743D"),
    "fragment_length": ("#236192", "#8A779F", "#9B743D", "#528779", "#B66A5D", "#374C58", "#3F8398", "#B45D84"),
    "seed": ("#9B743D", "#236192"),
}
TITLES = {"models": "Fragment generation models", "tsr_k": "RFD4 backbone TSR",
          "fragment_length": "RFD4 fragment length", "seed": "RFD4 k16 generation seed"}


def sources(dataset):
    original = ("20261116" if dataset == "linear" else "20261117") + f"_{dataset}_5mer_filtered"

    def k16(length, label):
        date = "20261122" if length <= 8 else "20261126"
        condition = FINAL / "rfd4" / f"{date}_{dataset}_{length}mer_bb_ca_tsr_k16"
        return dict(label=label, model="rfd4", length=length, k=16,
                    input=condition.with_name(condition.name + "_filtered"))

    def tsr(k):
        return dict(label=f"RFD4_k{k}", model="rfd4", length=5, k=k,
                    input=FINAL / "rfd4" / f"{'20261124' if k == 4 else '20261123'}_{dataset}_5mer_bb_ca_tsr_k{k}_filtered")

    groups = {
        "models": [dict(label="RFD", model="rfd", length=5, input=FINAL / "rfd" / original),
                   k16(5, "RFD4_k16"),
                   dict(label="BoltzGen", model="boltzgen", length=5, input=FINAL / "boltzgen" / original)],
        "tsr_k": [tsr(1), tsr(8), k16(5, "RFD4_k16")],
        "fragment_length": [k16(length, f"RFD4_{length}mer") for length in range(3, 11)],
    }
    if dataset == "cyclic":
        groups["tsr_k"].insert(1, tsr(4))
    else:
        groups["seed"] = [dict(k16(5, "RFD4_k16_seed42"), seed=42),
                          dict(label="RFD4_k16_seed142", model="rfd4", length=5, k=16, seed=142,
                               input=FINAL / "rfd4/20261125_linear_5mer_bb_ca_tsr_k16_seed142_filtered")]
    return groups


def filtered_bundle(path):
    data = load_bundle(path)
    meta = data["metadata"]
    gf = meta.get("geometry_filter", {})
    expected_source = receptor_clash_source(meta.get("model"))
    recorded_source = gf.get("receptor_source", "reference_crystal")
    if (not meta.get("complete_budget") or np.any(data["status"] == "missing")
            or gf.get("thresholds") != GEOMETRY_THRESHOLDS
            or recorded_source != expected_source):
        raise ValueError(f"Expected complete data with the current geometry filter: {path}")
    return data


def complete_paths(arm):
    folder = arm["input"]
    return {p.parent.name: p for p in folder.glob("*/complete_rmsd.npz")}


def load_arm(arm, path):
    data = filtered_bundle(path)
    meta = data["metadata"]
    if meta["model"] != arm["model"] or meta["generated_length"] != arm["length"]:
        raise ValueError(f"Model or generated length differs from the requested arm: {path}")
    if meta["settings"]["seed"] != arm.get("seed", 42):
        raise ValueError(f"Generation seed differs from the requested arm: {path}")
    if arm["model"] == "rfd4" and meta["settings"]["rfd4"].get("bb_ca_tsr_k", 16) != arm["k"]:
        raise ValueError(f"Backbone TSR k differs from the requested arm: {path}")
    return data


def validate_pair(left, right):
    a, b = left["metadata"], right["metadata"]
    for key in ("complex_id", "native_records", "peptide_edges"):
        if a[key] != b[key]:
            raise ValueError(f"Paired reference differs: {key}")
    for key in ("hotspot_id", "sample_index", "interface"):
        if not np.array_equal(left[key], right[key]):
            raise ValueError(f"Paired membership differs: {key}")
    for key in ("reference_type", "native_interface_cutoff_A", "hotspot_distance_max_A", "require_positive_receptor_sasa"):
        if a["settings"].get(key) != b["settings"].get(key):
            raise ValueError(f"Paired scientific setting differs: {key}")
    for length in range(1, min(a["generated_length"], b["generated_length"], 5) + 1):
        li, ri = left["window_length"] == length, right["window_length"] == length
        if (not np.array_equal(left["window_id"][li], right["window_id"][ri])
                or not np.array_equal(left["native_indices"][li, :length], right["native_indices"][ri, :length])):
            raise ValueError(f"Paired native windows differ at length {length}")
    rows = {row["hotspot_id"]: row for row in a["task_rows"]}
    for row in b["task_rows"]:
        previous = rows[row["hotspot_id"]]
        if (previous["receptor_sequence"] != row["receptor_sequence"]
                or retained_indices(previous) != retained_indices(row)
                or json.loads(previous.get("segments_json") or "[]") != json.loads(row.get("segments_json") or "[]")):
            raise ValueError(f"Paired receptor selection differs: {row['hotspot_id']}")
        if a["model"] == b["model"] == "rfd4" and previous["hotspot_atoms"] != row["hotspot_atoms"]:
            raise ValueError(f"Paired RFD4 hotspot atoms differ: {row['hotspot_id']}")


def compare(group, dataset, arms, *, destination=None, work=None):
    pools = [complete_paths(arm) for arm in arms]
    shared = sorted(set.intersection(*(set(pool) for pool in pools)))
    if not shared:
        raise ValueError(f"No shared complete targets: {group}/{dataset}")
    for target in shared:
        bundles = [load_arm(arm, pool[target]) for arm, pool in zip(arms, pools)]
        for data in bundles[1:]:
            validate_pair(bundles[0], data)
    results = [analyze_model(arm["input"], arm["model"], targets=shared) for arm in arms]
    relative = Path(NAME) if group == "models" else Path("rfd4") / f"20261124_{group}_comparison"
    destination = Path(destination) if destination is not None else FINAL / relative
    work = Path(work) if work is not None else ROOT / "runs/bbscreening_benchmark" / relative / dataset
    destination.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    resamples = [dict(row, Model=arm["label"]) for arm, result in zip(arms, results) for row in result[2]
                 if row["RMSD_A"] == (1.5 if row["Length"] == 1 else 2.5)]
    write_csv(work / "resamples.csv", resamples)
    union = set.union(*(set(pool) for pool in pools))
    metadata = dict(common_targets=shared, omitted_targets=sorted(union - set(shared)),
                    missing_by_arm={arm["label"]: sorted(union - set(pool)) for arm, pool in zip(arms, pools)},
                    arms={arm["label"]: result[3] for arm, result in zip(arms, results)},
                    geometry_thresholds=GEOMETRY_THRESHOLDS)
    (work / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    title = f"{TITLES[group]}: {dataset}" + (" 5mer" if group != "fragment_length" else " (k16)")
    colors = COLORS[group]
    if group == "tsr_k" and dataset == "cyclic":
        colors = (colors[0], "#B66A5D", *colors[1:])
    draw(results, destination, work, labels=tuple(arm["label"] for arm in arms),
         colors=colors[:len(arms)], title=title, stem=dataset)
    counts = dict(targets=len(shared), hotspots=results[0][3]["hotspots"], interface=results[0][3]["interface_residues"])
    print(f"{group}/{dataset}: {counts}", flush=True)
    return counts


def _guard_final_publish(destination, allow_final_publish):
    final_root = (ROOT / "final").resolve()
    resolved = Path(destination).expanduser().resolve()
    if (resolved == final_root or resolved.is_relative_to(final_root)) and not (
        allow_final_publish or os.environ.get("FRAGSTITCH_ALLOW_FINAL_PUBLISH") == "1"
    ):
        raise PermissionError(
            f"Refusing to publish inside repo final/ ({resolved}) without explicit "
            "--allow-final-publish or FRAGSTITCH_ALLOW_FINAL_PUBLISH=1"
        )


def main(config_path, *, output_dir=None, work_dir=None, allow_final_publish=False):
    config_path = Path(config_path).resolve()
    config = yaml.safe_load(config_path.read_text())
    group = config["group"]
    if group not in TITLES:
        raise ValueError(f"Unknown comparison group: {group}")
    destination = (
        Path(output_dir).expanduser().resolve()
        if output_dir is not None
        else (config_path.parent / config["output_dir"]).resolve()
    )
    _guard_final_publish(destination, allow_final_publish)
    if work_dir is not None:
        work = Path(work_dir).expanduser().resolve()
    elif output_dir is not None:
        work = destination / "_work"
    else:
        work = (config_path.parent / config["work_dir"]).resolve()
    summary = {}
    for dataset, records in config["datasets"].items():
        arms = [{**arm, "input": (config_path.parent / arm["input"]).resolve()} for arm in records]
        summary[dataset] = compare(group, dataset, arms, destination=destination, work=work / dataset)
    table = "\n".join(f"| {dataset} | {counts['targets']} | {counts['hotspots']} |"
                      for dataset, counts in summary.items())
    (destination / "README.md").write_text(f"""# 几何过滤后的片段生成比较

比较类型：{TITLES[group]}。配置：`{config_path}`。完整来源、排除名单、重采样明细与图件检查保存在`{work}`。

| Dataset | Targets | Hotspots |
| --- | ---: | ---: |
{table}

每张图使用所有曲线共同完成的靶点，逐靶点等权平均。几何筛选检查完整主链内部几何及 `0.70 × VDW` 受体碰撞（RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 对比完整晶体参考受体的全部非水重原子）。几何失败与无法读取的样本保留在原预算槽位内，贡献零覆盖。逐残基阈值严格<1.5 Å，连续窗口整体主链RMSD阈值严格<2.5 Å。

每热点10、20、30、50、75、100条样本分别进行seed42–46的五次嵌套无放回重采样，报告均值与样本标准差。100条处覆盖完整池。生成长度不足的窗口不填造零值。

各数据集分别导出PNG、PDF和CSV；CSV列为Model、Length、Samples、RMSD_A、Mean_pct、SD_pct，比例单位为%。Length表示评价窗口长度。
""", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=None, help="Override output_dir (defaults to config.yaml)")
    parser.add_argument("--work-dir", type=Path, default=None, help="Override work_dir (defaults to <output-dir>/_work when --output-dir is set)")
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize writing inside repo final/")
    args = parser.parse_args()
    main(args.config, output_dir=args.output_dir, work_dir=args.work_dir, allow_final_publish=args.allow_final_publish)
