"""Pool existing filtered RFD4 seed42/142 results without copying structures."""

import argparse
import json
import os
import yaml
from pathlib import Path

import numpy as np

from plot_benchmark_comparisons import complete_paths, load_arm, validate_pair
from plot_final_coverage import SEEDS, THRESHOLDS, covered_count, target_resamples, write_csv
from plot_rfd_tsr_comparison import draw


ROOT = Path(__file__).resolve().parents[4]
POINTS = (10, 20, 30, 50, 75, 100, 125, 150, 175, 200)
LENGTHS = (1, 2, 3, 4, 5)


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


def main(reference=None, config_path=None, *, output_dir=None, work_dir=None, allow_final_publish=False):
    config = None
    if config_path is not None:
        config_path = Path(config_path).resolve()
        config = yaml.safe_load(config_path.read_text())
        reference = reference or config["reference"]
    reference = reference or "linear"
    NAME = f"{'20261124' if reference == 'cyclic' else '20261125'}_{reference}_5mer_bb_ca_tsr_k16_seed42_142_filtered"
    final_root = ROOT / "final/bbscreening_benchmark/rfd4"
    FINAL = final_root / NAME
    WORK = ROOT / "runs/bbscreening_benchmark/rfd4" / NAME
    reference_label = "环肽" if reference == "cyclic" else "线性"
    arms = [dict(model="rfd4", length=5, k=16, seed=seed,
                 input=final_root / f"{date}_{reference}_5mer_bb_ca_tsr_k16{suffix}_filtered")
            for seed, date, suffix in ((42, "20261122", ""),
                                       (142, "20261124" if reference == "cyclic" else "20261125", "_seed142"))]
    if config is not None:
        FINAL = (config_path.parent / config["output_dir"]).resolve()
        WORK = (config_path.parent / config["work_dir"]).resolve()
        arms = [dict(model="rfd4", length=5, k=16, seed=seed,
                     input=(config_path.parent / config["sources"][seed]).resolve())
                for seed in (42, 142)]
    if output_dir is not None:
        FINAL = Path(output_dir).expanduser().resolve()
        if work_dir is None:
            WORK = FINAL / "_work"
    if work_dir is not None:
        WORK = Path(work_dir).expanduser().resolve()
    _guard_final_publish(FINAL, allow_final_publish)
    pools = [complete_paths(arm) for arm in arms]
    if not pools[0] or set(pools[0]) != set(pools[1]):
        raise ValueError("Both seed pools must contain the same complete target set")
    generators = [np.random.default_rng(seed) for seed in SEEDS]
    fractions, endpoints, provenance = [], [], []
    passed = np.zeros(2, dtype=int)
    hotspots = interface_residues = 0
    for target in sorted(pools[0]):
        left, right = [load_arm(arm, pool[target]) for arm, pool in zip(arms, pools)]
        validate_pair(left, right)
        if left["metadata"]["settings"]["reference_type"] != reference:
            raise ValueError("The source reference type differs from the requested dataset")
        merged = dict(left)
        for key in ("rmsd_A", "status"):
            merged[key] = np.concatenate([left[key], right[key]], axis=1)
        merged["sample_index"] = np.arange(200)
        total = int(merged["interface"].sum())
        counts, _, _ = target_resamples(merged, generators, LENGTHS, prefixes=POINTS)
        fractions.append(counts / total)
        endpoint = []
        for data in (left, right, merged):
            best = data["rmsd_A"].min(axis=(0, 1))
            endpoint.append([covered_count(best, data, length, 1.5 if length == 1 else 2.5) / total
                             for length in LENGTHS])
        endpoints.append(endpoint)
        passed += [np.count_nonzero(data["status"] == "ok") for data in (left, right)]
        hotspots += len(left["hotspot_id"])
        interface_residues += total
        provenance.append({"target": target, "sources": [str(pool[target]) for pool in pools],
                           "hotspots": len(left["hotspot_id"]), "interface_residues": total})

    macro = 100 * np.mean(fractions, axis=0)
    if np.any(np.diff(macro, axis=2) < -1e-10) or np.any(np.ptp(macro[:, :, -1], axis=0) > 1e-10):
        raise ValueError("Nested coverage or full-budget repeat agreement failed")
    endpoint_means = 100 * np.mean(endpoints, axis=0)
    for li, length in enumerate(LENGTHS):
        ti = THRESHOLDS.index(1.5 if length == 1 else 2.5)
        np.testing.assert_allclose(macro[:, li, -1, ti], endpoint_means[2, li], rtol=0, atol=1e-10)
    if np.any(endpoint_means[2] + 1e-10 < endpoint_means[:2]):
        raise ValueError("Combined full-budget coverage is lower than a source pool")
    mean, sd = macro.mean(axis=0), macro.std(axis=0, ddof=1)
    sd[np.ptp(macro, axis=0) == 0] = 0
    metadata = {"reference": reference, "lengths": LENGTHS, "generation_seeds": [42, 142],
                "targets": len(pools[0]), "hotspots": hotspots, "interface_residues": interface_residues,
                "samples_per_hotspot": 200, "sample_points": POINTS, "resample_seeds": SEEDS,
                "generated": hotspots * 200, "passed_by_seed": passed.tolist(),
                "geometry_filter": left["metadata"]["geometry_filter"], "provenance": provenance}
    FINAL.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    write_csv(WORK / "resamples.csv", [
        {"Seed": seed, "Length": length, "Samples": point, "RMSD_A": threshold,
         "Mean_pct": macro[ri, li, pi, THRESHOLDS.index(threshold)]}
        for ri, seed in enumerate(SEEDS) for li, length in enumerate(LENGTHS)
        for threshold in [1.5 if length == 1 else 2.5] for pi, point in enumerate(POINTS)])
    write_csv(FINAL / "endpoints.csv", [
        {"Pool": pool, "Samples": samples, "Length": length,
         "RMSD_A": 1.5 if length == 1 else 2.5, "Coverage_pct": endpoint_means[pi, li]}
        for pi, (pool, samples) in enumerate((("Seed42", 100), ("Seed142", 100), ("Seed42+142", 200)))
        for li, length in enumerate(LENGTHS)])
    draw([(mean, sd, [], metadata)], FINAL, WORK, labels=("RFD4_k16_seed42+142",),
         colors=("#9B743D",), title=f"RFD4 k16 pooled seeds 42 + 142: {reference} 5mer",
         stem="coverage", sample_points=POINTS, markers=("s",), window_ymin=40)
    table = "\n".join(f"| {length} | {endpoint_means[0, li]:.3f} | {endpoint_means[1, li]:.3f} | "
                      f"{endpoint_means[2, li]:.3f} | {endpoint_means[2, li] - endpoint_means[0, li]:+.3f} |"
                      for li, length in enumerate(LENGTHS))
    (FINAL / "README.md").write_text(f"""# {reference_label}参考RFD4 k16：seed42与142合并覆盖率

合并两个已完成的线性5mer生成池，使用相同的{len(pools[0])}个{reference_label}参考靶点、{hotspots:,}个新热点和{interface_residues}个天然界面残基。每热点包含seed42与seed142各100个样本，合计200槽位、{hotspots * 200:,}个生成结果。原始结构及逐靶点结果直接读取原目录，本目录只保存汇总。

两个来源均已应用相同的完整片段主链几何filter。seed42通过{passed[0]:,}/{hotspots * 100:,}，seed142通过{passed[1]:,}/{hotspots * 100:,}，合计通过{passed.sum():,}/{hotspots * 200:,}。失败样本仍占据原始生成槽位并贡献零覆盖，不补采。

## 图与数据

- [coverage.png](coverage.png) / [coverage.pdf](coverage.pdf)：左侧逐残基覆盖，右侧2–5残基连续窗口覆盖。
- [coverage.csv](coverage.csv)：图中均值和标准差，六列，可直接导入GraphPad。
- [endpoints.csv](endpoints.csv)：两个独立100样本池及合并200样本池的完整预算结果，五列。

横轴从0开始，数据点与刻度为每热点生成数{', '.join(map(str, POINTS))}，首个数据点为10，200右侧保留空白，0处不绘制数据点。图形沿用长度比较图的横版布局、统一字体和5mer方形标记。每次从合并的200槽位中均匀无放回抽样，分析seed42–46给出五次嵌套重采样；100样本点来自合并池抽样，不等同于原seed42池。200样本包含两池全部结构，五次结果相同。曲线为靶点等权平均后五次均值，阴影为五次样本标准差。

逐残基使用受体对齐后的N/CA/C/O RMSD严格<1.5 Å；连续窗口使用整窗口骨架RMSD严格<2.5 Å。每个窗口须由同一生成片段命中，再对其覆盖的天然界面残基取并集。相同天然位置跨热点、样本、seed和重叠窗口均只计一次，分母为各靶点完整天然界面残基数。

天然窗口沿原分析保存的N→C顺序及连接关系计算；环肽只沿已记录的连接跨越末端，生成片段保持线性。四个窗口面板纵轴从40%开始，逐残基面板从0%开始。

| Length | Seed42_100_pct | Seed142_100_pct | Combined_200_pct | Gain_vs_seed42_pp |
| --- | ---: | ---: | ---: | ---: |
{table}

Length=1为逐残基，其余为连续窗口长度；各值是界面残基覆盖率。

## 来源与复现

- [seed42](../{arms[0]['input'].name}/)与[seed142](../{arms[1]['input'].name}/)：原过滤后完整结果。
- [分析证据](../../../../runs/bbscreening_benchmark/rfd4/{NAME}/)：来源清单、五次重采样和图件检查。
- [分析脚本](../../../../benchmark/bbscreening_benchmark/scripts/final_analysis/plot_combined_seed_coverage.py)：直接合并已有RMSD数组，不重新拟合、推理或复制结构。

```bash
PYTHONPATH=/home/junjiechen/.agents/skills/nature-figure/scripts \\
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \\
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \\
  benchmark/bbscreening_benchmark/scripts/final_analysis/plot_combined_seed_coverage.py --reference {reference}
```
""")
    print(json.dumps({"targets": len(pools[0]), "hotspots": hotspots,
                      "passed": int(passed.sum()), "endpoints": endpoint_means.tolist()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", choices=("linear", "cyclic"))
    parser.add_argument("--config", type=Path)
    parser.add_argument("--output-dir", type=Path, default=None, help="Override output_dir (defaults to config.yaml)")
    parser.add_argument("--work-dir", type=Path, default=None, help="Override work_dir (defaults to <output-dir>/_work when --output-dir is set)")
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize writing inside repo final/")
    args = parser.parse_args()
    main(args.reference, args.config, output_dir=args.output_dir, work_dir=args.work_dir, allow_final_publish=args.allow_final_publish)
