# 5mer主链几何筛选后的界面覆盖率

对已完成的RFD、RFD4_k16、BoltzGen进行配对比较。线性参考取三个模型共同完成的58个靶点，环肽参考取21个靶点。每热点保留原有100个样本槽位，整条5mer几何不合格时，该样本对所有长度的覆盖贡献为零；不补采、不从通过池重新抽取100条。

2026-11-24完成489,000个样本槽位的评价，无读取失败。筛选后，线性参考的逐残基覆盖率为RFD 53.04%、RFD4_k16 79.52%、BoltzGen 70.06%；环肽参考分别为52.21%、63.04%、56.55%。[完整结果说明](../../../runs/rfdscreening/20261124_backbone_filtered_coverage/README.md)列出筛选前后数值、几何通过率与窗口覆盖率。

## Geometry

复用`20261116_bbscreening/final_analysis/geometry_quality.py`与`fragment_stitch/geometry.py`的完整主链检查，统计对象始终为生成的线性5mer，包括其四条原生肽键。

| Check | Range |
| --- | --- |
| N–CA / CA–C / C–O | 1.35–1.55 / 1.40–1.65 / 1.15–1.35 Å |
| C–N | 1.20–1.45 Å |
| CA–CA | trans 3.50–4.10 Å；cis 2.70–3.40 Å |
| CA–C–N / C–N–CA | 105–130° / 110–135° |
| Omega | 距0°或180°不超过30°，并满足相应CA–CA距离 |
| Carbonyl improper | 距180°不超过35° |
| Adjacent nonbonded / Nonadjacent | ≥1.65 / ≥1.8 Å |

所有几何区间包含边界。检查不含受体几何、受体碰撞、侧链、Ramachandran偏好或新增拼接接头；顺式判据不限制残基类型。本次沿用的检查也未单独设置残基内部N–CA–C、CA–C–O键角阈值。

BoltzGen中带UNK的生成残基只要主链完整，就按相同规则评价。程序仅在本分析进程中为已有读取器增加UNK→X的名称映射，受体身份及坐标映射校验保留。此前因UNK无效的样本重新计算受体对齐后的窗口RMSD；其原始文件及既有final保持不变。

## Coverage

采用已有受体对齐及N→C窗口对应。逐残基以RMSD<1.5 Å为主要阈值，同时报告1.0和2.0 Å；连续2–5残基窗口以整个窗口N/CA/C/O RMSD<2.5 Å为主要阈值，同时报告2.0、1.5、1.0 Å。

每个靶点的覆盖率分母是全部天然界面残基。合格窗口覆盖的界面位置取并集，然后对靶点等权平均。所有结果使用完整100样本预算。筛选前后共用参考、热点、样本槽位和分母。

RFD4_k16按已有热点修订结果逐热点替换。复用已有k16几何缓存前，逐一核对热点、样本编号及原始结构路径；RFD与BoltzGen直接读取结构。现有覆盖率CSV与原NPZ端点核对，每个条件/靶点抽查首个样本的完整窗口RMSD，另重算全部UNK样本。

## Files

专用入口[analyze.py](analyze.py)读取本实验配置并调用公共[分析代码](../20261116_bbscreening/final_analysis/analyze_backbone_filtered_coverage.py)。人工配置：[config.json](config.json)。完整结果：[运行目录](../../../runs/rfdscreening/20261124_backbone_filtered_coverage/)。未写入final。

- `results/<dataset>/geometry.csv`：模型几何通过数和通过率，按生成样本汇总。
- `results/<dataset>/geometry_checks.csv`：各类检查通过率，失败类别可重叠。
- `results/<dataset>/coverage.csv`：各窗口长度、阈值下的筛选前后覆盖率与下降百分点。
- `results/<dataset>/target_coverage.csv`：上述覆盖率的逐靶点结果。
- `results/<dataset>/unk_samples.csv`：重新纳入骨架评价的UNK样本及几何通过标记。
- `results/coverage_counts.npz`：缓存原口径、骨架完整口径、几何筛选后三个阶段的逐靶点覆盖计数。
- `results/metrics/`：RFD与BoltzGen的逐样本几何量；k16继续引用原缓存。
- `results/verification.json`：原始几何缓存来源、计数、UNK恢复记录和读取错误。
- `cohort.json`、`settings.json`、`run.json`：来源、参数和运行状态。

## Reproduction

在仓库根目录使用已有环境运行：

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -u -B method_development/rfdscreening/20261124_backbone_filtered_coverage/analyze.py
```

仅使用8个CPU进程，不调用生成模型或GPU。
