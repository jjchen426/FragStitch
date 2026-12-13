# RFD4 片段生成长度去混淆、准入损耗与二级结构分层分析

> **历史口径说明（pre-0.70）**：本分析结果保留 2026-11 月链内几何旧口径（未含完整受体 `0.70` VDW 碰撞，其中 `20261124_backbone_filtered_coverage` 为早期 58/21 子集）；2026-12-08 起全部 27 组 `final/rfdscreening/bbscreening_benchmark/*_filtered/` 已刷新为完整受体 `0.70` VDW 口径，旧口径交付归档于 `final/rfdscreening/bbscreening_benchmark/legacy_pre070/`。

复核已有 RFD4 k16 几何筛选池（环肽参考 24 靶点 / 588 热点 / 238 界面残基；线性参考 67 靶点 / 1,329 热点 / 605 界面残基；生成长度 3–8mer，共 546 个靶点-长度组合、1,150,200 样本槽位），在单轮原始 `.cif.zst` 结构读取中同步完成三项分析：

- **A. 去数量红利诊断**：拆解窗口数量红利、热点锚定位移多样性与单段内在构象质量（固定单偏移切片、内核盲选 5mer/3mer、全窗随机盲选 1 个 5mer/3mer、逐位点命中分布、等总生成残基数预算 120–480 res/热点）。
- **B. 受体碰撞整条准入与接触密度**：按 `fragment_stitch/scripts/geometry.py` 同口径（受体骨架重原子最小距离 `< 1.8 Å` 判碰撞，`< 5.0 Å` 计独立受体残基接触）统计整条片段与内核切片的准入通过率、单位残基接触数、悬空末端比例及准入后覆盖变化。
- **C. 天然二级结构分层**：基于含受体全复合物（保留链断裂与环肽首尾肽键闭合）的 Kabsch-Sander DSSP 标注（`H / E / T / C` 与 3 态 `Helix / Strand / Turn_Coil`），分层比较 3–8mer 在全窗、整条准入和盲切单窗下的覆盖变化。

## 入口与运行记录

- 人工配置：[config.yaml](config.yaml)
- 启动脚本：[run.sh](run.sh)
- 分析实现：[analyze.py](analyze.py)
- 单元测试：[test_analyze.py](test_analyze.py)
- 完整运行目录与结果：[runs/.../20261126_fragment_length](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length)
- 运行配置与状态：[settings.yaml](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/settings.yaml)、[run.yaml](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/run.yaml)

```bash
bash run.sh
```

## 核心结果摘要（2026-11-26）

全量 546 个靶点-长度任务通过复算一致性核验（全片段 `geom_only` 的 L1 <1.5 Å、L3 <2.5 Å、L5 <2.5 Å 覆盖率与既有 `final/` 汇总最大偏差均为 `0.0%`，逐样本 RMSD 最大偏差 `3.81e-6 Å`）。

### 1. 去数量红利：5–8mer 覆盖提升的三层拆解（target-mean，geom_only）

| Cohort | Length | Full L1<1.5 | Fixed-interior 5mer L1<1.5 | Blind-random 5mer L1<1.5 | Full L5<2.5 cov | Fixed-interior 5mer L5<2.5 cov | Blind-random 5mer L5<2.5 cov | Fixed-interior L5<2.5 rec |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cyclic (n=24) | 5 | 65.03 | 65.03 | 65.03 | 48.38 | 48.38 | 48.38 | 23.23 |
| Cyclic (n=24) | 6 | 69.03 | 64.61 | 67.15 | 66.46 | 59.04 | 62.53 | 31.88 |
| Cyclic (n=24) | 7 | 72.67 | 63.67 | 68.45 | 72.95 | 59.22 | 68.69 | 35.05 |
| Cyclic (n=24) | 8 | 75.28 | 65.80 | 71.23 | 76.99 | 59.02 | 70.36 | 33.20 |
| Linear (n=67) | 5 | 80.83 | 80.83 | 80.83 | 79.31 | 79.31 | 79.31 | 58.93 |
| Linear (n=67) | 6 | 86.05 | 82.11 | 84.97 | 89.14 | 83.25 | 88.16 | 61.53 |
| Linear (n=67) | 7 | 87.71 | 80.67 | 85.71 | 91.48 | 84.96 | 89.41 | 66.40 |
| Linear (n=67) | 8 | 90.01 | 80.35 | 86.79 | 93.03 | 84.15 | 91.20 | 67.27 |

注：`Fixed-interior 5mer` 对 5mer 取 `[0:5]`、7mer 取唯一正中 `[1:6]`、6mer 取 `[0:5]` 与 `[1:6]` 固定单偏移均值、8mer 取内核 `[1:6]` 与 `[2:7]` 固定单偏移均值，彻底剥离窗口数量与偏移混合多样性。完整明细见 [deconfound_5mer_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/deconfound_5mer_summary.csv) 与 [deconfound_3mer_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/deconfound_3mer_summary.csv)。

### 2. 受体碰撞准入、接触密度与末端悬空（3–8mer）

| Cohort | Length | Geom pass % | No rec clash (of passed) % | Full admitted % | Interior-5mer no clash % | Unique contacts / res (admitted) | Any end dangling % (admitted) | All res contact % (admitted) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cyclic | 3 | 90.64 | 94.48 | 85.64 | — | 2.26 | 5.25 | 93.88 |
| Cyclic | 4 | 88.91 | 92.11 | 81.90 | — | 2.00 | 8.73 | 88.40 |
| Cyclic | 5 | 89.35 | 89.25 | 79.74 | 89.25 | 1.81 | 15.94 | 76.18 |
| Cyclic | 6 | 91.06 | 87.66 | 79.83 | 90.53 | 1.70 | 21.37 | 68.29 |
| Cyclic | 7 | 91.80 | 86.31 | 79.24 | 92.83 | 1.61 | 22.77 | 62.71 |
| Cyclic | 8 | 93.05 | 85.09 | 79.18 | 93.46 | 1.51 | 26.22 | 55.71 |
| Linear | 3 | 95.25 | 96.70 | 92.11 | — | 2.03 | 7.88 | 91.72 |
| Linear | 4 | 96.35 | 94.29 | 90.85 | — | 1.85 | 10.71 | 87.10 |
| Linear | 5 | 96.60 | 93.36 | 90.19 | 93.36 | 1.67 | 12.00 | 83.62 |
| Linear | 6 | 96.68 | 93.18 | 90.09 | 94.66 | 1.52 | 19.63 | 70.26 |
| Linear | 7 | 96.62 | 91.62 | 88.52 | 94.26 | 1.39 | 26.20 | 62.37 |
| Linear | 8 | 96.18 | 90.81 | 87.33 | 94.47 | 1.30 | 33.95 | 55.10 |

完整表见 [admission_and_contact_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/admission_and_contact_summary.csv)、[position_profile_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/position_profile_summary.csv) 及 [equal_residue_budget_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/equal_residue_budget_summary.csv)。

### 3. 二级结构分层（pooled 界面覆盖，geom_only）

- **$\alpha$-Helix 是长度依赖的最主要驱动因素**：3–5mer 难以稳定成核 $i \to i+4$ 螺旋氢键，在 5→6→7→8mer 上全片段 L5 窗口召回率从 **13.0% → 39.1% → 65.2% → 73.9%**（环肽，n=23 窗）和 **17.6% → 44.1% → 61.0% → 70.6%**（线性，n=136 窗）；即使在盲切内核 5mer 下，L5 界面覆盖也从 41.7% 跃升至 75.0–87.5%（环肽）与 57.0% 跃升至 82.8–87.4%（线性）。
- **$\beta$-Strand 在 5mer 即基本饱和**：线性队列（n=95 界面残基）L1 <1.5 Å 在 5/6/7/8mer 为 95.8% / 95.8% / 95.8% / 96.8%，盲切内核 5mer L5 覆盖维持在 93.7–94.7%。
- **Turn/Coil 呈温和增长并在 6–7mer 趋平**：单段内核质量在 6mer 完成主要抬升，更长片段的额外收益主要来自锚点周围更广的覆盖半径。

完整表与图件见 [ss_stratified_summary.csv](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/ss_stratified_summary.csv) 与 [results/figures](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261126_fragment_length/results/figures)。
