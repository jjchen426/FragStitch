# RFD4 随机单个 5mer 窗口的生成长度比较

> **历史口径说明（pre-0.70）**：本分析结果保留 2026-11 月链内几何旧口径（未含完整受体 `0.70` VDW 碰撞，其中 `20261124_backbone_filtered_coverage` 为早期 58/21 子集）；2026-12-08 起全部 27 组 `final/rfdscreening/bbscreening_benchmark/*_filtered/` 已刷新为完整受体 `0.70` VDW 口径，旧口径交付归档于 `final/rfdscreening/bbscreening_benchmark/legacy_pre070/`。

每条样本从全部连续 5mer 窗口中等概率抽取一个后，线性肽参考集的界面覆盖率在 10mer 达到最高，环肽参考集的最高观测值在 8mer。短环肽和长环肽的长度排序不同。

## 样本与评价

沿用 [3–10mer 长度比较的输入](../../rfd4/20261124_fragment_length_comparison/config.yaml)，分析其中能提供完整 5mer 窗口的六个长度。每组使用相同的靶点、热点、天然窗口、RFD4 k16、生成种子 42 和每热点 100 条的预算。线性肽组为 67 个靶点、1,329 个热点，环肽组为 24 个靶点、588 个热点。共评价 1,150,200 个样本槽位，1,092,069 条通过整条片段几何筛选。

每轮中，每个样本独立从 0 至生成长度减 5 的起点均匀抽取一次，所有天然窗口和所有指标共用这一选择。抽窗不使用匹配信息。受体对齐后，所选 5mer 的 20 个主链原子相对于某个天然连续 5mer 的 RMSD 严格小于 2.5 Å 时，该天然窗口命中。L5 覆盖率以靶点内命中窗口所覆盖的去重天然界面残基为分子，以该靶点的天然界面残基数为分母。L5 召回率以至少含一个界面残基的天然 5mer 窗口为单位。L1 覆盖使用所选窗口中单残基的四主链原子 RMSD，阈值严格小于 1.5 Å。几何筛选失败的槽位贡献零，保持原采样预算。

对每个靶点和生成长度独立抽窗 200 轮，随机种子由配置、参考集、生成长度和靶点编号确定。另对每个天然界面位置计算随机抽窗命中的精确概率。设通过某一界面位置的命中起点占样本全部起点的比例为 $p_s$，则该位置在至少一个样本中命中的概率为 $1-\prod_s(1-p_s)$。先对天然位置取均值，再对靶点等权平均。5mer 仅有一个起点。

针对 471,466 条全窗口最小 RMSD 允许 L1 或 L5 命中的样本，从原始坐标重新对齐并计算各起点，逐样本核对所有起点的命中并集与原始 RMSD 缓存一致。其余样本在所有可能的抽窗下贡献均为零。5mer 的 L1、L5 与官方逐靶点全窗口结果在浮点精度内一致。六个长度中，两队列各自 200 轮 L5 覆盖率均值与精确期望的最大差值为 0.14 个百分点。

## 结果

下表报告随机单窗口的 L5 界面覆盖率精确期望（%）。Native length 使用参考中实际评价的肽残基数。分层在各参考集内进行。

| Reference | Native length | Targets | 5mer | 6mer | 7mer | 8mer | 9mer | 10mer |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Linear | All | 67 | 79.31 | 88.13 | 89.65 | 91.31 | 93.19 | 93.83 |
| Linear | <10 | 31 | 87.97 | 94.05 | 96.28 | 95.80 | 98.79 | 98.83 |
| Linear | ≥10 | 36 | 71.84 | 83.04 | 83.93 | 87.44 | 88.38 | 89.51 |
| Cyclic | All | 24 | 48.38 | 62.13 | 67.85 | 71.22 | 69.41 | 70.86 |
| Cyclic | <10 | 8 | 34.72 | 60.69 | 67.40 | 63.92 | 59.14 | 56.46 |
| Cyclic | ≥10 | 16 | 55.21 | 62.84 | 68.07 | 74.87 | 74.54 | 78.06 |

线性组 10mer 较 9mer 高 0.63 个百分点，按靶点配对 bootstrap 的 95% 百分位区间为 −0.17 至 1.50。环肽组 10mer 较 8mer 低 0.36 个百分点，区间为 −7.68 至 4.84。环肽短参考组的最高值在 7mer，长参考组在 10mer。短组有 8 个靶点，分层结果适宜按探索性比较解读。区间使用 10,000 次靶点配对重采样，仅表示参考靶点抽样的不确定性。200 轮抽窗共用同一批生成坐标。

## 数据与复现

在本目录运行 `bash run.sh`，使用已有 chembio 环境。生成条件来自原长度比较，分析参数见 [config.yaml](config.yaml)。[汇总与各轮标准差](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_random_5mer/results/summary.csv) · [逐靶点结果](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_random_5mer/results/targets.csv) · [200 轮抽窗明细](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_random_5mer/results/random_draws.csv.gz) · [配对差值与区间](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_random_5mer/results/paired_differences.csv) · [分层图](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_random_5mer/results/random_5mer_coverage.png)
