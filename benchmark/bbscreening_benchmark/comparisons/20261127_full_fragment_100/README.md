# 每热点 100 条时的完整片段覆盖、供体数与生成肽构象

> **历史口径说明（pre-0.70）**：本分析结果保留 2026-11 月链内几何旧口径（未含完整受体 `0.70` VDW 碰撞，其中 `20261124_backbone_filtered_coverage` 为早期 58/21 子集）；2026-12-08 起全部 27 组 `final/rfdscreening/bbscreening_benchmark/*_filtered/` 已刷新为完整受体 `0.70` VDW 口径，旧口径交付归档于 `final/rfdscreening/bbscreening_benchmark/legacy_pre070/`。

以生成长度 3–10mer 为变量。相比之前只抽一个 5mer 的实验，本次允许每个完整来源片段的所有位置和连续窗口参与匹配。同一生成样本对同一个天然位置最多计作一个供体。

## 图和数据

- **覆盖柱状图**　[逐残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L1.png) · [连续 2 残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L2.png) · [连续 3 残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L3.png) · [连续 4 残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L4.png) · [连续 5 残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L5.png)。每张图只显示一种指标，线性肽、环肽参考集用相邻柱比较。结果目录同时保存同名 PDF、SVG。
- **天然参考长度**　[逐靶点和窗口](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_targets.csv) · [按每个天然肽长度汇总](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_by_native_length.csv) · [按天然肽 <10 与 ≥10 分层](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_by_native_length_group.csv)。天然长度是参考中评价的肽残基数，横轴是生成片段长度。
- **生成残基**　[无受体接触](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/no_contact.png) · [未匹配天然界面](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/no_native_match.png) · [按全链、末端、内部汇总](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/diagnostics.csv) · [逐靶点与位置明细](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/positions_by_target.csv.gz)。
- **供体数**　[命中片段均数](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/donor_count.png) · [命中热点均数](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/hotspot_count.png) · [覆盖分母与全界面分母](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/donors.csv) · [逐天然界面残基](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/donors_per_native_residue.csv.gz) · [逐天然窗口](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/donors_per_native_window.csv.gz) · [每条天然参考肽至少命中一处的唯一供体](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/donors_per_peptide.csv)。
- **生成肽构象**　[螺旋比例](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/generated_helix.png) · [线性参考集的四类构象](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/secondary_structure_linear.png) · [环肽参考集的四类构象](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/secondary_structure_cyclic.png) · [逐靶点残基位置的计数与比例](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/positions_by_target.csv.gz) · [逐靶点 φ/ψ 分布](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/dihedral_histograms_by_target.csv.gz)。

## 评价口径

天然肽长度分组的柱状图也按单指标展示。以连续 5 残基为例，可分别查看[短天然肽](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L5_native_lt10.png)和[较长天然肽](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results/coverage_L5_native_ge10.png)。精确到每个天然肽长度的分母在上述 CSV 中列出。

每种长度使用 RFD4 k16、生成种子 42。线性参考集 67 个靶点、1,329 个热点、605 个界面位置，环肽参考集 24 个靶点、588 个热点、238 个界面位置。对应 8 种生成长度、728 个靶点–长度组合。两组名称描述天然参考肽的类型，生成来源均是开放片段。

**骨架及连续窗口覆盖。** 在各靶点的共同受体坐标系中比较 N、Cα、C、O。单残基 RMSD 严格小于 1.5 Å 或对应连续 2–5 残基窗口整体 RMSD 严格小于 2.5 Å 时记命中。每个靶点先对命中窗口涉及的天然界面残基取并集，再除以该靶点全部天然界面残基数。最后对靶点等权平均。生成片段短于窗口的组合记为不适用。所有有效柱高由完整样本重算，与原采样曲线 100 条端点逐一核对。几何筛选失败占用原槽位，贡献零覆盖。

**生成残基的两种计数。** 对每条完整几何合格的生成片段，统计到标准参考受体重原子的最近主链原子距离大于 5 Å 的生成残基，以及对所有天然界面残基均未达到单残基 RMSD <1.5 Å 的生成残基。两类有交集，分别保留个数、比例与交集。N/C 末端各一个残基，其他位置计为内部。前者衡量直接接触，后者衡量已知界面骨架重现。接触和命中由通过筛选的生成结构和标准参考坐标计算。

**每个位置的供体。** 对每个靶点、生成长度、原始热点和样本槽位，在完整片段上逐一判断是否命中。一次或多次命中同一个天然位置均只贡献 1 条片段；不同样本槽位的相同序列或姿态保留各自的采样身份。热点按原始生成条件的热点 ID 去重。条件均值先在靶点内的已覆盖位置上求均值，再在有覆盖的靶点间等权平均。有零供体的位置参与全部界面位置口径和零/单供体/多热点比例。各窗口尺寸独立计数。单残基匹配和连续窗口支持是不同的指标。

**生成构象。** 直接使用每个模型中实际的受体和生成肽坐标，按链、裁剪断点及不连续肽键分开，保留生成序列的脯氨酸标记。MDTraj 1.11.2 的 DSSP 实现给每个生成残基赋八态。汇总为 helix（H/G/I）、strand/bridge（E/B）、turn（T）、bend/coil（S/空白），原始八态计数一并保留。主要分母为所有可读生成结构，另列通过几何筛选的子集。内部有完整相邻肽键和有效双二面角时，记录 30° 二维直方图。额外报告落入 φ ∈ [−100°, −30°]、ψ ∈ [−80°, −5°] 的比例，作为右手 α 区描述。分母仅含有定义的内部双角。连续氢键赋态有最低链长要求，α 区比例提供另一种观察短链局部几何的方法。二级结构按完整生成复合物赋值，未引用天然肽的二级结构标签。

## 固定预算下的长度选择

在线性参考集上，8mer 和 10mer 的连续 5 残基覆盖率分别为 93.03% 和 95.11%。8mer 每条几何合格片段平均有 5.95 个残基没有匹配任何天然界面残基，平均 2.05 个残基匹配。10mer 分别为 7.98 个和 2.02 个。已覆盖位置的平均供体数从 536.98 条降至 509.59 条，平均热点数从 13.85 个增至 14.94 个。

环肽参考集上，8mer 和 10mer 的连续 5 残基覆盖率分别为 76.99% 和 76.79%。9mer 的已覆盖位置平均供体数最高，为 345.82 条，8mer 和 10mer 分别为 309.96 和 305.40 条。例如天然环肽 <10 aa 的 8 个靶点上，连续 5 残基覆盖率在生成 7mer 时为 76.84%，10mer 时为 60.94%；天然环肽 ≥10 aa 的 16 个靶点上，10mer 达 84.71%。分层百分比见长度分组表。

| Reference | Generated | No contact / fragment | No native match / fragment | Donors / covered residue | Hotspots / covered residue | Helix (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Linear | 5 | 0.21 | 3.50 | 431.05 | 10.48 | 1.76 |
| Linear | 8 | 0.92 | 5.95 | 536.98 | 13.85 | 17.74 |
| Linear | 9 | 1.21 | 6.94 | 525.01 | 14.55 | 21.14 |
| Linear | 10 | 1.63 | 7.98 | 509.59 | 14.94 | 26.61 |
| Cyclic | 5 | 0.29 | 4.24 | 246.68 | 11.10 | 1.13 |
| Cyclic | 8 | 0.71 | 7.08 | 309.96 | 14.00 | 14.57 |
| Cyclic | 9 | 1.01 | 8.01 | 345.82 | 14.60 | 20.50 |
| Cyclic | 10 | 1.34 | 9.03 | 305.40 | 14.32 | 25.86 |

上述供体数按 L1 <1.5 Å 计算。未接触和未匹配的主表以 1,452,293 条完整几何合格片段为母集。二级结构主表以全部 1,533,600 条生成结构为母集，每组先算靶点内比例，再等权平均。5→10mer 的螺旋比例在 65/67 个线性靶点、24/24 个环肽靶点上升。内部 φ/ψ 落入右手 α 区的比例也随之从 8.45% 增至 35.30%（线性），从 10.82% 增至 34.82%（环肽）。10mer 中 bend/coil 仍占 57.32% 和 62.73%。一轮生成的构象组成与后续实际拼接成功率分别评价。

## 运行入口

`bash run.sh` 复用已有环境。两种 Python 3.12 环境中已安装的坐标解析和 MDTraj 扩展仅在计算进程内引用；绘图、结果汇总沿用 chembio。参数见 [config.yaml](config.yaml)，输入来自[原长度比较](../../rfd4/20261124_fragment_length_comparison/config.yaml)。[完整结果](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/results) · [实际运行记录](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261127_full_fragment_100/run.yaml)。
