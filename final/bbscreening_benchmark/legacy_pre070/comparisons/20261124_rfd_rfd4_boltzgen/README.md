# comparisons / 20261124_rfd_rfd4_boltzgen

本目录保存三模型的几何筛选后比较，以及2026-11-25更新的完整队列未筛选逐残基覆盖率。两类图使用各自明确标记的数据文件。

完整运行：[来源目录](../../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen)。
实验定义：[配置与运行说明](../../../../../../method_development/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/README.md)。

| File | Content |
| --- | --- |
| [linear_unfiltered.png](../../../comparisons/20261124_rfd_rfd4_boltzgen/linear_unfiltered.png) · [PDF](../../../comparisons/20261124_rfd_rfd4_boltzgen/linear_unfiltered.pdf) · [CSV](../../../comparisons/20261124_rfd_rfd4_boltzgen/linear_unfiltered.csv) | 未筛选线性肽67例，逐残基RMSD <1.5 Å |
| [cyclic_unfiltered.png](../../../comparisons/20261124_rfd_rfd4_boltzgen/cyclic_unfiltered.png) · [PDF](../../../comparisons/20261124_rfd_rfd4_boltzgen/cyclic_unfiltered.pdf) · [CSV](../../../comparisons/20261124_rfd_rfd4_boltzgen/cyclic_unfiltered.csv) | 未筛选环肽24例，逐残基RMSD <1.5 Å |
| [linear.png](linear.png) · [PDF](linear.pdf) · [CSV](linear.csv) | 几何筛选后的线性肽逐残基及2–5残基窗口比较 |
| [cyclic.png](cyclic.png) · [PDF](cyclic.pdf) · [CSV](cyclic.csv) | 几何筛选后的环肽逐残基及2–5残基窗口比较 |

## 未筛选图的队列与口径

| Dataset | Targets | Hotspots | Interface residues | Samples per model |
| --- | ---: | ---: | ---: | ---: |
| Linear | 67 | 1329 | 605 | 132900 |
| Cyclic | 24 | 588 | 238 | 58800 |

三个模型使用各自全部完成的共同队列、固定5mer、生成seed42及每热点100个原始样本。RFD4采用现行修订热点的k16完整合并结果。环肽RFD本次补齐2C9T、4OU3、7N0W的未筛选分析与导出，纳入全部24例。

受体对齐后，按单残基N/CA/C/O RMSD严格小于1.5 Å计算天然界面位置的覆盖并集。每次先按靶点等权平均，再计算五次嵌套无放回重采样的均值与样本标准差（ddof=1）；分析seed42–46，采样点10/20/30/50/75/100，阴影为±1 SD。不可评价样本保留在100槽位预算中并计零覆盖；BoltzGen线性362个、环肽1个，其余模型全部可评价。

RFD为蓝色圆点（`#236192`），RFD4_k16为金棕色三角形（`#9B743D`），BoltzGen为绿色方块（`#528779`），与后续统一比较图一致。两张单面板图沿用40%纵轴下限。

| Dataset | RFD (%) | RFD4_k16 (%) | BoltzGen (%) |
| --- | ---: | ---: | ---: |
| Linear, 100 samples | 78.323824 | 81.112292 | 72.050603 |
| Cyclic, 100 samples | 77.644300 | 65.328179 | 56.347484 |

绘图入口为实验定义目录的`plot_unfiltered.py`；逐次重采样、逐靶点来源和图件检查保存在上述来源目录的`unfiltered/`。每张绘图CSV为18行，包含模型、采样量、阈值、均值、标准差及队列分母。
