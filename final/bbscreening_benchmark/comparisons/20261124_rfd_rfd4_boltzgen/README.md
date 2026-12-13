# comparisons / 20261124_rfd_rfd4_boltzgen

本目录保存三模型（RFD、RFD4 k16、BoltzGen）在现行 `0.70 × VDW` 受体碰撞过滤（`receptor_vdw_fraction = 0.70`：RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 对比完整晶体参考受体的全部非水重原子）下的 5-mer 对比结果，以及完整队列未筛选逐残基覆盖率对照。`0.70` 过滤上线前的历史对比图件与 CSV 归档于 [legacy_pre070](../../legacy_pre070/comparisons/20261124_rfd_rfd4_boltzgen/)。

完整运行：[来源目录](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen) · 实验定义：[配置与运行说明](../../../../../method_development/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/README.md)。

| File | Content |
| --- | --- |
| [linear.png](linear.png) · [PDF](linear.pdf) · [CSV](linear.csv) | `0.70` VDW 几何过滤后的线性肽 67 例逐残基及 2–5 残基窗口比较 |
| [cyclic.png](cyclic.png) · [PDF](cyclic.pdf) · [CSV](cyclic.csv) | `0.70` VDW 几何过滤后的环肽 24 例逐残基及 2–5 残基窗口比较 |
| [linear_unfiltered.png](linear_unfiltered.png) · [PDF](linear_unfiltered.pdf) · [CSV](linear_unfiltered.csv) | 未筛选线性肽 67 例，逐残基 RMSD < 1.5 Å |
| [cyclic_unfiltered.png](cyclic_unfiltered.png) · [PDF](cyclic_unfiltered.pdf) · [CSV](cyclic_unfiltered.csv) | 未筛选环肽 24 例，逐残基 RMSD < 1.5 Å |

## 队列与口径

| Dataset | Targets | Hotspots | Interface residues | Samples per model |
| --- | ---: | ---: | ---: | ---: |
| Linear | 67 | 1329 | 605 | 132900 |
| Cyclic | 24 | 588 | 238 | 58800 |

每张图使用所有曲线共同完成的靶点，逐靶点等权平均。几何筛选检查完整主链内部几何及 `0.70 × VDW` 受体碰撞（RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 对比完整晶体参考受体的全部非水重原子）。几何失败与无法读取的样本保留在每热点 100 槽原预算内，贡献零覆盖。逐残基阈值严格 `< 1.5 Å`，连续窗口整体主链 RMSD 阈值严格 `< 2.5 Å`。每热点 10、20、30、50、75、100 条样本分别执行 `seed42–46` 五次嵌套无放回重采样，报告均值与样本标准差（`ddof=1`）。过滤 CSV 列为 `Model, Length, Samples, RMSD_A, Mean_pct, SD_pct`（比例单位 `%`）。未筛选图件的绘图入口为实验定义目录的 `plot_unfiltered.py`，对应数据与口径保持不变。
