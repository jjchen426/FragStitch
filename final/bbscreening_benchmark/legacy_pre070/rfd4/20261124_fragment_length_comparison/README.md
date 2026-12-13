# 几何过滤后的片段生成比较

比较类型：RFD4 fragment length。配置：`/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison/_work/export_20261127/effective_config.yaml`。完整来源、排除名单、重采样明细与图件检查保存在`/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison`。

| Dataset | Targets | Hotspots |
| --- | ---: | ---: |
| linear | 67 | 1329 |
| cyclic | 24 | 588 |

每张图使用所有曲线共同完成的靶点，逐靶点等权平均。几何失败与无法读取的样本保留在原预算槽位内，贡献零覆盖。逐残基阈值严格<1.5 Å，连续窗口整体主链RMSD阈值严格<2.5 Å。

每热点10、20、30、50、75、100条样本分别进行seed42–46的五次嵌套无放回重采样，报告均值与样本标准差。100条处覆盖完整池。生成长度不足的窗口不填造零值。

各数据集分别导出PNG、PDF和CSV；CSV列为Model、Length、Samples、RMSD_A、Mean_pct、SD_pct，比例单位为%。Length表示评价窗口长度。

## 2026-11-28 完整 100 槽位按片段长度汇总图

基于 `linear.csv` 与 `cyclic.csv` 的 `Samples = 100` 完整池导出，横轴为生成片段长度（3–10 残基），纵轴为靶点等权平均界面覆盖率（40–100%），涵盖逐残基（RMSD < 1.5 Å）与连续 2–5 残基窗口（RMSD < 2.5 Å），绘图入口见 `method_development/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison/plot_length_100.py`：

| File | Content |
| --- | --- |
| [linear_100.png](linear_100.png) · [SVG](linear_100.svg) · [CSV](linear_100.csv) | 线性肽 67 例，单面板 5 条曲线（逐残基 + 2–5 残基窗口） |
| [cyclic_100.png](cyclic_100.png) · [SVG](cyclic_100.svg) · [CSV](cyclic_100.csv) | 环肽 24 例，单面板 5 条曲线（逐残基 + 2–5 残基窗口） |
| [combined_100.png](combined_100.png) · [SVG](combined_100.svg) | 线性与环肽双联对比图（a/b 面板） |
| [linear_100_panels.png](linear_100_panels.png) · [SVG](linear_100_panels.svg) | 线性肽 67 例，原 a–e 五子图分面（横轴 3–10mer） |
| [cyclic_100_panels.png](cyclic_100_panels.png) · [SVG](cyclic_100_panels.svg) | 环肽 24 例，原 a–e 五子图分面（横轴 3–10mer） |
