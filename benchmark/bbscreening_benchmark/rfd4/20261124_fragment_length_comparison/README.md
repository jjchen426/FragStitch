# 20261124_fragment_length_comparison

`config.yaml`明确保存本组比较的现有来源、分组和结果位置；`run.sh`调用公共分析，直接读取完整筛选缓存并生成正式图表。比较条件、预算、五次重采样和评价阈值沿用既有实现。

[完整证据](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison) · [最终图表](../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison)

## 2026-11-27 更新

已加入线性肽和环肽9mer、10mer，当前比较覆盖3–10mer。各条件使用k16、seed42、每热点100个样本及几何过滤后的完整缓存。逐残基骨架RMSD阈值为1.5 Å；2–5残基整窗口阈值为2.5 Å，均为严格小于。曲线为靶点等权平均，10/20/30/50/75/100样本，分析随机种子42–46，带宽为样本标准差。

linear.csv与cyclic.csv各222行；完整预算的重采样标准差为0。两张PNG/PDF已通过字体、碰撞及目视核对。手动重建继续使用本目录run.sh；生成任务的run.sh保持运行至analysis。

## 2026-11-28 完整 100 槽位片段长度视图

新增 [plot_length_100.py](plot_length_100.py)，直接读取 `final/.../20261124_fragment_length_comparison/{linear,cyclic}.csv` 中的 `Samples = 100` 行，以片段长度（3–10 残基）为横轴、40–100% 覆盖率为纵轴，同时导出单面板 5 线图（`linear_100`、`cyclic_100`、`combined_100`）与原 a–e 五子图分面（`linear_100_panels`、`cyclic_100_panels`）的 PNG 与 SVG 文件及对应 `*_100.csv`。
