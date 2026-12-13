# Pre-0.70 几何过滤归档（`legacy_pre070`）

本目录保存 `receptor_vdw_fraction = 0.70` 全受体碰撞过滤上线前（2026-11-24 至 2026-11-28）生成的历史过滤汇总、对比图、派生表与绘图元数据：

- `comparisons/20261124_rfd_rfd4_boltzgen/`：旧版三模型 5-mer 过滤后对比图与 CSV（原目录中的 `*_unfiltered.*` 保持原位）。
- `rfd4/20261124_fragment_length_comparison/`：旧版 3–10 mer 长度对比图、CSV 及 `*_100*` 派生图件。
- `rfd4/20261124_tsr_k_comparison/`：旧版 TSR `k=1/4/8/16` 对比图与 CSV。
- `rfd4/20261124_seed_comparison/`：旧版线性 `seed42` vs `seed142` 对比图与 CSV。
- `rfd4/20261124_cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered/` 与 `rfd4/20261125_linear_5mer_bb_ca_tsr_k16_seed42_142_filtered/`：旧版每热点 200 槽合并种子分析。
- `rfd4/2026112{3,4,5}_*_filtered/`：7 组 Tier 2B 条件旧版过滤汇总（`filter_summary.csv`、`coverage.csv`、`recall.csv`、`window_coverage.csv`、`README.md`）及各条件旧版 `figures/`。
- `boltzgen/`、`rfd/`、`rfd4/2026112{2,6}_*_filtered/figures/`：20 组核心条件旧版单条件图件。
- `comparison_run_metadata/`：四组旧版比较运行目录的 `metadata.json` 与 `resamples.csv`。

所有 27 组条件的原始 GPU 生成结构保留在 `runs/rfdscreening/bbscreening_benchmark/` 原位未改动；现行 `0.70` 完整受体碰撞过滤结果见上级 `final/rfdscreening/bbscreening_benchmark/` 规范路径。
