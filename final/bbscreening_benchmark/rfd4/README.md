# rfd4 BBscreening

全量 23 组现行 `*_filtered` 条件（16 组 3–10 mer 核心长度条件 + 7 组 TSR-k／独立种子消融条件）均已按统一完整受体 `0.70` VDW 重原子碰撞阈值（`receptor_vdw_fraction = 0.70`）完成纯 CPU 重筛与图件刷新；原始 GPU 生成结构保留于 `runs/` 原位未改动。`0.70` 过滤上线前的历史对比图件、汇总表、每热点 200 槽合并种子分析（`seed42_142_filtered`）与绘图元数据集中归档于 [legacy_pre070](../legacy_pre070/README.md)。

| Test | Entry |
| --- | --- |
| `20261122_cyclic_3mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_3mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_3mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_3mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_cyclic_4mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_4mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_4mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_4mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_cyclic_5mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_5mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_5mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_5mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_cyclic_6mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_6mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_6mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_6mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_cyclic_7mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_7mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_7mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_7mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_cyclic_8mer_bb_ca_tsr_k16` | [说明](20261122_cyclic_8mer_bb_ca_tsr_k16/README.md) |
| `20261122_cyclic_8mer_bb_ca_tsr_k16_filtered` | [说明](20261122_cyclic_8mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261126_cyclic_9mer_bb_ca_tsr_k16` | [说明](20261126_cyclic_9mer_bb_ca_tsr_k16/README.md) |
| `20261126_cyclic_9mer_bb_ca_tsr_k16_filtered` | [说明](20261126_cyclic_9mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261126_cyclic_10mer_bb_ca_tsr_k16` | [说明](20261126_cyclic_10mer_bb_ca_tsr_k16/README.md) |
| `20261126_cyclic_10mer_bb_ca_tsr_k16_filtered` | [说明](20261126_cyclic_10mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_3mer_bb_ca_tsr_k16` | [说明](20261122_linear_3mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_3mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_3mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_4mer_bb_ca_tsr_k16` | [说明](20261122_linear_4mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_4mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_4mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_5mer_bb_ca_tsr_k16` | [说明](20261122_linear_5mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_5mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_5mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_6mer_bb_ca_tsr_k16` | [说明](20261122_linear_6mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_6mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_6mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_7mer_bb_ca_tsr_k16` | [说明](20261122_linear_7mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_7mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_7mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261122_linear_8mer_bb_ca_tsr_k16` | [说明](20261122_linear_8mer_bb_ca_tsr_k16/README.md) |
| `20261122_linear_8mer_bb_ca_tsr_k16_filtered` | [说明](20261122_linear_8mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261126_linear_9mer_bb_ca_tsr_k16` | [说明](20261126_linear_9mer_bb_ca_tsr_k16/README.md) |
| `20261126_linear_9mer_bb_ca_tsr_k16_filtered` | [说明](20261126_linear_9mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261126_linear_10mer_bb_ca_tsr_k16` | [说明](20261126_linear_10mer_bb_ca_tsr_k16/README.md) |
| `20261126_linear_10mer_bb_ca_tsr_k16_filtered` | [说明](20261126_linear_10mer_bb_ca_tsr_k16_filtered/README.md) |
| `20261123_cyclic_5mer_bb_ca_tsr_k1` | [说明](20261123_cyclic_5mer_bb_ca_tsr_k1/README.md) |
| `20261123_cyclic_5mer_bb_ca_tsr_k1_filtered` | [说明](20261123_cyclic_5mer_bb_ca_tsr_k1_filtered/README.md) |
| `20261124_cyclic_5mer_bb_ca_tsr_k4` | [说明](20261124_cyclic_5mer_bb_ca_tsr_k4/README.md) |
| `20261124_cyclic_5mer_bb_ca_tsr_k4_filtered` | [说明](20261124_cyclic_5mer_bb_ca_tsr_k4_filtered/README.md) |
| `20261123_cyclic_5mer_bb_ca_tsr_k8_filtered` | [说明](20261123_cyclic_5mer_bb_ca_tsr_k8_filtered/README.md) |
| `20261124_cyclic_5mer_bb_ca_tsr_k16_seed142` | [说明](20261124_cyclic_5mer_bb_ca_tsr_k16_seed142/README.md) |
| `20261124_cyclic_5mer_bb_ca_tsr_k16_seed142_filtered` | [说明](20261124_cyclic_5mer_bb_ca_tsr_k16_seed142_filtered/README.md) |
| `20261123_linear_5mer_bb_ca_tsr_k1` | [说明](20261123_linear_5mer_bb_ca_tsr_k1/README.md) |
| `20261123_linear_5mer_bb_ca_tsr_k1_filtered` | [说明](20261123_linear_5mer_bb_ca_tsr_k1_filtered/README.md) |
| `20261123_linear_5mer_bb_ca_tsr_k8_filtered` | [说明](20261123_linear_5mer_bb_ca_tsr_k8_filtered/README.md) |
| `20261125_linear_5mer_bb_ca_tsr_k16_seed142` | [说明](20261125_linear_5mer_bb_ca_tsr_k16_seed142/README.md) |
| `20261125_linear_5mer_bb_ca_tsr_k16_seed142_filtered` | [说明](20261125_linear_5mer_bb_ca_tsr_k16_seed142_filtered/README.md) |
| `20261124_fragment_length_comparison` | [说明](20261124_fragment_length_comparison/README.md) |
| `20261124_tsr_k_comparison` | [说明](20261124_tsr_k_comparison/README.md) |
| `20261124_seed_comparison` | [说明](20261124_seed_comparison/README.md) |
| `legacy_pre070` | [旧版归档说明](../legacy_pre070/README.md) |

`k8` 未筛选缓存保存在对应 `runs/` 的 `results/analysis/`；本入口提供 `0.70` 完整受体碰撞过滤后的正式结果。
