# BBscreening benchmark

[RFDscreening 唯一实验总索引](../INDEX.md) · [模块职责、状态所有权与统一评价口径](../../../doc/project/RFDscreening/architecture.md)

本目录按模型、原实验日期和科学条件保存实验定义。每个实验的`config.yaml`与`run.sh`同目录；原执行记录位于`merlin/`，旧热点通过共享的 [scripts/old_hotspot/](scripts/old_hotspot/) 复现；现行 20 组核心与 7 组超参/种子消融已全部按 `0.70` VDW 受体碰撞口径（RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 对比完整晶体参考受体的全部非水重原子）重筛并刷新 [final/rfdscreening/bbscreening_benchmark/](../../../final/rfdscreening/bbscreening_benchmark/README.md)。

- [RFD](rfd/README.md)
- [RFD4](rfd4/README.md)
- [BoltzGen](boltzgen/README.md)
- [跨模型比较](comparisons/README.md)
- [统一去冗余 71 靶基准定义（当前更正补充）](shared/dataset_definitions/20261207_unified_5mer_benchmark.md) · [Merlin6 并行部署目录](shared/20261208_unified71_merlin6/)
- [公共运行说明](scripts/benchmark_model/README.md)
- [分析与导出](scripts/final_analysis/README.md)
- [历史目录方案（2026-11-25 只读）](PLAN.md)

已有结果按原配置和实际状态保留。独立新运行使用新的输出目录；`run.sh`顺序执行该实验流程及final导出。
