# 主链几何筛选后的模型覆盖比较

> **历史口径说明（pre-0.70）**：本分析结果保留 2026-11 月链内几何旧口径（未含完整受体 `0.70` VDW 碰撞，其中 `20261124_backbone_filtered_coverage` 为早期 58/21 子集）；2026-12-08 起全部 27 组 `final/rfdscreening/bbscreening_benchmark/*_filtered/` 已刷新为完整受体 `0.70` VDW 口径，旧口径交付归档于 `final/rfdscreening/bbscreening_benchmark/legacy_pre070/`。

复用声明的RFD、RFD4和BoltzGen完整参考数据，保留原配对范围、预算槽位与几何阈值，分析筛选前后覆盖。

人工定义为`config.yaml`；`run.sh`调用公共目录中对应的专用实现，依次完成该研究声明的流程与可读结果导出。

- [原始方法与结果说明](merlin/original_definition/README.md)
- [完整运行与分析证据](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage)
- [已有分析（RUNS）](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_backbone_filtered_coverage/results)

```bash
bash run.sh
```

历史settings和run状态保持原执行事实。独立复现使用新输出位置；本次整理直接迁移已有数据。
