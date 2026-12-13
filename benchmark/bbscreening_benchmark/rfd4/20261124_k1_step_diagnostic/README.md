# 单热点RFD4步数诊断

1v1t/A98，seed42，每条件100个5mer。四个条件为k16/60步及k1/60、120、240步；每样本保留13帧轨迹。

人工定义为`config.yaml`；`run.sh`调用公共目录中对应的专用实现，依次完成该研究声明的流程与可读结果导出。

- [原始方法与结果说明](merlin/original_definition/README.md)
- [完整运行与分析证据](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic)
- [已有分析（RUNS）](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results)

```bash
bash run.sh
```

历史settings和run状态保持原执行事实。独立复现使用新输出位置；本次整理直接迁移已有数据。
