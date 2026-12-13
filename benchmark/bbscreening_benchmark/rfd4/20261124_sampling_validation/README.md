# RFD4采样参数验证

五个预定热点、12个既有k/sigma/步数组合，每条件每热点100个5mer。配置保留原条件顺序、目标、seed及模型设置。

人工定义为`config.yaml`；`run.sh`调用公共目录中对应的专用实现，依次完成该研究声明的流程与可读结果导出。

- [原始方法与结果说明](merlin/original_definition/README.md)
- [完整运行与分析证据](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation)
- [已有分析（RUNS）](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_sampling_validation/results)

```bash
bash run.sh
```

历史settings和run状态保持原执行事实。独立复现使用新输出位置；本次整理直接迁移已有数据。
