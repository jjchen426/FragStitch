# 20261122_linear_6mer_bb_ca_tsr_k16

本实验使用67靶点、1,329热点，生成长度6，seed 42，每热点100个样本。`config.yaml`保存完整声明条件，`run.sh`顺序完成生成、运行内分析、几何筛选和final导出。

原人工配置与当时说明保存在`merlin/original_definition/`；现有运行的settings、run及原生任务继续记录实际执行事实。目录整理保留已有样本、参数和分析数值。独立复现时将配置中的输出目录指定为新的运行目录。

- [完整运行](../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_6mer_bb_ca_tsr_k16)
- [最终结果](../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_6mer_bb_ca_tsr_k16)
- [筛选结果](../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_6mer_bb_ca_tsr_k16_filtered)
- [公共运行说明](../../scripts/benchmark_model/README.md)

```bash
bash run.sh
```

同批原始Merlin源码与分机记录见[历史记录](../20261122_linear_5mer_bb_ca_tsr_k16/merlin)。

当前标准配置使用完整1329热点输入。历史结果中368个修订热点来自补充生成，其余961个热点继承旧运行。原本机来源子集为225热点，`shared/20261122_rfd4_linear/execution_inputs`保留该子集；同级`inputs`保留全部修订热点准备记录。完整新运行使用当前完整共享输入。
