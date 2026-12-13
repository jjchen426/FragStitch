# RFD4 5mer TSR k=16：linear

本条件归组于`20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/`，原实验为2026-11-22的热点原子修订。人工配置保存在[config.yaml](config.yaml)，现有prepared inputs继续限定于66个靶点、368个修订热点，每热点100条5mer，seed42，合计36,800个原生生成槽位。模型参数、受体裁剪、热点原子及实际生成分组沿用原记录。

当前完整分析在67个靶点、1,329个热点内按热点选择来源：修订热点采用本条件输出，其余961个热点采用原条件输出，每热点保留100个槽位。公共分析入口独立合并已有缓存；本配置及原生任务清单继续描述原修订子集。

[完整运行与来源记录](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)保存原始输出、配置、状态及合并分析；[结果入口](../../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)保存已导出的读取结果。公共绘图使用[plot_benchmark_comparisons.py](../../20261116_bbscreening/final_analysis/plot_benchmark_comparisons.py)读取完整条件。

如需重新生成，复制本配置并将`output_dir`、`final_dir`指定为新的独立运行目录，再调用共享`benchmark_model/run_benchmark.py --config <新配置>`。当前混合来源目录用于保存历史结果和完整分析。
