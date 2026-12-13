# BBscreening experiment

原热点条件继续作为历史对照保存。当前新热点RFD4 5mer的k1/k8/k16统一见[TSR参数目录](../20261123_rfd4_hyperparams/README.md)，其中[linear k16](../20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)的完整分析范围为67靶点、1,329热点、每热点100槽位，共132,900槽位。3、4、6、7、8mer保持展开。目录迁移与完整分析核验已完成。 线性RFD来源运行已合并64/67靶点、1,253/1,329热点的125,300个样本；4dg3、5njc、5onp合计76热点、7,600槽位仍待完成，运行保持暂停。

本实验使用67例PepSet天然蛋白–多肽复合物，在已知表位热点上比较固定长度短肽骨架生成。公共运行代码集中在[benchmark_model/](benchmark_model/README.md)，生成、参数、输出位置、暂停续跑和自动分析见该指南；精简导出与绘图见[final_analysis/](final_analysis/README.md)。

自2026-11-24起，RFD4不同长度任务采用常驻展开目录，完整运行入口为[3mer](../../../runs/rfdscreening/20261116_bbscreening/benchmark_rfd4_3mer/)、[4mer](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_4mer/)、[6mer](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_6mer/)、[7mer](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_7mer/)、[8mer](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_8mer/)。这些长度用于参数尚未定型阶段的探索，作为历史参考保留；5mer运行和共享输入沿用现有位置。

## Configurations

两份人工配置独立保存生成条件，共用同一份67例结构清单、裁剪规则和1,329个5 Å表面热点。

| Config | Model | Length | Seed | Samples / hotspot | GPUs |
| --- | --- | ---: | ---: | ---: | ---: |
| [config.yaml](config.yaml) | RFD4 → BoltzGen → RFD | 5 | 42 | 100 | 6 |
| [config_rfd4_3mer.yaml](config_rfd4_3mer.yaml) | RFD4 | 3 | 42 | 100 | 8 |

使用已有`chembio`环境，从本目录显式选择配置。原5mer条件的启动或续跑命令：

```bash
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B benchmark_model/run_benchmark.py --config config.yaml
```

独立RFD4 3mer条件的启动或续跑命令：

```bash
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B benchmark_model/run_benchmark.py --config config_rfd4_3mer.yaml
```

每份配置使用一个整数`peptide_length`，并指定自己的运行目录和分析目录。5mer沿用`runs/rfdscreening/20261116_bbscreening/benchmark_model_5mer/`及对应`final/`；3mer使用同级`benchmark_rfd4_3mer/`。两者共用`runs/rfdscreening/shared/20261116_bbscreening/inputs/`。改变长度、seed或预算时使用独立配置及新的输出、分析目录。

## Research navigation

- [实验方案](PLAN.md)：队列、热点、裁剪与模型比较设计。
- [数据集报告](../../../runs/rfdscreening/20261116_bbscreening/results/dataset_selection/report.md)、[67例主名单](../../../runs/rfdscreening/20261116_bbscreening/results/dataset_selection/selected_complexes.csv)、[结构清单](pdb_paths.txt)；历史选择条件保存在[dataset_config.yaml](dataset_config.yaml)。
- [指标与历史模型比较](final_analysis/README.md#historical-comparisons)：5mer完整/裁剪配对结果及采样覆盖曲线。
- [结构相似性报告](../../../runs/rfdscreening/20261116_bbscreening/results/redundancy/structure_similarity.md)、[结合模式复核](../../../runs/rfdscreening/20261116_bbscreening/results/redundancy/binding_mode_report.md)：对应`analyze_structure_similarity.py`与`analyze_binding_mode_redundancy.py`。
- [5mer序列恢复分析](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_5mer/results/sequence_recovery/rfd4_sequence_space.md)：对应`analyze_sequence_recovery.py`。
- [环肽参考实验](../20261117_bbscreening_cyclic/README.md)：使用同一公共入口与分析实现。

`select_dataset.py`与`supplement_dataset.py`复现历史数据集选择；`plot_rfd4_crop_comparison.py`和`analyze_sequence_recovery.py`保留原5mer分析口径。完整运行数据保存于`runs/`，汇总表、报告与图保存在配置指定的`final_dir`。

## Replayed-sample repair

2026-11-23按原配置连续重跑4FII/A32和5V3R/A142，各生成100个5mer，seed42、batch分别为20和25，骨架/潜变量TSR k保持16/4。原两组分别只有80和50个坐标唯一的结构；替换后每组100个结构均有效且坐标唯一。200个原始结构及对应元数据已原位覆盖，其他热点结构保留。

逐热点分析、靶点/模型汇总、20261123采样比较缓存与线性图、多样性统计已同步更新。1.5 Å下的全靶点覆盖仍分别为6/6和6/8。`final`未写入，通用断点续跑实现未修改。

原始命令、完整生效配置和替换记录分别保存于[4FII修复记录](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_5mer/_work/rfd4/4fii/repair_20261123/repair.yaml)及[5V3R修复记录](../../../runs/rfdscreening/20261116_bbscreening/benchmark_model_5mer/_work/rfd4/5v3r/repair_20261123/repair.yaml)。[refresh_repaired_hotspots.py](refresh_repaired_hotspots.py)复用原分析函数，按原队列和重采样顺序更新这两组涉及的派生表与图。
