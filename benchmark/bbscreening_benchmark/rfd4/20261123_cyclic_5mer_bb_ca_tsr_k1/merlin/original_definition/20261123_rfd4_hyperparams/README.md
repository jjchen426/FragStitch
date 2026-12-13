# RFD4 5mer TSR参数实验

更新：2026-11-25。目录迁移、完整分析合并与final更新已完成，来源与样本核验通过。

本目录保存人工配置与专用代码。六个完整条件直接放在本目录下，条件名下保留各自内容。

| Condition | Dataset | k | Targets | Hotspots | Slots |
| --- | --- | ---: | ---: | ---: | ---: |
| [linear_5mer_bb_ca_tsr_k1](linear_5mer_bb_ca_tsr_k1/) | linear | 1 | 67 | 1,329 | 132,900 |
| [linear_5mer_bb_ca_tsr_k8](linear_5mer_bb_ca_tsr_k8/) | linear | 8 | 67 | 1,329 | 132,900 |
| [linear_5mer_bb_ca_tsr_k16](linear_5mer_bb_ca_tsr_k16/) | linear | 16 | 67 | 1,329 | 132,900 |
| [cyclic_5mer_bb_ca_tsr_k1](cyclic_5mer_bb_ca_tsr_k1/) | cyclic | 1 | 24 | 588 | 58,800 |
| [cyclic_5mer_bb_ca_tsr_k8](cyclic_5mer_bb_ca_tsr_k8/) | cyclic | 8 | 24 | 588 | 58,800 |
| [cyclic_5mer_bb_ca_tsr_k16](cyclic_5mer_bb_ca_tsr_k16/) | cyclic | 16 | 24 | 588 | 58,800 |

六个条件均使用5mer、每热点100槽位，目录中的k表示骨架Cα的TSR参数。k1/k8保留各自完整新热点样本；k16当前完整分析按热点选择修订输出，并继承原条件中原子集合未修改的输出。线性每长度包含368个修订热点和961个继承热点；环肽参考每长度包含176个修订热点和412个继承热点。

生成配置、settings、run状态与原tasks继续记录各次实际生成范围。k16重跑子集和环肽k1 refresh的执行历史单独保留；完整分析范围由条件说明与分析结果记录。

## 专用试验与诊断

- [test_cyclic_5mer_bb_ca_tsr_k1](test_cyclic_5mer_bb_ca_tsr_k1/)：早期5靶点试验，109个热点、10,900槽位，与24靶点完整环肽k1条件独立保存。
- [k1_step_diagnostic](k1_step_diagnostic/)：4个条件、400个生成结构及每样本13帧轨迹。
- [sampling_validation](sampling_validation/)：12个参数条件与5个预设热点，保留原配置、评价及恢复记录。

完整数据见[运行目录](../../../runs/rfdscreening/20261123_rfd4_hyperparams/README.md)，已有及本轮导出结果见[final入口](../../../final/rfdscreening/20261123_rfd4_hyperparams/README.md)。公共生成入口保留在[benchmark_model](../20261116_bbscreening/benchmark_model/README.md)，完整池合并与绘图使用[final_analysis](../20261116_bbscreening/final_analysis/README.md)。

原条件及热点修订条件的3、4、6、7、8mer继续在各自日期目录展开保存。几何筛选复算记录见[比较实验的geometry_refresh](../../../runs/rfdscreening/20261124_rfd_rfd4_boltzgen/_work/geometry_refresh/)。

## Seed重复

[cyclic_5mer_bb_ca_tsr_k16_seed142](cyclic_5mer_bb_ca_tsr_k16_seed142/README.md)：完整环肽新热点队列，24靶点、588热点，每热点100个5mer；k16配置保持，seed改为142。2026-11-25生成及运行内几何筛选均已完成，52,785/58,800个片段通过。

[环肽seed142筛选结果](../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142_filtered/README.md)及[seed42+142合并分析](../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md)已导出。合并复用[plot_combined_seed_coverage.py](../20261116_bbscreening/final_analysis/plot_combined_seed_coverage.py)，传入`--reference cyclic`，直接读取两个已有过滤后结果池。每热点200槽位，五次嵌套重采样；完整预算下逐残基1.5 Å覆盖率71.271%，5残基窗口2.5 Å覆盖率57.567%。

线性seed142定义保存在[linear_5mer_bb_ca_tsr_k16_seed142](linear_5mer_bb_ca_tsr_k16_seed142/config_5mer.yaml)，配置、PDB清单和启动脚本已归入本目录，与run和final同名对应。67靶点、1,329热点、132,900个样本均已完成，128,393个片段通过几何filter。[seed42+142合并分析](../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md)直接读取两个已有过滤后结果池，每热点200槽位；10–200曲线、汇总数据及复现命令保存在该结果入口。
