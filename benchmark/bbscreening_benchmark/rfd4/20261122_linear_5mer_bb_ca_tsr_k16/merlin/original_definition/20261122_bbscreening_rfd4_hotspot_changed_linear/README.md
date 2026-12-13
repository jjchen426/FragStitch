# RFD4热点原子补充实验：线性肽

自2026-11-24起，RFD4不同长度任务采用常驻展开目录，完整运行入口为[3mer](../../../runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/benchmark_rfd4_3mer/)、[4mer](../../../runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/benchmark_rfd4_4mer/)、[6mer](../../../runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/benchmark_rfd4_6mer/)、[7mer](../../../runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/benchmark_rfd4_7mer/)、[8mer](../../../runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear/benchmark_rfd4_8mer/)。这些长度用于参数尚未定型阶段的探索，作为历史参考保留；5mer配置与结果已归入[linear k16](../20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)，共享输入保留原位置。目录迁移与完整分析核验已完成。下文保留历史执行分工。

计划见[PLAN.md](PLAN.md)。本目录保留3、4、6、7、8mer配置；5mer配置见[linear k16 config.yaml](../20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/config.yaml)。原执行分工为5mer和3mer由junjiechen执行，4、6、7、8mer由Merlin执行。hotspot_selection.json中的原逐热点owner标记适用于5、3两个长度，完整执行归属见其中length_ownership。

顺序启动脚本位于../20261122_bbscreening_rfd4_hotspot_changed_linear/run_rfd4_supplements.sh。原本机执行顺序为线性5mer、环肽5mer、线性3mer、环肽3mer，随后退出。当时线性5mer由外层等待程序接续，原调度器和模型进程连续运行。每热点100个样本、seed42，GPU0–5及已有4090批量策略保持。日志保存到各自runs目录的sequence_<长度>mer.log。

本来源子集共225个热点：原本机承担两个长度、450个热点任务；另外四个长度、900个热点任务由Merlin执行。公共入口继续使用../20261116_bbscreening/benchmark_model/run_benchmark.py，模型输入与科学参数不因调度调整而改变。

受体和参考结构复用原共享输入。inputs/hotspots_mapping.csv保留源行顺序及身份映射。原生生成配置与task保留实际子集范围，执行记录与数据继续保存在所属运行目录。当前k16完整分析每长度纳入67靶点、1,329热点、132,900槽位，其中368个修订热点采用新结果，961个未修改热点继承原结果；完整结果正在统一导出与核验。5mer数据见[新运行入口](../../../runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)，可读结果见[新final入口](../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16/)。
