# 20261116_linear_7mer_old_hotspot_bb_ca_tsr_k16

本实验使用67靶点、1,329热点，生成长度7，seed 42，每热点100个样本。`config.yaml`保存完整声明条件，`run.sh`顺序完成生成、运行内分析、几何筛选和final导出。

旧热点条件由[共享旧热点实现](../../../scripts/old_hotspot/)独立复现：Gly/Pro使用ALL，Ala使用CB，其他残基使用历史固定TIP原子组；Ile为CB/CG2，Thr为CB/OG1，Tyr为CZ/OH。残基纳入沿用重原子最小距离≤5 Å及受体SASA>0。缺失TIP原子仅记录，不切换为主链。

原人工配置与当时说明保存在`merlin/original_definition/`；现有运行的settings、run及原生任务继续记录实际执行事实。原生成参数、分析数值和旧热点实现继续保留，原始结构的保留范围见下文。独立复现时将配置中的输出目录指定为新的运行目录。

- [保留的历史记录](../../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_7mer_bb_ca_tsr_k16/_work/migration/old_hotspot)
- 最终结果（旧热点 `final/` 已于 2026-12-08 退役清理）
- 筛选结果（旧热点 `final/` 与历史 `_filtered` 导出已于 2026-12-08 退役清理）
- [公共运行说明](../../../scripts/benchmark_model/README.md)

```bash
bash run.sh
```

同批 Merlin 实例来源记录见[历史记录](../20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/merlin)。

复现代码保留[历史固定热点实现](../../../scripts/old_hotspot/gen_hot.py)的固定选组与TIP原子表；运行、扫描和导出依赖仅按当前目录结构适配。实例来源记录位于 merlin 历史入口，当前可调用实现位于[共享实现](../../../scripts/old_hotspot/)。原生完成标记使用靶点/执行组名称，样本编号、seed及预算保持。完整旧原子表见[目录方案](../../../PLAN.md#old-hotspot-reproduction)。

## Data retention

2026-11-27已将96,100份未修改热点结构归入[当前完整运行](../../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_7mer_bb_ca_tsr_k16)；被修订热点替代的36,800份旧结构已删除。旧条件的统计表与NPZ数值继续保留，继承样本的路径已同步。涉及已退役结构的重新分析需使用[旧热点独立复现入口](./run.sh)及[共享实现](../../../scripts/old_hotspot/)重新生成。
