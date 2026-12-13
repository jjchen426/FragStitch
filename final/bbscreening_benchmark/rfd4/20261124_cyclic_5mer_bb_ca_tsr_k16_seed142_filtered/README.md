# 几何筛选后的骨架覆盖与连续窗口召回

来源运行：`runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_cyclic_5mer_bb_ca_tsr_k16_seed142`。参考：cyclic；生成长度：5；每热点样本数：100。

每个完整靶点保留逐残基最小RMSD、连续窗口最小RMSD、完整NPZ和filter.csv；模型根目录汇总覆盖率、窗口覆盖率、窗口召回率与筛选计数。全部比例为每热点原始样本预算下的终点结果，单位为%。

GraphPad导入：coverage.csv用Target作行标签、所选阈值的Coverage列作Y；recall.csv先筛选Length，再用对应Recall列作Y。逐残基最小值可按Interface筛选；窗口最小值按Length和Interface_residues筛选。覆盖率与召回率使用0–100百分数。

逐残基默认阈值为1.5 Å，补充1和2 Å；整窗口默认阈值为2.5 Å，补充2、1.5和1 Å，均使用严格小于。受体N/CA/C/O拟合后，在同一坐标系计算肽主链RMSD。窗口按N→C对应，环肽仅沿已保存的主链连接跨末端。

覆盖率分母为天然界面残基数；窗口召回分母为相应长度且包含至少一个界面残基的连续窗口数。窗口CSV同时保留非界面窗口。Start/End为天然肽1起始位置，跨末端窗口可出现Start大于End。Residue保存原始链号、残基号、插入码和残基名。空值表示无有效匹配或分母为零。

仅纳入全部计划热点均完成完整预算且样本文件齐全的靶点；不可评价样本保留预算、状态及错误记录。NPZ保存全部样本的逐窗口RMSD、最优生成起点、天然拓扑、原始路径及参数；原始结构保存在来源运行。10/20/30/50/75/100采样点的五次随机重采样可从NPZ重新计算。

| Model | Complete / Expected | Omitted targets |
| --- | ---: | --- |
| rfd4 | 24 / 24 | — |

## Geometry filter

整条生成肽主链通过内部几何检查和受体冲突检查后才计算参考RMSD。RFD4 与 BoltzGen 逐一检查生成肽主链 N/CA/C/O 与同一扩散产物自带受体的全部非水重原子（含侧链）；初代 RFD（仅输出主链受体）对齐至完整晶体参考受体的全部非水重原子。只要一对原子的距离严格小于两者范德华半径和的 0.70 倍，就过滤该样本。不合格及无法评价样本保留原预算槽位，RMSD记录为inf。主链完整的UNK也参与检查。

filter.csv为每个passed样本保留一行，为filtered样本列出内部几何违规，并为每个发生受体冲突的肽原子保留距离与阈值之比最小的一对。Value为实测值，Allowed为允许范围。invalid记录读取或受体映射错误。样本数见filter_summary.csv。Sample为零起始样本槽位，原始文件路径见NPZ的generated_path。

filter_summary.csv按靶点、热点汇报Generated、Passed、Geometry_failed及Invalid，满足Generated=Passed+Geometry_failed+Invalid。缺失文件不计入Generated；未完成预算的靶点只导出筛选明细，不进入覆盖率汇总。

window_coverage.csv按合格连续窗口覆盖的天然界面残基并集计算比例，分母为全部天然界面残基；recall.csv继续按命中的连续窗口数量计算比例。

筛选阈值在backbone_geometry.py的THRESHOLDS中定义，允许范围包含边界。修改阈值后需重新筛选，导出时核对缓存与当前阈值一致。

```json
{
  "N_CA_A": [
    1.35,
    1.55
  ],
  "CA_C_A": [
    1.4,
    1.65
  ],
  "C_O_A": [
    1.15,
    1.35
  ],
  "C_N_A": [
    1.2,
    1.45
  ],
  "CA_CA_trans_A": [
    3.5,
    4.1
  ],
  "CA_CA_cis_A": [
    2.7,
    3.4
  ],
  "CA_C_N_deg": [
    105.0,
    130.0
  ],
  "C_N_CA_deg": [
    110.0,
    135.0
  ],
  "omega_max_deviation_deg": 30.0,
  "carbonyl_max_deviation_deg": 35.0,
  "adjacent_min_A": 1.65,
  "nonadjacent_min_A": 1.8,
  "receptor_vdw_fraction": 0.7
}
```
