# 骨架覆盖与连续窗口召回

来源运行：`/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261126_linear_10mer_bb_ca_tsr_k16`。参考：linear；生成长度：10；每热点样本数：100。

每靶点保留逐残基最小RMSD、连续窗口最小RMSD和完整NPZ记录；模型根目录保存覆盖率与召回率。全部CSV数值为每热点完整样本池的终点结果，比例单位为%。

GraphPad导入：coverage.csv用Target作行标签、所选阈值的Coverage列作Y；recall.csv先筛选Length，再用对应Recall列作Y。逐残基最小值可按Interface筛选；窗口最小值按Length和Interface_residues筛选。覆盖率与召回率使用0–100百分数。

逐残基默认阈值为1.5 Å，补充1和2 Å；整窗口默认阈值为2.5 Å，补充2、1.5和1 Å，均使用严格小于。受体N/CA/C/O拟合后，在同一坐标系计算肽主链RMSD。窗口按N→C对应，环肽仅沿已保存的主链连接跨末端。

覆盖率分母为天然界面残基数；窗口召回分母为相应长度且包含至少一个界面残基的连续窗口数。窗口CSV同时保留非界面窗口。Start/End为天然肽1起始位置，跨末端窗口可出现Start大于End。Residue保存原始链号、残基号、插入码和残基名。空值表示无有效匹配或分母为零。

仅纳入全部计划热点均完成完整预算且样本文件齐全的靶点；不可评价样本保留预算、状态及错误记录。NPZ保存全部样本的逐窗口RMSD、最优生成起点、天然拓扑、原始路径及参数；原始结构保存在来源运行。10/20/30/50/75/100采样点的五次随机重采样可从NPZ重新计算。

| Model | Complete / Expected | Omitted targets |
| --- | ---: | --- |
| rfd4 | 67 / 67 | — |
