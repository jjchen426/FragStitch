# RFD4原始5mer的k1与k16几何质量

2026-11-24完成全部383,400条原始5mer的主链几何检查。k16条件有180,921/191,700条通过全部检查，比例94.38%。k1条件有3,720/191,700条通过，比例1.94%。91个共同靶点的整链通过率均在k1条件下下降。

## Scope

评价对象为每条生成文件中的完整线性5mer主链N、Cα、C、O。线性参考有67个靶点、1,329个热点，每条件132,900个样本。环肽参考有24个靶点、588个热点，每条件58,800个样本。各热点均保留原有100个样本。原始文件全部成功读取，坐标均为有限值。

k16按热点替换368个线性修正热点和176个环肽参考修正热点。k1的环肽来源合并原运行124个热点与刷新运行464个热点。来源路径取已有完整NPZ。采用全部共同RFD4靶点和全部原始样本，统计单位为一条原始5mer。

## Results

| Check | k16 | k1 |
| --- | ---: | ---: |
| All 15 intraresidue bonds | 95.92% | 33.07% |
| All 4 native peptide C–N bonds | 98.35% | 3.21% |
| All 4 native peptide geometries | 98.34% | 2.32% |
| Self-sterics | 99.9995% | 65.09% |
| Complete backbone geometry | 94.38% | 1.94% |

| Reference | Samples per condition | k16 complete pass | k1 complete pass |
| --- | ---: | ---: | ---: |
| Linear | 132,900 | 128,385 / 96.60% | 2,808 / 2.11% |
| Cyclic-reference | 58,800 | 52,536 / 89.35% | 912 / 1.55% |

表中比例按全部样本汇总。逐靶点等权均值也保存在汇总结果中，全部靶点的该均值分别为95.17%与2.10%。

原生C–N键长的第5至第95百分位区间分别为k16的1.254–1.389 Å和k1的0.865–3.141 Å。逐个C–N键的范围通过率分别为99.58%与36.99%，分母均为766,800个键。

## Geometry

残基内部允许范围为N–Cα 1.35–1.55 Å、Cα–C 1.40–1.65 Å、C–O 1.15–1.35 Å。每条5mer的四个原生肽键检查C–N 1.20–1.45 Å、Cα距离、两项键角、ω和羰基平面几何。相邻残基的非成键主链原子距离须≥1.65 Å，非相邻残基主链原子距离须≥1.8 Å。完整几何要求以上检查同时通过，全部区间包含边界。

计算复用共享主链几何函数。测量保留每个原始5mer的残基顺序和四条原生肽键。统计范围限定于5mer自身。周期二面角的汇总使用到允许中心的最短角距离。

每个条件、靶点的向量化整链结果均与共享逐结构检查函数抽查一致。独立直接解析8条原始结构，覆盖两类参考与两个k条件，九项键长和角度及非相邻最短距离与保存结果在1e-8 Å或度容差内一致。

## Sampling endpoint

三份k1有效配置均记录60步、t_lim_ode=0.95、save_states=false、save_trajectory_every=0、dump_noisy_trajectories=false。现有原始输出保存最终生成CIF。

当前Jun安装的采样器在t>0.95时采用确定性更新，时间日程终点为t=1。最后的骨架Cα与潜变量经全原子解码后输出结构。该流程给出末段随机注入的代码行为，60步结束时实际残余误差仍需末段状态测量。

迁移记录核对了13个benchmark脚本。Merlin采样器与当前Jun模型源码之间的版本对应仍待核实。当前结论适用于已有k1、60步运行的最终原始5mer几何质量。采样步数、随机历史、模型预测和解码对异常的贡献仍待对照。

## Files

- [可读比较表](../../../runs/rfdscreening/20261124_rfd4_tsr_geometry_quality/results/comparison.csv)
- [逐靶点结果](../../../runs/rfdscreening/20261124_rfd4_tsr_geometry_quality/results/target_summary.csv)
- [键长分布与通过计数](../../../runs/rfdscreening/20261124_rfd4_tsr_geometry_quality/results/summary.json)
- [来源队列](../../../runs/rfdscreening/20261124_rfd4_tsr_geometry_quality/cohort.json)
- [核对记录](../../../runs/rfdscreening/20261124_rfd4_tsr_geometry_quality/results/verification.json)

原始逐样本几何量、来源路径和通过标记保存于运行目录的results/metrics。人工配置为[config.json](config.json)，运行设置与状态保存在对应运行目录。

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -u -B method_development/rfdscreening/20261124_rfd4_tsr_geometry_quality/analyze.py
```

公共测量函数集中在[geometry_quality.py](../20261116_bbscreening/final_analysis/geometry_quality.py)；本目录`analyze.py`继续读取本实验配置并汇总原固定队列。
