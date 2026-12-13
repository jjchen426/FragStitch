# 单热点RFD4采样步数与5mer几何

后续片段拼接与参数测试采用k=16的5mer数据。本实验作为k1几何问题诊断记录保存，数据选择见[拼接计划](../../fragment_stitch/PLAN.md)。

2026-11-24完成四组400条原始5mer及每条13帧Cα轨迹的分析。k=1从60步增加至120与240步后，完整骨架几何通过率由4%升至84%与94%。同一热点的k=16、60步通过率为100%。

## Results

每条件100条原始线性5mer，全部原始样本进入分母。相邻Cα距离区间为每条件400个距离的第5至第95百分位。完整骨架条件沿用原始5mer几何检查中的残基内键长、四个原生肽键的键长和角度及自身空间冲突检查。

| k | Steps | Intraresidue pass | Native C–N pass | Full backbone pass | Cα–Cα P5–P95 (Å) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 60 | 100/100 | 100/100 | 100/100 | 3.693–3.888 |
| 1 | 60 | 32/100 | 6/100 | 4/100 | 2.368–5.269 |
| 1 | 120 | 95/100 | 86/100 | 84/100 | 3.641–3.946 |
| 1 | 240 | 100/100 | 94/100 | 94/100 | 3.692–3.928 |

240步剩余6条均存在原生C–N键长超出1.20–1.45 Å的问题，越界键长为1.174–1.534 Å。全部100条均通过残基内部键长与自身空间冲突检查。

k=1、60步在末帧的采样状态与该步干净结构预测的Cα RMS差中位数为0 Å，第95百分位为2.13×10⁻⁷ Å。该干净预测的相邻Cα距离第5至第95百分位仍为2.369–5.270 Å。t=0.997392时的干净预测与末帧预测之间，5个Cα的直接RMS差中位数仅0.00153 Å。末段预测已经稳定在几何失真的骨架附近。

增加步数显著改善最终预测的几何质量，支持k=1在60步下存在采样精度不足的解释。本轮同时加密骨架与潜变量的积分日程，结果适用于1v1t–A98、单seed及60–240步范围。

四组使用相同seed，首帧干净预测存在差异，跨条件采用独立样本组的分布比较。历史同热点的60步完整通过数为k1的2/100、k16的100/100，本次复测分别为4/100与100/100。采样末帧与写出结构的肽Cα刚体拟合后最大原子偏差小于0.00085 Å，400条轨迹均通过坐标核验。

[条件比较表](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/results/comparison.csv) · [轨迹汇总](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/results/trajectory_summary.csv) · [完整数值](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/results/summary.json) · [核验记录](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/results/verification.json)

## Method

在1v1t已有输入的首个热点A98上，比较k=1的60、120、240步与k=16的60步。每条件保留100条原始线性5mer，共400条，seed42。热点按输入顺序选定。

四组在同一本机源码与权重下重新生成。受体裁剪、主链坐标条件、序列条件、热点原子、batch100及局部潜变量k=4沿用原实验。120与240步分别按2倍与4倍扩大recycling各阶段宽度和时间日程的tail_steps，保持recycling深度及归一化时间日程形状。

每组保存13个Cα轨迹帧，包含采样末步。x1为当前模型预测的干净骨架，xt为该步更新后的状态。两者分别对应更新前与更新后的时间点。评价原始5mer自身的键长、键角、二面角及自身空间冲突，并计算轨迹中的相邻Cα距离和两种状态的坐标差。

原生Cα轨迹导出在过滤生成肽占位符时发生76与81个token的索引不匹配。实验入口通过[capture_trajectory.py](capture_trajectory.py)在采样结束后保存原始Cα数组及token标记，随后沿用原生最终结构输出。轨迹以Å为单位保存在每条件raw/diagnostic_trajectories目录的NPZ中。首轮日志与配置保存在运行目录的_work/attempt_1记录中。实际contig转换后，生成肽链为B，受体链为A。

各步数组在共同采样坐标系中比较。最终结构写出会恢复受体条件几何并对齐坐标，末帧验证采用生成肽自身的刚体拟合及内部距离，另保留受体对齐差异。步数比较采用同一seed的独立采样，两个表示的时间网格同时加密，统计单位为每条件100条5mer。

人工配置见[config.json](config.json)，运行入口见[run.py](run.py)。完整输出位于[runs目录](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic)。

```bash
/home/junjiechen/miniforge3/envs/chembio/bin/python -B method_development/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/run.py
/home/junjiechen/install/RFdiffusion4-proteina/run.sh python /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261123_rfd4_hyperparams/k1_step_diagnostic/analyze.py
```
