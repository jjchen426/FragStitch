# RFD4采样参数与原始结构质量

2026-11-24。用户授权在5个靶点上检验骨架TSR k、sigma及采样步数组合，优先比较原始5mer与受体的结构合理性，再评价可用骨架覆盖率。结果只写入同名runs目录。

## 已有证据与假设

此前91个靶点、每条件191,700条5mer的几何检查中，k16与k1在60步的完整主链通过率分别为94.38%与1.94%。单热点1V1T/A98复测中，k1在60、120、240步的通过率为4%、84%、94%。末帧已接近最后一次干净结构预测，但该预测的几何仍会失真，因此本轮检验积分分辨率与采样温度的共同影响。

1. 增加步数若改善同一温度的几何，支持原采样分辨率/预算不足。
2. 中间k值若在较低成本下保持几何并扩展可用覆盖，优先于极端k1。
3. k>1时sigma改变score缩放和噪声抑制开始的时间；k1下sigma恒无效，因此不安排重复条件。

原始CIF的atom_site坐标作为测量对象。单独的coords-with-insertion注释不替换原始坐标；受体主链放回后侧链可能形成新的CA–CB断裂。受体全局形变、局部化学几何与多肽几何分别报告。

## 理论与实现依据

TSR论文Low-Temperature Sampling of Diffusion Models（arXiv:2510.01184，v1第3.2节及附录B）在各向同性高斯情形推导精确score缩放，对充分分离的高斯混合给出渐近近似。该理论支持把温度作为采样变量；条件蛋白模型、耦合的骨架/潜变量、有限积分步数及全原子解码的实际结构质量仍需测量。已直接读取论文的相关HTML段落。

当前实现的缩放为r=(1+a)/(1+a/k)，a=sigma²t²/(1−t)²。k=1时r恒为1，恢复原score；随机阶段仍保留噪声。k>1时较大的sigma使缩放和噪声抑制更早出现。采样器的噪声标准差按1/r缩放；t>0.95进入确定性更新。最终解码器直接保留采样Cα，其他原子由网络预测，因此Cα畸变会传递到原始全原子输出。

对k=4，r达到其初值1与末值4中点时的时间为t=√k/(sigma+√k)：sigma=1、3、12分别对应约0.667、0.400、0.143。sigma主要调整低温修正介入的时间；本轮“提高温度”只作用于骨架Cα，局部潜变量保持k=4。

末端稳定与结构合理性分别检查。模型先将干净预测x̂₁换算为v=(x̂₁−xₜ)/(1−t+10⁻⁵)。在k=1的最后确定性步中，Δt=1−t，因此最终状态在数值上天然接近x̂₁。若干净预测自身包含异常键长，末帧仍可稳定在异常结构上。增加步数后几何改善，支持积分分辨率或网络计算预算不足；当前设计同时增加两者，尚不能将改善单独归因于Euler误差。解码器保留输入Cα而没有执行键几何投影，也使上游Cα畸变直接进入最终输出。

实现位置：`/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/flow_matching/rdn_flow_matcher.py`（TSR与末端更新）、`product_space_flow_matcher.py`（噪声及时间日程）、`partial_autoencoder/decoder.py`（Cα保持）。受体坐标注释的实现位于`utils/structure_export.py`与`transforms/utils/conditioning_utils.py`。

## 固定条件与队列

沿用先前5例环肽参考：3WNF、3P72、4W50、1YF4、1VWB。生成对象仍是线性5mer。先按已有完整NPZ中的固定排序选择每例第一个热点，不使用新生成结果选热点：

| Target | Hotspot | Receptor length |
| --- | --- | ---: |
| 3WNF | A39 | 138 |
| 3P72 | A104 | 220 |
| 4W50 | A104 | 177 |
| 1YF4 | A143 | 223 |
| 1VWB | B108 | 123 |

每个条件/热点通过官方接口seed42生成100条样本；不在批次之间重置随机流。沿用既有受体裁剪、热点原子、C_SEQ和主链C_CRDGRP、checkpoint、latent k4/sigma12、默认噪声调度。批量由既有24GB显卡长度策略选择，保持同一靶点在各条件间相同。8张本机4090各运行一个模型进程，优先派发计算量较大的任务。

## 参数矩阵

| Backbone k | Backbone sigma | Steps | Conditions |
| --- | --- | --- | ---: |
| 1, 2, 4, 8, 16 | 3 | 60 | 5 |
| 1, 2, 4, 16 | 3 | 120 | 4 |
| 1 | 3 | 240 | 1 |
| 4 | 1, 12 | 120 | 2 |

共12条件×5热点×100样本=6,000条。60、120、240步分别使用180、360、720次trunk passes：recycling各阶段宽度和两种表示的tail_steps按同一倍率扩展，保持每段深度和时间日程形状。步数比较同时改变积分分辨率和网络计算预算。相同seed不表示跨不同步数样本逐一配对。

参数选择首先考虑几何质量与受体保持，再考虑经几何筛选的界面覆盖和运行成本。此前按RFD与RFD4差距选择的5例属于调参队列，结论限定于本轮范围。另已核对同一批靶点的10个补充热点及1,000条RFD对照，暂不启动额外生成。

2026-11-24用户补充：考虑到RFD内部C–N键偏短，后续优先考虑保留默认k=16。当前矩阵继续完成，以几何合格片段的实际收益判断是否需要偏离默认参数。

同日按用户要求停止实时监控和进度播报。既定60个生成任务继续在tmux后台执行，完成后自动衔接6,000条新输出与500条RFD对照的统一分析，并将表格与报告保存到本轮run的`results/evaluation`和`results/report`；本轮不写final。

## RFD匹配对照的初步检查

上述5个固定热点的500条已有RFD输出全部可读，完整5mer主链几何通过128/500（25.6%）。2,000个内部C–N键中，547个低于1.20 Å，0个高于1.45 Å；中位数1.237 Å，P5–P95为1.095–1.305 Å。500条均通过残基内部N–Cα、Cα–C、C–O键长检查，主要问题集中在相邻残基的连接。该结果限定于当前5个热点，完整数据保存在本轮run的`results/rfd_reference`，最终矩阵分析使用相同几何规则重新汇总。

天然参考校准：5个参考肽的24个真实连续5mer窗口全部通过同一主链几何标准；这5例均无主链头尾共价连接，因此未添加环绕窗口。原始受体的3,517个已测主链键全部通过。3WNF的B289–B290与4W50的A203–A204各有一个天然omega二面角超出距trans±30°的范围，故受体绝对整链通过率需结合参考已有异常和连续误差指标解释。校准记录为run下`_work/native_geometry_control.json`。

## 分析与运行

复用已有5mer几何函数；全部生成样本进入分母。报告残基内部键长、四条原生C–N键长及角度、主链自身空间冲突；另报告受体主链RMSD、原参考已有异常、新增几何异常，以及参考相对侧链键长/键角变化。覆盖使用受体对齐后的N/CA/C/O：逐残基<1.5 Å，连续窗口整体<2.5 Å；保留原始、仅肽几何合格、肽与受体共同合格的分层结果。

补充规范几何读数使用既有OpenFold的`stereo_chemical_props.txt`逐残基类型均值和标准差，以|z|>6报告宽松离群诊断，包含N–CA–C、CA–C–O与侧链连接。该诊断保留原有通过标记，原参考的离群及新增离群分开统计。原有“完整主链通过”具体指已有键长、肽键角度/二面角与自身排斥组合，不能代替全原子化学质量。受体绝对通过和无新增失败项均作为补充严苛读数，同时报告越界比例和误差分布，避免将少量轻微越界与大范围畸变混为一类。

```bash
cd /home/junjiechen/work/AFscreening
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  method_development/rfdscreening/20261123_rfd4_hyperparams/sampling_validation/run.py
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261123_rfd4_hyperparams/sampling_validation/evaluate.py \
  --manifest runs/rfdscreening/20261123_rfd4_hyperparams/sampling_validation/jobs.json \
  --output runs/rfdscreening/20261123_rfd4_hyperparams/sampling_validation/results/evaluation
```

人工配置为config.yaml。run下jobs.json列出实际命令与来源，settings.json保存生效配置，run.json保存任务状态，results/<condition>/<target>/raw保留原生压缩结构，分析单独位于results/evaluation。现有共享输入与模型代码直接引用，不重复复制。
