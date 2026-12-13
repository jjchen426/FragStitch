# Plan04 检查点二：七池全量 AF3 与事前锁定配对评价

七个正式候选池完成全量标注，共 3502 个唯一 `(pdb, sequence)`、8130 条父体→子代生成记录，缺失标签为 0。检查点一探针共有 3805 条池内去重完整链；其与共同首轮合并得到 2169 个输入。正式第二轮沿用事前锁定的独立 broad/disputed 种子，额外带来 1333 个唯一输入；两类子代各自列示。

七池第二轮反馈组为 **28/105 Hit**、静态组为 **29/105 Hit**；两臂相对共同首轮分别净添 **0、0** 个合格终态姿势。完整探针池和正式生成池分别存在 **18、15** 个相对首轮的新合格簇（均为各池内计数之和）；正式生成池共 3959 条去重设计链。全量产出与已送验 15 条的终态覆盖可直接对照，后续子代选样研究应以该覆盖差额为对象，另立受控比较。

父体特征诊断中，最低 seed 原锚支持度对 Hit 率的整靶留出均方误差较训练均值预测改善 **31.7%**；其池内秩相关为 **0.054**，主模型 ipTM 的池内秩相关为 **0.255**。新终态产率预测中，优于训练均值预测的特征数为 **0/7**。这些读数分别描述跨靶 Hit 率预测、池内父体排序和新终态发现。

## 事前锁定的配对读数

每池共同首轮 15 条；两臂第二轮各 15 个送验槽位，空槽保留分母。每臂续拼预算为 `15 × 2 × 128 = 3840` 次冻结 V3 原生评估。8 份共享宽探索、7 份争议父体；算子、种子规则与子代排序相同，争议父体来源为唯一组间变量。父体分配和子代名单在读取子代预测标签前保存，所有原始 pre-oracle 文件保持原样。

Hit 要求设计态严格 `0.70` 审计通过、主模型肽 pLDDT `>70`、ipTM `>0.70`、受体全局对齐后设计–预测肽四原子骨架 RMSD `<2.5 Å`。High 在 Hit 基础上要求 pLDDT `>85`、ipTM `>0.85`。主模型沿用冻结 V3：肽 pLDDT 降序、ipTM 降序、最小 PAE 升序、seed/sample 升序。

终态姿势在统一受体坐标系中对主模型预测骨架分簇，严格 `<2.5 Å` 合并；先放共同首轮，再按与臂无关的序列/候选编号顺序放两臂子代，统一标签后统计各臂相对首轮净增簇。`2.0 Å` 敏感性仅改变分簇半径，Hit 判据保持不变。

| Pool | R1 Hit/High/Pose | Static Hit/High/+Pose | Feedback Hit/High/+Pose | Delta 2.5A | Delta 2.0A |
| --- | --- | --- | --- | --- | --- |
| 3plu_b | 0/0/0 | 0/0/0 | 0/0/0 | 0 | 0 |
| 3plu_c | 1/1/1 | 2/2/0 | 2/2/0 | 0 | 0 |
| 2cny_b | 15/15/3 | 9/9/0 | 9/9/0 | 0 | 0 |
| 2cny_c | 7/7/3 | 14/14/0 | 13/13/0 | 0 | 0 |
| 4lzf_e0 | 3/2/3 | 3/3/0 | 3/3/0 | 0 | 0 |
| 5j3q_e0 | 0/0/0 | 0/0/0 | 0/0/0 | 0 | 0 |
| 5ei3_e0 | 2/2/1 | 1/1/0 | 1/1/0 | 0 | 0 |

| Suite | Pools | R1 Hit | Static Hit/High/+Pose | Feedback Hit/High/+Pose | Delta 2.5A | Delta 2.0A |
| --- | --- | --- | --- | --- | --- | --- |
| prespecified_pair | 3plu_c, 2cny_b | 16 | 11/11/0 | 11/11/0 | 0 | 0 |
| geometric_novelty_pair | 3plu_c, 5ei3_e0 | 3 | 3/3/0 | 3/3/0 | 0 | 0 |
| all_seven_pools | 3plu_b, 3plu_c, 2cny_b, 2cny_c, 4lzf_e0, 5j3q_e0, 5ei3_e0 | 28 | 29/29/0 | 28/28/0 | 0 | 0 |

`prespecified_pair` 为事前优先双池 `3plu_c + 2cny_b`；`geometric_novelty_pair` 为检查点一几何推荐双池 `3plu_c + 5ei3_e0`。全部七池对应五个不同 PDB，同一 PDB 的不同池分别给出条件性结果；汇总加和的单位是池。

事前优先双池中，反馈组相对静态组的终态净增量为正的池数为 **0/2**。原协议的后续停止条件为两池净增量均不大于零，结果 JSON 中保留 `prespecified_stop_feedback_expansion`；本轮七池全量评价均完整执行。

## 分 seed 共识与单主模型选父

| Pool | Eligible / 15 | Changes vs static / 7 | Changes vs primary / 7 |
| --- | --- | --- | --- |
| 3plu_b | 4 | 0 | 2 |
| 3plu_c | 1 | 1 | 2 |
| 2cny_b | 14 | 3 | 3 |
| 2cny_c | 14 | 5 | 4 |
| 4lzf_e0 | 1 | 1 | 0 |
| 5j3q_e0 | 0 | 0 | 0 |
| 5ei3_e0 | 5 | 1 | 0 |

分 seed 共识采用原定同一接触模式下每 seed 至少 `3/5` 次保住原锚的规则；`parent_to_offspring_diagnostics.csv` 保留 N、C 方向分别的三个 seed 计数、同模式计数和主模型接触比例。逐池 `allocation_plan.json` 保留两种选父方法的具体名单。两端续拼预算继续等分，端推荐只作诊断。

## 全池父子诊断

| Pool | Cohort | Chains | Sequences | Hit | High | +Pose | Conf-pass alternative | High-conf alternative | High-conf refold |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3plu_b | probe | 550 | 246 | 0 | 0 | 0 | 345 | 47 | 47 |
| 3plu_b | paired_generated | 429 | 141 | 0 | 0 | 0 | 300 | 79 | 78 |
| 3plu_c | probe | 502 | 255 | 14 | 14 | 0 | 293 | 5 | 0 |
| 3plu_c | paired_generated | 446 | 201 | 11 | 11 | 0 | 285 | 12 | 2 |
| 2cny_b | probe | 485 | 308 | 463 | 460 | 3 | 22 | 22 | 21 |
| 2cny_b | paired_generated | 594 | 305 | 566 | 566 | 2 | 28 | 28 | 28 |
| 2cny_c | probe | 565 | 307 | 427 | 426 | 3 | 138 | 138 | 135 |
| 2cny_c | paired_generated | 780 | 360 | 526 | 526 | 2 | 254 | 253 | 252 |
| 4lzf_e0 | probe | 705 | 445 | 135 | 79 | 4 | 411 | 134 | 132 |
| 4lzf_e0 | paired_generated | 721 | 417 | 159 | 116 | 3 | 421 | 188 | 179 |
| 5j3q_e0 | probe | 439 | 247 | 17 | 4 | 3 | 21 | 0 | 0 |
| 5j3q_e0 | paired_generated | 422 | 216 | 7 | 2 | 3 | 17 | 0 | 0 |
| 5ei3_e0 | probe | 559 | 274 | 135 | 109 | 5 | 186 | 73 | 73 |
| 5ei3_e0 | paired_generated | 567 | 263 | 136 | 93 | 5 | 229 | 77 | 74 |

`probe` 使用首轮全部 15 个父体、每父体相同 256 次预算，是父体特征比较的主队列。`paired_generated` 包括正式配对续拼的全部子代，其父体分配已经由两臂协议决定，作为完整的补充结果列出。池内链去重按序列＋精确设计骨架；不同父体的生成溯源全部保留。每父体 Hit 率按该父体的去重完整链计，新增终态姿势产率按新增独立合格簇数除以其去重链数计；另存序列 Hit 率和新姿势命中链比例。

口袋内替代姿势要求设计–预测 RMSD 未通过 Hit 门槛，且预测接触的受体残基中至少一半属于声明表位。`Conf-pass alternative` 使用 pLDDT `>70`、ipTM `>0.70`；`High-conf alternative` 进一步要求 pLDDT `>85`、ipTM `>0.85`。高置信重折叠子集还要求冻结 V3 机制分类为 `backbone_refold_in_site`。以上均单独计数，均不进入 Hit、High 或合格终态净增统计。

| Outcome | Parent feature | Pooled rho | Within-pool rank r | LOPO MSE reduction |
| --- | --- | --- | --- | --- |
| offspring_hit_rate | consensus_min_seed_support | 0.649 | 0.054 | 0.317 |
| offspring_hit_rate | consensus_eligible | 0.618 | 0.017 | 0.277 |
| offspring_hit_rate | parent_iptm | 0.677 | 0.255 | 0.189 |
| offspring_hit_rate | parent_plddt | 0.622 | 0.130 | 0.169 |
| offspring_hit_rate | primary_original_anchor | 0.527 | 0.063 | 0.114 |
| offspring_hit_rate | parent_sbb_soft | 0.603 | -0.209 | 0.111 |
| offspring_hit_rate | primary_contact_retention | 0.495 | 0.177 | 0.049 |
| offspring_new_pose_yield_rate | primary_original_anchor | -0.023 | 0.005 | -0.010 |
| offspring_new_pose_yield_rate | primary_contact_retention | -0.093 | 0.037 | -0.010 |
| offspring_new_pose_yield_rate | parent_iptm | -0.027 | -0.071 | -0.018 |
| offspring_new_pose_yield_rate | consensus_eligible | 0.070 | 0.086 | -0.025 |
| offspring_new_pose_yield_rate | parent_plddt | -0.109 | -0.077 | -0.030 |
| offspring_new_pose_yield_rate | consensus_min_seed_support | 0.006 | -0.058 | -0.032 |
| offspring_new_pose_yield_rate | parent_sbb_soft | -0.031 | -0.287 | -0.259 |

特征关联以 105 个等额探针父体为单位，分别报告总体 Spearman、池内去均值的秩相关。跨靶预测使用固定的一元线性回归：整组留出一个 PDB，其全部候选池一同留出；标准化仅使用训练靶；预测率截在 `[0,1]`，与训练靶平均率比较均方误差，并等权汇总五个测试靶。正的 `LOPO MSE reduction` 表示优于该均值基线。该诊断用于描述跨靶可迁移的父体信号，未用于修改配对选父、子代排序或生成参数。

## 缓存、计算与交付

共享库原有 313 个完整输入直接复用；从其他只读缓存原子复制 45 个；新推理 3144 个。新增共享文件约 1484.3 MiB，分阶段 GPU 运行墙钟合计 1.70 小时。13 个历史输入的原始输入 JSON 已不可用，保留该溯源状态；其 15 模型网格、受体/肽序列、坐标与置信度均已核验。

新条目仅在本试验 staging 中写入、核验，随后通过 Linux `RENAME_NOREPLACE` 原子发布，已有共享路径保持不覆盖。坐标为 `.cif.zst`，仅保留轻量置信度、排序、接触摘要。输入 JSON 独立保存至共享 `prepared_inputs`；其所引用的受体资产持续保留。全量复验缺失为 0 后清理本试验 staging/JAX 编译缓存。

- [逐池配对 CSV](checkpoint2_2x15_summary.csv) · [完整结果 JSON](checkpoint2_2x15_summary.json)
- [父体诊断 CSV](parent_to_offspring_diagnostics.csv) · [全部子代标签 CSV.gz](all_continuation_af3_metrics.csv.gz)
- [入库审计](shared_af3_ingestion_audit.json) · [特征关联详情](parent_feature_associations.json)
- [配对比较 PNG](figures/checkpoint2_paired_comparison.png) · [SVG](figures/checkpoint2_paired_comparison.svg)
- [父体信号 PNG](figures/parent_feature_prediction.png) · [SVG](figures/parent_feature_prediction.svg)

本结果覆盖固定七池、五个蛋白与当前两轮算力；靶间验证的独立单元为五个蛋白。AF3 自洽结果仍需独立物理或实验验证。冻结 V3 核心未修改，生成器和共识阈值未调参。
