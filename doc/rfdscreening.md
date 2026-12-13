# RFDscreening：多肽表面探索、片段基准与三维片段拼接总纲

更新日期：2026-12-13。本文件是 RFDscreening 的**唯一课题总纲与科学路线真源**（已整合原 `fragment_stitch_roadmap/README.md` 科学框架，专题方案统一位于 [plans/](plans/)，按周实验详报位于 [reports/](reports/)，当前可用数据集速查见 [usable_linear_dataset.md](usable_linear_dataset.md)）。

**其余 4 份唯一活文档入口（一物一主，本页不重复抄写实况台账、可变计数与代码参数）**：
- **实验总台账、实况状态与活跃主线**：[method_development/rfdscreening/INDEX.md](../../../method_development/rfdscreening/INDEX.md)
- **模块架构、状态所有权与统一评价口径（AF3 / 聚类空间 / 热点 / 接触阈值）**：[architecture.md](architecture.md)
- **核心片段拼接引擎、预设与默认参数**：[fragment_stitch/engine/README.md](../../../method_development/rfdscreening/fragment_stitch/engine/README.md)（V1→V3 演进脉络见 [EVOLUTION_V1_TO_V3.md](../../../method_development/rfdscreening/fragment_stitch/EVOLUTION_V1_TO_V3.md)）
- **共享只读资产与片段注册库**：[shared/README.md](../../../method_development/rfdscreening/shared/README.md)

---

## 一、课题定位、长度框架与数据集划分（当前锁定口径）

### 1.1 双核科学命题与三个可分别证伪的子命题
本课题构建**生成模型无关的三维多肽片段拼接与反馈迭代框架**，覆盖表面短肽扫描（`surface/`）、天然界面骨架基准（`bbscreening_benchmark/`）与片段拼接/迭代设计（`fragment_stitch/`），聚焦两个核心问题：
> **在相同位点信息与资源预算下：① 哪些口袋能通过重组上游生成的短片段，获得直接生成遗漏且可独立复核的结合姿势？② 利用已验证的落点与反馈信息，能否进一步提高这部分姿势的交付效率与质量上限？**

三大主张拆分检验、各自止损：
1. **纯拼接优势命题**：固定同一上游生成器、受体位点信息与总预算，纯片段拼接在特定口袋与长度段上独立产出更多或更高质量的原设计恢复终态姿势；
2. **互补覆盖价值命题**：即使在总终态数低于直接生成的长度段，片段重组仍稳定贡献直接生成遗漏的独有结合姿势（正文并列报告总数差、各自独有簇数与预算缩放曲线）；
3. **迭代增益命题（高优先级核心支柱）**：在相同总生成与主验证器预算 $B_{\text{oracle}}=K$ 下，基于已验证落点与反馈信号的渐进式闭环，相对同算子、同预算的静态基线及均匀分配基线提升有效独立终态姿势的交付效率或质量上限。

### 1.2 长度范围与验证数据集政策（2026-12-13 更新）
- **长度总框架与当前验证口径**：
  - 全局线性多肽验证框架覆盖 **`6–20 aa`**，报告统一采用互不重叠长度段（`L6–12` 主体与 `L13–20` 补充，并按 `L6–10 / L11–15 / L16–20` 拆解失败机理）；下游延伸至环肽诱导邻近、D-转角、内部 ncAA 与靶点共价肽（[plans/07–09](plans/07_app_cyclic_induced_proximity.md)）。
  - 目标长度按 **`span5A`**（天然肽首尾 `≤ 5.0 Å` 接触残基连续跨度）定义，主评价表位统一锁定为独立预先声明的 **`H5`**（`L13–19` 扩热点 `H8 = H5 ∪ Outer_5_8` 保留作生成条件与敏感性参考）。
- **验证数据集分工**（速查见 [usable_linear_dataset.md](usable_linear_dataset.md)）：
  - **28 靶跨靶点基准面板（`DEV14 + NEW14`）**：开发面板 **`DEV14`**（`L6–19` 每整数长度 1 靶，全 14 靶已对齐 `Direct 100H`）与盲选扩展面板 **`NEW14`**（从 `unified71` 选出的 14 个零 PDB/UniProt 重合单链线性靶，`L6–20`，清单见 [new14_manifest.json](../../../method_development/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/new14_manifest.json)），开发中仅在 `DEV14` 诊断，`NEW14` 保持一次性盲测隔离；
  - **历史干净线性来源池**：`6–19 aa` 全部 **`55` 靶（`44` 个独立结构家族，其中 `14` 靶满量 `H8`）**，详见 [55 靶权威底表](../../../method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/usable_linear_dataset.md)；
  - **BBscreening 基准更正补充**：采用 **`unified71`**（50 线性 + 21 环肽 = 71 靶，70 跨类家族，见 [20261207_unified_5mer_benchmark.md](../../../method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261207_unified_5mer_benchmark.md)），历史 `67 线性 / 24 环肽` 完整 `0.70` 重筛交付保留为锁定基线；
  - **外部前瞻盲测面板**：`Cao 2022`（12 蛋白 / 13 位点，[Plan 05](plans/05_cross_generator_holdout_and_external.md)）前置受体与模板准备已就绪，待精简引擎方法定型后启动；
  - **代表靶快速流程验证规则**：抽少量代表靶（2–3 靶）用于工程接线核验，统计结论一律基于事前锁定的完整面板并按独立靶等权汇总。

### 1.3 当前活跃执行主线与渐进式研究架构

- **当前活跃主线（2026-12-12 起收口至精简引擎基准目录）**：[20261212_streamlined_v3_14target_10k_benchmark/README.md](../../../method_development/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/README.md)（演进记录见 [GOAL_LOG.md](../../../method_development/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/GOAL_LOG.md)）。前代 [20261211 脱耦总控](../../../method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/README.md) 阶段 1–4B 与 Cao 2022 前置准备已结案锁定并归档至引擎附注标签 `archive/fragment-stitch-v3-1211-20261212`。当前主线聚焦纯骨架拼接质量与潜在互作能力，下游评价统一收束为 **`ProteinMPNN (p@10, T=0.1, omit_AA=C) + Raw (p@1)` 与 `15` 模型 AF3**（主线停用 `RFD4-IF` 与 `LigandMPNN`），先沉淀全 28 靶全簇基线（Phase 0），阶段性进展完成后再推进仓库解耦与单变量搜索/评分优化，收敛后启动同等预算 Direct 对照与 Cao 2022 外部盲测。

| 层级 | 定位 | 核心机制与对照基线 |
|---|---|---|
| **层级 0（现行主线）** | **精简纯骨架拼接引擎与统一 MPNN+AF3 可设计性基座** | RFD4 `k=16` 8-mer → 精简 `fragment_stitch_v3`（`main` 冻结至 `v3.4-strain-tier-ready`；唯一开发分支 `refactor/streamlined-pipeline` 推进 `prepare → stitch → refine → score` 六阶段架构、`v5` 批处理/源簇轮转开根/直连四轴方向先验，保留 `physics.early_receptor_view` 开关，默认 `all_heavy`）→ 全池 `Valid` 固定坐标序 2.5 Å 独立姿态簇 → 统一下游 **`10 ProteinMPNN + 1 Raw`** + 15 模型 AF3（以 `20261211` `1211 Stage 2C` 与全 28 靶全簇基线为参照） |
| **历史层级 1A（旧 `Raw` 路线对照）** | **早期两步多簇序列精修（2026-12-07 规范）** | 历史 [Plan 02](plans/02_gap_based_assembly_and_sequence_design.md) 针对早期 `Raw → AF3` 设计的每骨架 2,000 采样精修，已由阶段 4 脱耦 10 序列经典 Designability 基准替代作主评 |
| **层级 1B（远期备选）** | **档案调度迭代** | 基于已揭晓终态维护 MAP-Elites 姿势档案（[Plan 04](plans/04_computational_feedback_closed_loop.md)，18 靶 Protocol v1 已锁稿，暂移出当前拼接队列待 Cao 2022 后决定） |
| **层级 2（远期备选）** | **轨迹级前缀回退迭代** | Go-Explore 真实 V3 装配前缀回退改段，面向多亚口袋长肽及 [plans/07–09](plans/07_app_cyclic_induced_proximity.md) 稀疏强约束空间 |
| **独立双复核** | **环外正交复核** | 标定后的跨架构预测（`ESMFold2` 隐藏 AF3 坐标与名次）+ 预定代表多重复显式水 MD（留存去水未旋转 `.xtc`） |

**6 条硬工程边界**：
1. 线性主线暂缓引入 `FragPDB` 短桥（既有原型永久留档于 `20261205_bridging_gaps_between_fragments`），长肽优先沿 `H8` 显式扩热点、分型 DP 导航与对称局部几何修复推进；
2. 保留 `S_BB_soft` 作 Stitch 池内排序与 `Raw` 选样基线（`v3.4` 合入可选应变分层 `mod1a_tier15_30`），脱耦阶段 1–3 按全池 `Valid` 骨架统计，阶段 4 簇内盲选按“最低几何畸变档 → 距簇中心最近”；
3. 上游局部几何修复与下游序列重设计均对 Stitch 与 Direct 采用完全相同的触发与预算规则，并遵守配额守恒；
4. 原设计恢复命中、口袋内高置信替代与 AF3 提议骨架衍生设计严格分账（评价口径与聚类空间后缀统一见 [architecture.md](architecture.md#四术语与统一评价口径)）；
5. 跨路线对照严格对齐上游生成尝试 $N_{\text{gen}}$ 与主验证器调用预算 $B_{\text{oracle}}=K$，湿实验小批量按每批 $b \approx 15$ 标量闭环单列；
6. 新靶 AF3 MSA 准备入口见 [src/README.md](../../../src/README.md) 与 [src/data_pipeline/prepare_target.py](../../../src/data_pipeline/prepare_target.py)（ColabFold 管线），新补跑 AF3 统一按“暂存推理 → 15/15 校验入库 `runs/rfdscreening/shared/af3/`（同步相对路径 `prepared_inputs`）→ 实验目录留相对软链”执行。

---

## 二、九步专题方案入口（[plans/](plans/)）

各专题的实况执行状态、最新产出于 [INDEX.md](../../../method_development/rfdscreening/INDEX.md) 唯一维护，下表固定提供专题科学问题与方案文档定位：

| 编号 | 专题方案 | 对应模块 | 核心科学问题 |
|---|---|---|---|
| **01** | [01_hotspot_expansion_and_anchor_probing.md](plans/01_hotspot_expansion_and_anchor_probing.md) | 模块一（显式扩热点） | 同预算 $N_{\text{gen}}$ 下，显式扩大表面热点（`H8`）能否提升长肽内–外圈完整装配路径可达性与纯拼接终态姿势？ |
| **02** | [02_gap_based_assembly_and_sequence_design.md](plans/02_gap_based_assembly_and_sequence_design.md) | 模块二（组装与对称精修） | 在 V3 滑窗与严格 `full_070` 审计下，规范长肽组装边界、四臂对称序列精修与替代姿势归因（`FragPDB` 线性主线暂停）。 |
| **03** | [03_first_round_ranking_and_benchmark.md](plans/03_first_round_ranking_and_benchmark.md) | 模块三（底账与首轮基线） | 统一终态 `<2.5 Å` 尺子下纯拼接与 Direct 等预算底账，以及 `P@20`、`D@100` 与 `50+50` 混合互补裁决。 |
| **04** | [04_computational_feedback_closed_loop.md](plans/04_computational_feedback_closed_loop.md) | 模块三↔二（计算迭代闭环） | 基于三维残差密度场（Protocol v1）与真实装配前缀改接提升新终态交付效率并防 AF3 偏置。 |
| **05** | [05_cross_generator_holdout_and_external.md](plans/05_cross_generator_holdout_and_external.md) | 全套迁移与盲测 | 跨上游生成器（RFD4 / BoltzGen）与外部表面（Cao 2022）及独立双复核下的净增益验证。 |
| **06** | [06_wetlab_feedback_loop.md](plans/06_wetlab_feedback_loop.md) | 模块三（湿实验小批量） | 纯标量湿实验每批 $b \approx 15$ 读数下按分子与序列家族反馈迭代。 |
| **07** | [07_app_cyclic_induced_proximity.md](plans/07_app_cyclic_induced_proximity.md) | 下游应用一 | 短环沿逆向双弧流形实现双靶相容位姿召回与可控诱导邻近。 |
| **08** | [08_app_heterochiral_d_amino_acids.md](plans/08_app_heterochiral_d_amino_acids.md) | 下游应用二 | 同 L 锚点短环中局部 D-转角（`L-Pro / D-Pro` 锁序列配对）提升低应变闭环。 |
| **09** | [09_app_covalent_peptides_and_ncaa.md](plans/09_app_covalent_peptides_and_ncaa.md) | 下游应用三 | 肽内共价 ncAA 与靶点共价弹头肽约束下的跨片段自由侧翼骨架簇增益。 |

---

## 三、历史阶段研究日志（只读归档，按记录日期口径解读）

> [!NOTE]
> 以下分节保留 2026-10 至 2026-12-01 的按时间研究日志作脉络追溯。其中 2026-11-24 的 BBscreening 表格为 **pre-`0.70` 旧口径**（现行完整受体 `0.70` 交付见 [final/rfdscreening/bbscreening_benchmark/](../../../final/rfdscreening/bbscreening_benchmark/README.md)）；2026-12-01 的 `97+17` 选集已被 [20261207_unified_5mer_benchmark.md](../../../method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261207_unified_5mer_benchmark.md)（`unified71`）替代；早期 V1/V2 `fragment_stitch*/trials/` 源码已退役至 Git 附注标签 `archive/rfdscreening-v1-v2-20261208`；原 `directory_migration_plan.md` 与 `research.md` 已移入 [archive/](archive/)。

- **2026-12-01 历史中间选集（`97 线性 + 17 环肽 = 114`，已由 `unified71` 替代）**：[all.csv](../../../dataset/rfdscreening/all.csv) 与 [filtered.csv](../../../dataset/rfdscreening/filtered.csv) 保存 281 条记录的 12-01 中间筛选（详见 [20261201_unified/README.md](../../../method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261201_unified/README.md) 与 [本周数据集记录](reports/2026.11.29-2026.12.05.md#实验二-线性肽与环肽-benchmark-参考数据条件统一)）。
- **2026-11-24 – 11-27 历史 BBscreening 里程碑**：完整 TSR `k=1` 迁入（191,700 样本）、`k=1` 采样步数诊断、`seed142` 独立重复、3–10mer 长度对照及目录整理（详述见 [archive/directory_migration_plan.md](archive/directory_migration_plan.md) 与 [bbscreening_benchmark/README.md](../../../method_development/rfdscreening/bbscreening_benchmark/README.md)）。
- **2026-10-16 – 11-16 表面短肽扫描**：MDM2 / PDL1 / IL23R 的 RFD3+MPNN（`surface/20261016_rfd3_scan`）与 RFD4 原生联合扫描（`surface/20261023_rfd4_scan`）均已完成交付；暂停的 KEAP1 / PD1 / WDR5 原始生成已于 2026-12-08 清理。

## Fragment stitch 失败原因与方向

本节汇总截至2026-11-28的片段拼接结果，集中保存trial结论与适用条件。当前主库采用RFD4 k16 8mer；历史5mer＋3mer对照保留各自来源、预算和评价定义。完整队列为67个线性与24个环肽参考案例，原分组为development 57例/34组、validation 12例/11组、test 22例，全部保留历史benchmark暴露标记。既定validation已参与局部几何、搜索和直接AF3比较，后续评价继续记录这些使用经历。

### 当前方法与评价口径

搜索从生成片段、受体、声明热点、目标长度和拓扑出发，通过重叠、直接连接及可选fragPDB净插入1–3残基构造骨架。现有8mer实验使用双向PUCT、在线局部几何修复与来源位移约束；具体参数以各次运行的有效设置为准（历史 V1 `METHODS.md` / `PLAN.md` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`，现行核心与演进见 [engine/](../../../method_development/rfdscreening/fragment_stitch/engine/README.md) 与 [EVOLUTION_V1_TO_V3.md](../../../method_development/rfdscreening/fragment_stitch/EVOLUTION_V1_TO_V3.md)）。

三类结果分别报告：历史天然召回要求至少80%连续跨度且共同受体坐标系N/CA/C/O RMSD <2.5 Å；当前构造成功要求精确长度、声明拓扑、位点接触及整链几何合格；AF3自洽性比较预测肽与送测骨架。天然骨架接近程度、几何构造和AF3预测支持各有独立分母。

### 23靶标线性面板与AF3结果

20261128面板取23个开发靶标、22个同源组，覆盖L=6–19中的12个实际长度。每热点取24条8mer；每靶标每臂上限20,000次请求或300秒搜索CPU，比较关闭/开启fragPDB。两臂按靶标分别以1.5 Å聚类，开启供体后的等长构造成功由20/23升至23/23，臂内簇数由414增至491。两臂候选并集重新聚类得到660个簇，其中131个含桥接；臂内簇与并集簇采用各自的代表划分（原 V1 面板 `20261128_linear_panel_benchmark` 源码已归档至 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

AF3共评价437个序列—参考骨架条目，对应436个唯一靶标—序列组合。每组合3 seeds × 5 samples，对应6,540个不同预测模型；按参考条目评价共6,555条模型记录。主模型取肽pLDDT最高者。Hit要求pLDDT >70、ipTM >0.70、肽bbRMSD <2.5 Å；High将前两项提高至>85和>0.85。

| Group | Entries | Hit | High | Targets with Hit | Targets with High |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native | 23 | 19/23 | 14/23 | 19/23 | 14/23 |
| Unstitched 8mer | 69 | 17/69 | 9/69 | 11/23 | 7/23 |
| Stitched primary | 235 | 51/235 | 29/235 | 16/23 | 11/23 |

其余110个条目为拼接簇的配对变体。235个primary条目已覆盖16个Hit靶标，加入配对变体后靶标覆盖保持16/23。各组长度、选样规则和送测数量不同，表中比例描述各自送测集合。L=6–10的10个靶标未产生桥接簇；L=11–19的13个靶标均产生桥接簇，该长度分布限于本次面板与预算。

| Paired comparison | Pairs | Hit | High | Interpretation |
| --- | ---: | --- | --- | --- |
| first_in → parental_density | 47 | 13/47 → 15/47 | 9/47 → 9/47 | Hit新增2、损失0；bbRMSD中位数4.92→4.43 Å，均值8.19→9.01 Å |
| raw_donor → mpnn_m_site | 63 | 6/63 → 4/63 | 3/63 → 2/63 | 两种序列策略的Hit并集为7/63，收益分布在不同簇 |

密度裁决在这47对中增加两个Hit；局部MPNN回填在63对中呈现簇间互补。已完成的比较支持保留两类序列来源供后续验证。

### 排序与抽样统计的修订

预设OFF与ON的全池Top-3各69个条目均已送测，Hit均为22/69，High分别为15/69和13/69。原报告中的其他单轴、NLL和后验组合Top-3由已送测子集排序得到；例如侧链密度全池Top-3实际覆盖51/69，NLL覆盖38/69。其原表中的69个分母描述子集内选出的条目，后续全池比较需补齐各策略实际Top-3的评价。

原抽样先从通过碰撞检查的上下半层抽取，再从剩余桥接簇及剩余拒收簇抽取。同一候选可经多个顺序抽样步骤入选，记录的单步n/N尚未覆盖完整边际包含概率。因此原IPW命中簇总量、加权AUROC和加权相关性保留在原始输出中，退出当前方法优劣结论；OFF v2/ON v2属于开发集后验候选方案。重新使用这些估计需要先修正包含概率并复核评价集合（历史实现 `20261128_linear_panel_benchmark/{2_resolve_infill_and_rank.py,4_analyze.py}` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

### 8mer搜索、桥接与环肽阶段结果

| Experiment | Scope | Observed result |
| --- | --- | --- |
| Initial 8mer acceptance | 每热点8条；1,000请求/180秒；首次几何命中即停 | 线性validation 4/8；另4个validation环拓扑不支持；首尾环development 0/3；固定缺口验收48/72 |
| Mode A/B replay | 同一72个遮蔽任务、776个供体视图 | Mode B通过48/72；Mode A通过53/72，其中52/72插入骨架RMSD <2.5 Å |
| Solver comparison | 开发与验证各2,400个局部候选，每对评价3个求解器 | se3/torsion/tiered接受数：开发1,725/1,383/1,732，验证1,722/1,374/1,723；另有100及50例环肽控制 |
| Search ablations | 8个线性validation案例；1,000请求/120秒 | 前向6/8、双向7/8；两臂并集8/8；覆盖奖励＋边际先验的最佳覆盖均值0.6533，二值奖励为0.5822 |
| Multitopology bridge panel | 6线性＋6环肽开发案例；18任务×2臂；20,000请求/600秒 | 两臂线性均6/6；二硫键方案A由4/6至5/6；该轮首尾闭环均0/6 |
| R2 head-to-tail panel | 6个开发环肽参考×8臂，另2个线性对照；20,000请求/300秒 | 仅5TU6达到首尾闭环；4个成功臂合计111条臂内候选，其中arm5为58条、arm4为27条含≥2个RFD来源的候选 |

R2的111为各臂候选计数之和，跨臂未去重；其余5个靶标在该预算内均无首尾闭环候选。9HGD/9HGC在记录中未到达闭环窗口。R2无损预筛在804次查询中保持供体集合、顺序和RMSD一致；组合臂包含多个开关，结果按完整配置解释（初轮 8mer 验收等 V1 源码说明归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

Phase 4A在8个既定线性validation靶标完成原序列直接AF3预测：41个拼接、40个未拼接8mer、8个天然参考，共89条骨架及1,335条模型评价。该轮按最高ipTM、再按较低bbRMSD选模型，自洽命中判据为ipTM ≥0.7且bbRMSD <2 Å；拼接15/41、未拼接22/40、天然7/8。拼接内部为direct_join 11/18、overlap_only 4/19、bridge_insertion 0/4。该口径与20261128的pLDDT选模及2.5 Å阈值分别保留。IF序列生成已完成，IF与原序列的AF3配对结果尚未齐备（历史 V1 入口 `20261127_phase4a_af3_designability` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

### 来源覆盖与最短拼接单位

历史5mer＋3mer库包含118,000＋118,000个来源。每热点每生成长度100条时，2mer窗口以整体N/CA/C/O RMSD <2.5 Å覆盖466/517个界面位置，覆盖完整界面的案例为27/57；不同位置可由不同来源贡献。独立3mer补充使主召回25/57→27/57、完整跨度15/57→14/57，同时改变了来源数量与长度种类。

### 固定起点与生长裁切的限制

5WFV早期原型在8aa/9aa任务分别接受49,652/50,000与49,690/50,000次后继，完整候选均为0；保留原起点任一残基时可达长度上界为7aa。该结果确立了同时检查局部接受率与目标长度可达性的必要性。

后续57例开发集、114任务、114,000次构造的八起点对照主召回27/57、完整跨度14/57。九轮不同设置及累计预算的历史并集含30/57实际阳性骨架；天然信息引导诊断另找到3EMH、4LZF、6H7B、7BB7四例路径。整条来源准入后，四条诊断路径中只有4LZF保留全部供体；其余路径的供体至少一条因几何或碰撞被剔除（历史 V1 入口 `20261125_whole_fragment_admission` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

7BB7固定图穷尽966,885条合法长度8路径后召回0/1，最佳RMSD 3.477631 Å。四例开放链可移动图在每终点1/4/16标签下均召回0/4，每条件仅允许256次末端修复；已知阳性路径逐步修复4/4，原始初始化整链联修3/4。记录将遗漏定位到有限标签下的前缀排序和末端修复范围（历史 V1 试验已归档至 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

### 接头优化的历史依据

| Comparison | Scope | Result |
| --- | --- | --- |
| Whole-fragment admission | 4开发案例，16,000个5mer/3mer | 保留14,084条；历史4条阳性路径仅1条保留全部供体 |
| Cross-source trans | 3EMH的50对局部上下文 | 接受30/50→31/50，共同30对坐标相同 |
| Central geometry objective | 同50对，D与D+0.1Jz | 均31/50；中央Jz中位47.65→3.65，内部Jz之和中位12.07→22.37 |
| Affected-joint objective | 开发12例/12组，验证12例/11组，各2,400对 | 接受1,721→1,726及1,720→1,724；验证组等权内部Jz 64.13→5.73、总Jz 75.87→20.49 |

affected对照中，中央Jz及来源位移同时增加；全部6,891个成功输出通过独立复核。该实验采用受限训练来源校准和四残基局部上下文，后续全库通用几何参考另按其配置记录（历史 V1 对照源码归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

### 历史评分与完整等长构造

晶体评分使用91个训练复合物和15个验证复合物。在共同8,342行验证池上，长状态增广前后、增加位点特征和神经回归的加权MSE依次为0.06660、0.06560、0.06334、0.05125；验证池反复用于模型选择。这些拟合结果属于历史评分开发。定向3任务中，子窗口反馈的U与神经Q均召回1/3；完整开发集23/24维Q及部分反馈队列已退役（历史 V1 入口 `20261125_known_site_score` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

10个开发案例使用41,200条5mer＋3mer来源，每例1,000请求时线性构造成功5/7、首尾环0/3，共913条候选通过复核。后续100,000请求检查点为线性6/7、首尾环0/3，共45,691条候选；环肽80/20路径先验也有改变。两轮按来源身份＋精确坐标去重，候选数与后续RMSD簇数分别计数。更高预算运行保留暂停记录，磁盘候选快照未保存完整树/RNG续算状态（历史 V1 入口 `20261126_construction_budget_sweep` 归档于 Git 标签 `archive/rfdscreening-v1-v2-20261208`）。

### 实验清理与保留入口

2026-12-08 已将历史 V1/V2 源码树整体退役至 Git 附注标签 `archive/rfdscreening-v1-v2-20261208`，当前活跃片段拼接统一由 [fragment_stitch/engine/](../../../method_development/rfdscreening/fragment_stitch/engine/README.md) 与 [INDEX.md](../../../method_development/rfdscreening/INDEX.md) 所列全部永久研究档案承接；下表保留 2026-11-28 阶段历史清理记录作脉络追溯。

| Resource | Retained purpose |
| --- | --- |
| 20261125_recall_search / 3mer_supplement | 原分组、参考、训练来源和历史混合片段库 |
| root_count_comparison / joint_feasibility | 历史召回、阳性骨架、来源覆盖与搜索遗漏证据 |
| legacy/all_start_graph及四个退役适配器 | 已归档的图搜索负结果、控制证据和仍被调用的历史代码 |
| pre_goal_training / known_site_score / nonlinear_score_diagnostic | 晶体评分数据、模型与定向诊断依赖 |
| whole_fragment_admission / trans_junction_policy / junction_geometry_objective / affected_geometry_scope | 准入、几何政策及局部优化的受控对照 |
| 20261126_exact_length_construction / construction_budget_sweep | 历史精确构造与预算检查点 |
| 20261126_fragment_spatial_distribution | 现有结构查看包与输入受体配准诊断 |
| 20261126_8mer_acceptance / 20261127_phase3_* | 8mer初轮验收、求解器和动作/奖励消融 |
| 20261127_budget_curve_multitopo_fragpdb / r2_cyclic_closure_ablation | 多拓扑搜索、供体预筛与闭环结果 |
| 20261127_phase4a_af3_designability / 20261128_linear_panel_benchmark | 已完成AF3分支、配对条目、抽样清单与待复核统计 |

后续工作分别包括：补齐排序评价口径、比较确定的高预算搜索配置，以及继续长环肽构造验证。现有300秒面板与后续高预算方案分别记录各自参数、完成范围和统计口径。[永久实验档案](../../../method_development/rfdscreening/fragment_stitch/experiments) · [当周历史实验详报](reports/2026.11.22-2026.11.28.md)

## 2026-11-24：历史benchmark统一几何筛选（pre-0.70 旧口径快照）

> **历史口径说明**：本节 2026-11-24 表格仅统计**链内主链几何**（未含完整受体 `0.70` VDW 碰撞），且当时线性 RFD 仅完成 58/67 靶、线性 k8 为 65/67 靶（二者已于 11-24/11-25 全部补齐 67/67）。2026-12-08 全部 20 组核心与 7 组超参/种子消融已按完整受体 `0.70` VDW 重筛并刷新 `final/rfdscreening/bbscreening_benchmark/`，下表对应的旧口径图件已归档至 [legacy_pre070](../../../final/rfdscreening/bbscreening_benchmark/legacy_pre070/README.md)。

目录日期不晚于20261123的29个条件、33个模型–条件组合统一采用`geometric_filter.py`。整条生成线性肽须通过主链键长、肽键几何和自身主链碰撞检查，其残基和连续子段才参与覆盖。各热点保留原100个样本槽位，失败样本贡献零覆盖，不补采。主链完整的UNK按相同规则评价；BoltzGen与旧表比较时同时包含这项可评价性修正。新表与曲线保存到`FINAL/DATE/CONDITION_filtered/`，与未筛选`CONDITION/`同级；原始结构保留在runs，旧未筛选结果继续保存。

以下比较使用相同靶点、相同每热点100槽位预算的5mer条件，RFD4 k16以修订热点池替换对应原池。线性肽共58靶点、1,114热点，环肽共24靶点、588热点。覆盖率先在靶点内按天然界面位置去重，再对靶点等权平均；L1采用逐残基RMSD<1.5 Å，L5采用整个5残基窗口RMSD<2.5 Å后覆盖的界面残基并集。

| Dataset | Model | Geometry passed / Generated | L1 coverage (%) | L5 coverage (%) |
| --- | --- | ---: | ---: | ---: |
| Linear, n=58 | RFD | 31,073 / 111,400 | 53.04 | 53.83 |
| Linear, n=58 | RFD4 k16 | 107,942 / 111,400 | 79.52 | 78.44 |
| Linear, n=58 | RFD4 k1 | 2,624 / 111,400 | 45.72 | 51.84 |
| Cyclic, n=24 | RFD | 14,526 / 58,800 | 53.27 | 31.93 |
| Cyclic, n=24 | RFD4 k16 | 52,536 / 58,800 | 65.03 | 48.38 |
| Cyclic, n=24 | RFD4 k1 | 912 / 58,800 | 31.83 | 26.02 |

统一几何筛选后，默认k16在两套参考的逐残基和完整5残基覆盖上均高于RFD与k1。k1此前的高原始覆盖同时伴随大量完整片段几何失败。环肽L2覆盖仍以RFD较高：83.59%，k16为80.47%；方法差异需保留窗口长度条件。

线性RFD尚有9个靶点预算未齐，当前覆盖表使用58/67例；其中1rxz、1t74、4fii已有3,800条样本，只保留筛选明细。线性k8使用65/67例，缺少1r17和5njc。环肽RFD当前完整24例，旧未筛选21例表为此前快照。

[更新范围与复算入口](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/_work/geometry_refresh/original_method_README.md) · [现行 0.70 TSR 对比](../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_k_comparison/README.md) · [0.70 前历史图件归档](../../../final/rfdscreening/bbscreening_benchmark/legacy_pre070/README.md) · [完整复算记录](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/_work/geometry_refresh)

## 2026-11-24：完整 TSR k=1 结果迁入 junjiechen

Merlin 完成的线性与环肽 k=1 实验已按本机正常布局迁入同名 `method_development`、`runs` 和 `final` 目录。线性为 67 靶点、1,329 热点、132,900 样本；环肽为 24 靶点、588 热点、58,800 样本，保留原运行 124 热点与 refresh 464 热点的原始身份。全部 191,700 个样本已重算并核对已有 L1/L5 指标及严格阈值分类；连续 L2–L5 使用整窗口骨架 RMSD。两套各 13 个生成/基准脚本与 Merlin 逐字节一致，仅适配路径与本机启动方式。

- [线性结果](../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261123_linear_5mer_bb_ca_tsr_k1/_work/migration/original_final_README.md) / [实验记录](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/20261123_linear_5mer_bb_ca_tsr_k1/README.md)
- [环肽结果](../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261123_cyclic_5mer_bb_ca_tsr_k1/_work/migration/original_final_README.md) / [实验记录](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/20261123_cyclic_5mer_bb_ca_tsr_k1/README.md)

## 2026-11-24　k1单热点采样步数与原始5mer几何

在已有输入的首个热点1v1t–A98上，以每条件100条5mer、seed42比较k=1的60、120、240步及k=16的60步。四组使用相同源码、权重、受体与热点条件，120和240步按比例扩大recycling阶段宽度及时间日程尾部步数。评价完整原始5mer自身几何并保存13帧Cα轨迹。

k=1的完整几何通过率随步数由4%升至84%和94%，k=16的60步对照为100%。k=1、60步的末帧状态已接近最后一次干净骨架预测，该预测的相邻Cα距离第5至第95百分位仍达2.369–5.270 Å。增加步数后，最终Cα间距分布及全原子主链几何同时改善，支持60步采样精度不足的解释。240步剩余6条均存在C–N键长越界。结果适用于单热点、单seed及本次60–240步对照，骨架与潜变量时间网格同时加密。

[实验定义与结果](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/README.md) · [条件比较](../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results/comparison.csv) · [轨迹汇总](../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_k1_step_diagnostic/results/trajectory_summary.csv) · [当周周报](reports/2026.11.22-2026.11.28.md)

## 2026-11-23：RFD4骨架采样温度对照

在RFD与当前RFD4均完成100样本/热点的21个环肽参考靶点中，按逐残基RMSD < 1.5 Å覆盖率的RFD减RFD4差值选择前5例：3WNF、3P72、4W50、1YF4和1VWB。对应差距为50.00、44.44、36.36、22.22和20.00个百分点，合计109个热点、40个天然界面位置。

唯一改变的模型参数为骨架坐标 `tsr_k=16→1`；潜变量 `tsr_k=4`、两项sigma、60步采样、seed42、每热点100个线性5mer、模型权重、受体裁剪和当前修订热点集合保持。各方法保留相同10,900个槽位。统一检查整条生成肽几何后，默认RFD4、k1和RFD分别通过8,957、199和2,770条；严格逐残基N/CA/C/O RMSD<1.5 Å下分别覆盖17/40、15/40和20/40个天然界面位置，靶点等权覆盖率分别为41.27%、40.12%和48.91%。k1相对默认参数在2例改善、1例持平、2例下降，平均降低1.15个百分点。旧未筛选的k1覆盖率95.96%保存在历史结果中（历史 5 靶冒烟 `20261123_test_cyclic_5mer_bb_ca_tsr_k1` 已被完整 24 靶 `0.70` [环肽 k1 筛选结果](../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261123_cyclic_5mer_bb_ca_tsr_k1_filtered/README.md)替代），筛选复算入口见[统一更新说明](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/_work/geometry_refresh/original_method_README.md)，三阈值对照见[当周周报](reports/2026.11.22-2026.11.28.md)。

## 2026-11-22：RFD4热点原子选择补充实验

新热点规则采用独立补充实验：[线性肽定义](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_5mer_bb_ca_tsr_k16/README.md)与[环肽参考定义](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16/README.md)。每长度重跑线性368个、环肽176个热点，共544个。每热点100个连续样本、seed42、模型权重、受体裁剪及其他科学参数保持，只改变热点原子集合。

2026-11-22 18:08按用户最新安排保留junjiechen的5mer和3mer：每长度225个线性、98个环肽热点，共323个；Merlin继续承担对应两个长度原分配的143个线性、78个环肽热点，共221个。原分配给junjiechen的4、6、7、8mer共1292个热点任务已转交Merlin，因此这四个长度每长度544个热点全部在Merlin执行。全局六长度预算仍为3264个热点任务、326400个样本，其中junjiechen保留646个任务、64600个样本，Merlin承担2618个任务、261800个样本。

junjiechen的执行顺序限定为线性5mer、环肽5mer、线性3mer、环肽3mer，随后退出。仅使用GPU0–5，GPU6、7保留空闲，继续使用4090原自适应批量策略。调整外层等待程序时未向正在运行的线性5mer调度器或模型进程发送停止信号，已有完成及运行中样本保持连续。输入筛选保留源热点顺序；不同执行分组影响进程随机流中的位置，不声明与旧结果逐样本噪声配对。

新输出分别保存在runs/rfdscreening/bbscreening_benchmark/shared/20261122_rfd4_linear/和runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/，每长度使用独立benchmark_rfd4_<长度>mer目录。原20261116/17的RFD4结果、公共代码与final保持原状。命名调整前完成的14个热点、1400份cif.zst结构已完整迁入新目录，相关中断证据保存在新运行的_work/rename_interrupted/。后续调度调整保留所有现有输出、日志及未来长度配置和准备记录。

## 2026-11-17：环肽数据集同源归组

2026-11-20：已将 Merlin 完成的环肽参考 5mer RFD4、BoltzGen 结果恢复到 junjiechen 的对应 `runs` 和 `final`。两模型各 24 个靶点、588 个热点、58,800 个输出；有效数分别为 58,800 和 58,799。全部结构、样本索引、完成摘要和完整预算覆盖率已核验。执行任务与完成摘要归入标准 `_work/<model>/`，结构与分析表分别位于 `results/<model>/`、`results/analysis/<model>/`；来源记录和生效条件的位置见[运行说明](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/README.md)。见[恢复结果说明](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/results/recovery_readme.md)。

2026-11-19将环肽热点定义与线性benchmark同步：只按当前代表肽的最小重原子距离≤5 Å、受体残基SASA>0选择热点。SASA使用裁剪前的全部受体链共同计算，排除肽链，探针半径1.4 Å、每原子100个球面点。热点由666减至588：移除70个仅由同源成员贡献且距代表肽>5 Å的位点，以及8个SASA=0的接触位点。24例成员、9例裁剪、238个参考界面残基、188个参考窗口及全部参考坐标保持一致。每模型计划生成58,800个片段，三模型合计176,400个，保持5mer、seed42、每热点100样本。

两类benchmark共用配置入口、三模型生成、GPU调度和RMSD分析，参考准备通过`reference_type`选择，分析读取实际链映射及主链连接关系。两个`benchmark`配置采用相同的25个字段及顺序，全部字段参与相应阶段；裁剪统一使用包含端点残基身份的`retained_regions`及逐残基空间例外。线性历史数据集选择配置移至`dataset_config.yaml`。67例线性受体保留范围及逐残基SASA与已有输入完全一致，1,329个热点不变，正在运行的3mer继续使用原条件。共享输入分别保存在`runs/rfdscreening/shared/`，环肽三模型任务按新热点重新准备，生成保持未启动。使用方法见[环肽入口说明](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261117_cyclic_5mer_old_hotspot_bb_ca_tsr_k16/README.md)。

为环肽局部骨架召回benchmark准备去冗余靶点，已将`dataset/cyclic_targets`的111个条目归为38个同源组。跨蛋白匹配采用序列一致性≥90%、双向覆盖度≥90%；同一UniProt的截短形式按短链覆盖≥90%识别并单独标注。每个成员与代表直接匹配，同源拷贝数差异作为结构背景保留。73个非代表条目中71个满足严格双向覆盖规则，5DJZ和4Z09两例采用截短规则；全部原始结构和环肽参考保留。

最初的同源归组分析将同组不同位点汇入同一研究任务，逐热点独立采样。大受体允许按结合区域裁剪，5GRG曾拟采用本地A链1–180；5GRG与5GRD归为同组。任务代码及全部结果按指定范围保存在[数据集同源归组目录](../../../dataset/cyclic_targets/homology/README.md)，方法与统计见[本期周报](reports/2026.11.15-2026.11.21.md#实验三蛋白环肽代表集的同源去冗与短片段骨架召回)。

此前的数据集探索按最小重原子距离≤5 Å统计全部受体接触，未加SASA过滤。[5 Å界面分析](../../../dataset/cyclic_targets/hotspots/README.md)处理全部111个复合物，得到2,570条“PDB×受体链×残基”记录，2,553条可一对一映射到代表链，合并为1,008个“组×代表链×残基”热点，较仅使用各代表自身环肽增加119个。这些历史并集用于同源界面比较；当前benchmark使用上面的代表结构热点定义。相对前次8 Å的2,072个热点减少51.35%；[原8 Å结果](../../../dataset/cyclic_targets/hotspots/history/8A/README.md)保留。5DJX D链、3ZGC B链及6D3X B链另有5、4、8条接触。整合酶H001和AChBP H013仍各有两片具体链接触集合；折叠同源拷贝后，全部15个多成员组内每对环肽均有重叠的序列界面。V2R组现有48个并集热点和8个共同热点，受体整体拟合RMSD最高4.603 Å，后续输入需要考虑其不同状态。

5 Å下，5GRG的20个受体热点均在本地A链5–171号之间，5GRD的39个热点也均在该范围。5GRG附加D链的1条近邻接触单独保留。当前已确认5GRD仅保留A1–181并删除B链。

环肽长度<20 aa的代表共36例，其中24例至少80%的环肽残基与完整受体存在≤5 Å重原子接触，8例达到100%。已按[环肽实验方案](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261117_cyclic_5mer_old_hotspot_bb_ca_tsr_k16/merlin/original_definition/PLAN.md)准备24例的输入与RFD4、BoltzGen、初代RFdiffusion脚本：9例采用人工裁剪，15例保持当前受体；3WNF保留A33–83、B154–188和B254–305，合计138 aa。主评价固定24个代表的238个界面残基，辅助评价188个5mer窗口；5例头尾肽键闭环包含跨末端窗口。原始5 Å接触全部保留。

4Z0D删除8 Å内K189的例外已确认。5JZU改为`-P86`，保留A87–429共343 aa及原近邻Q102，切口序列缓冲46 aa；5TU6保留A44–296共253 aa，序列缓冲达到5 aa。4OU3按指定范围保留A122–462共341 aa，Q702和Q792均随删除区段移除，实测8 Å内的Q792（7.403 Å）按该范围确认记录为空间例外。当前全部裁剪满足已确认的缓冲条件。完整[准备表](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/results/preparation/selection.csv)、[热点表](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/results/preparation/hotspots_mapping.csv)、[热点调整对照](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/results/preparation/hotspot_changes.csv)、[运行输入](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history)和[使用入口](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261117_cyclic_5mer_old_hotspot_bb_ca_tsr_k16/README.md)分别保存本实验的数据与实现。

## 2026-11-16：BBscreening天然片段骨架召回与数据集选择

2026-11-23以原seed42、固定5mer、默认TSR k=16/4及batch20/25，分别连续重跑并替换4FII/A32和5V3R/A142的100个样本。两组坐标唯一数由80/100和50/100恢复为100/100，其余热点保留。原运行的逐热点与靶点分析、采样比较缓存/线性图、多样性表已同步更新；1.5 Å全靶点覆盖仍为6/6和6/8。记录见[修复说明](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/README.md)，本次不写final。

固定长度扩展现支持2–9肽。RFD4、BoltzGen和RFD1统一读取`peptide_length`，RFD4中间裁切所需的注释CIF自动生成并保留受体编号间隔。逐残基覆盖沿用既有口径；辅助5肽窗口在生成长度2–4时记为不适用，6–9时扫描生成肽内全部5肽窗口。各长度使用独立运行与分析目录，现有5肽结果保持原条件。3mer于2026-11-19启动，使用同一67例、1,329热点、seed42、每热点100个样本及8张GPU；11:40:07收尾暂停时完成16/102个执行组、0失败。代码整理与回归检查完成后，于12:26在tmux会话`20261119_rfd4_3mer`恢复，保留16个完成组；12:28核查8张GPU均在计算，8组运行、78组待执行。入口读取单一配置，调度独立于模型准备，共用受体和映射表跨模型及长度引用。112项测试通过；400份已有结构的20张分析表重算与原表完全一致（10,384行、67,588个数值单元，最大差值0）。配置方法见[benchmark说明](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/README.md)。

RFD4现有132,900个骨架的序列组合分析已完成：允许单残基自由组合，以每残基N/CA/C/O RMSD<2.5 Å限定来源，完整连续界面与至少80%连续界面分别有37/67例、55/67例具备候选。对靶点内唯一序列等权、跨合格靶点等权，平均界面序列恢复率为12.7647%和13.7607%，恢复率≥80%的候选比例为0.008474%和0.143160%；分别7例、14例包含100%一致的界面序列。完整界面连续性包含中间非接触位置，原42例覆盖结果中的5例因此退出。见[结果与方法](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sequence_recovery/rfd4_sequence_space.md)及[逐靶点代表序列](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sequence_recovery/rfd4_sequence_space_cases.csv)。

初代RFdiffusion当前采用每热点初始seed42的连续随机流，串行生成100个骨架；关闭原生逐样本seed42–141重设，统一67例、1,329个5 Å热点和132,900次生成预算。原逐样本种子条件的872个骨架、设置及分析已保存在运行与final的`condition/rfd_seed_by_design/`，新条件独立统计。受体裁剪、权重、50步扩散和界面RMSD定义保持，见[PLAN第10.8节](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/merlin/original_definition/PLAN.md#108-2026-11-18rfd1每热点固定seed42)。

2026-11-18 17:38：BoltzGen统一seed42复测及分析已于17:12完成，102/102个执行组和67/67例均完整，RFD继续暂停。当前67例、1,329热点、605界面位置共132,900个输出（132,538有效、362不可评价）。[逐残基采样图](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sampling_coverage/boltzgen_sampling_coverage.pdf)及[连续片段采样图](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sampling_coverage/boltzgen_sampling_continuous_coverage_2A.pdf)已按10/20/30/50/75/100样本和5次无放回随机重采样重绘；100样本时，四阈值逐残基宏平均覆盖为85.2769/80.3451/72.0506/62.0415%，2 Å下连续2–5残基覆盖为74.6672/70.9028/65.3634/60.8702%。当前两模型图采用相同67例队列；旧66例BoltzGen曲线及seed43–49结果继续保存在归档中。

2026-11-18裁剪配对分析：18例（17例复测＋6b27）具备共同328个5 Å热点、每热点100个有效骨架的完整全长与裁剪结果，两组各32,800份结构。以同一组保留受体N/CA/C/O重新拟合，界面分母为原参考的164个肽残基。2.5/2/1.5/1 Å下复合物等权覆盖均值的裁剪减全长差分别为−0.397/−0.952/+0.416/+0.633个百分点；2.5 Å下17例持平，3h1z由14/14降为13/14，丢失L:H15。两组16/18例实际批量不同，热点迭代范围也有历史差异，结论对应已有实际方案。见[散点柱状图](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/crop_comparison/rfd4_crop_comparison.pdf)、[逐例数据](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/crop_comparison/rfd4_crop_comparison.csv)与[分析方法](../../../method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/README.md)。其余九个裁剪靶点缺少完整全长预算，按清单排除。本次重算和绘图使用CPU，BoltzGen复测与RFD暂停状态保持。

2026-11-18更新：RFD4和首轮BoltzGen均完成67例、1,329热点的生成与分析。BoltzGen的1r17、3emh、4dg3、5njc、5onp原group01–07使用seed43–49，共35组、122热点、12,200个有效样本，占132,900个样本的9.18%。按用户要求，这些组统一为seed42复测，原组成员、热点顺序、批量和每热点100个样本保持；其余120,700个seed42样本保留。八卡复测于2026-11-18 15:17在tmux会话`20261118_boltzgen_seed42`启动，入口为`run_benchmark.py --model boltzgen`，完成后保持RFD暂停。RFD暂停时已有8个热点完成，另8个中断热点保留现有输出和续跑记录。

旧seed偏移组（`boltzgen/20261116_linear_5mer_seed_shift`）原始结果与旧采样曲线已随后续清理移除，当前 67 例统一 `seed42` 交付见 [final/boltzgen/20261116_linear_5mer_filtered](../../../final/rfdscreening/bbscreening_benchmark/boltzgen/20261116_linear_5mer_filtered/README.md)。此修订统一进程初始seed，模型原生批量内的随机流及热点迭代方式沿用已有设置。

当前基准实验统一归入`benchmark_model_5mer/`。已有27例完成的完整受体案例按相同输入条件复用，结果并入主实验；裁剪复测案例的旧全长输出保存在`condition/full_length/rfd4/<case>/raw/`，原热点与残基映射直接保存在`condition/full_length/`。主实验输入保存在`_work/inputs/`，逐模型、逐案例分析表保存在仓库`runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis<model>/<case>/`。按PDB去重的[49例完成清单](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/completed_targets.csv)中，17例只有全长结果且配置了裁剪，共315个5 Å热点，配对复测预算31,500个样本；6b27、5crw、1w80的裁剪版已完成，另29例无裁剪规则。17例已获准补充裁剪生成，使用相同热点、固定5肽和每热点100个样本，与已有全长结果按共同保留受体N/CA/C/O拟合比较，检验受体上下文截短对骨架召回的影响。4pge的旧全长任务已替换为180残基、34热点的裁剪任务；4dg3、5v3r、5huw、5njc、6g5g的待派发RFD4也已改用裁剪输入；5e33边界已确认，三模型配置已按264 aa、24热点生成，尚未生成。正在运行的RFD4任务继续执行，空闲GPU优先承接17例复测；每卡一个生成任务，同一靶点继续允许多GPU按固定热点组分担。全部RFD4完成后进入BoltzGen，再进入初代RFdiffusion；复测范围及时间估算见[PLAN第10.6节](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/merlin/original_definition/PLAN.md#106-已完成靶点的裁剪配对复测)。

### 2026-11-17：取消AF3通过限制的补充数据集

补充集从原67例之外的103个PepSet二聚体中筛选，取消AF3通过要求，继续要求X射线结构、天然肽完整实体无Cys和可评价的天然肽主链。受体允许存在内部整残基未解析区段；以原始沉积实体及坐标确定缺口，并要求缺失区段可保守判定在天然肽8 Å邻域之外。未解析末端沿用此前允许的口径，侧链缺失单独记录。原67例的输入、运行任务及评价分母保持。

103例中63例通过实验方法、完整肽实体和参考主链条件；其中36例纳入，27例缺失区域的位置仍待确认，40例因基础条件排除。36例包括原30例候补、5例内部缺失受体（1j2x、2c3i、2ivz、4u0c、6ej7）及没有整残基缺失的5tgi；已有AF3通过4例、未通过32例，AF3状态仅作标签。补充后可用结构共103例（原67＋新增36），本次完成数据复制，未将新样本加入正在运行的生成队列。

内部缺失的空间判断采用每条共价键≤2.0 Å的上界，根据缺失序列、两侧已解析C/N坐标和重原子键路径计算距离下界；只有所有缺失重原子到天然肽的下界严格>8 Å才纳入。缺失位置尚不能界定的案例保留pending。5tgi的R103–E104 C–N距离为0.809 Å，异常位于8 Å邻域，随原结构保留并明确标注；4x2h已检查全部原始链副本，PepSet与当前沉积结构的肽独立CA拟合RMSD为1.772 Å、受体主链拟合RMSD为13.569 Å，保留坐标来源待核实标记。

36份复合物已复制至[补充结构集](../../../dataset/pepset/merge_sup)，沿用受体长度前缀且保持源PDB内容。完整[选择表](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_supplement/selection.csv.gz)、[缺失区段证据](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_supplement/missing_segments.csv.gz)及[统计](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_supplement/summary.yaml)已保存；逐例原始实体核对见[元数据](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_supplement_metadata.csv)，未压缩的[选择与缺口记录](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_supplement)保留完整证据。实验口径见[本期补充记录](reports/2026.11.15-2026.11.21.md#实验二pepset蛋白线性肽已知表位的短片段骨架召回)。

### 2026-11-17：5 Å热点、受体裁剪与续跑

首批方案已完成准备，并于2026-11-17 14:27:28（Asia/Shanghai）在tmux会话`20261117_bbscreening_5A`启动。保持67例PepSet主名单，以完整受体上的最小重原子距离≤5 Å且SASA>0定义1,329个热点；5e33边界确认后，当前为27例裁剪受体、40例完整受体。裁剪采用整个删除区间距天然肽≥8 Å，并保护每个原≤5 Å接触残基两侧各5 aa；无接触的辅助片段允许保留。6b27的G352-为明确保留的空间例外，最近距离5.869 Å，保留58 aa及全部13个5 Å热点。已采用边界包括5ei3 I193-、3g2s -D26、5j3q -P21、3agy H244-，3s9c保持完整。

首批RFD4新输入覆盖15例、307个热点，新增预算30,700个固定5肽，其中6b27裁剪复测为13个热点、1,300个样本。当时另引用8例已有部分结果的50个原调度任务；交接时仍在运行的4r5i、3h1z保持原任务。现已移除4dg3、5v3r、5huw、5njc、5e33、6g5g的48个旧全长热点组生成入口，六例均按已确认裁剪范围准备。5个有效裁剪案例依次保留311/228/291/330/185 aa，使用35/15/27/21/22个5 Å热点。6g5g的`-K1106`保留185 aa，删除区最近16.51 Å、最小序列缓冲6 aa；原RFD4待派发输入误留848 aa，本次已与其BoltzGen/RFD1裁剪条件统一。旧生成入口已移除，已有完整与部分结果、日志、任务分析元数据保留。BoltzGen与初代RFdiffusion计划各覆盖67例、1,329热点、132,900个样本，其中5e33采用264 aa、24热点的已确认范围。新旧受体条件分别保存，6b27的完整/裁剪对照使用共同5 Å热点和共同保留的受体拟合原子。

5e33已确认采用`-S101,N117-S190,K202-G305,N336-P371,D464-W488,A582-R623,V634-T661,P675-`，保留264 aa、7段，全部25个≤5 Å几何接触残基及24个SASA>0热点均保留，删除区最近8.54767 Å，最小两侧序列缓冲5 aa。Q191–F201和R624–D633两个无接触辅助片段保留。三模型配置及运行脚本已按该范围生成，沿用现有输出格式；5e33尚未开始生成，当前8个GPU生成任务保持运行，17例复测优先顺序保持。

三模型均保留源残基到实际输入及输出编号的对应。2vzg选择原B247–279及B353–372的53个残基，以各模型原生区段表达处理内部删除；连续重编号按映射评价。天然肽参考、严格<5 Å界面分母及428个辅助窗口保持原定义。6b27首份检查的新输出包含58个映射受体残基与5肽，受体主链拟合RMSD为0.193 Å，天然肽界面分母为9，逐残基误差计算通过。3s9c的沉积受体坐标完整，相对当前UniProt P18965存在E156/D157序列删除，本轮仍按沉积实体完整性保留。旧完整受体RFD4与新裁剪结果单列为实际方案比较；只有受体范围、热点和预算相同的结果进入纯模型排名。

执行顺序为RFD4（包含17例裁剪复测）→BoltzGen→初代RFdiffusion。GPU0–7按实际输入长度升序派发，空闲卡优先承接复测并与原有RFD4任务并行；17例全部派发后，空闲卡继续领取原队列任务。每卡同时一个生成任务，同一靶点可按固定热点组使用多卡。OOM后降低批量并保留已有输出，CPU分析独立排队，磁盘保留50 GiB。裁剪后的覆盖收益由实际生成结果评价。

完整[准备统计](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/preparation/preparation_summary.yaml)、[裁剪范围与测量](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/preparation/crop_summary.csv)及[热点表](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv)已保存。当前[生效设置](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/settings.yaml)和[运行状态](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/run.yaml)记录主实验条件；[原始生成结果](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results)与[分析汇总](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results)分别保存原生输出和评价结果。科学步骤及预算见[本期补充记录](reports/2026.11.15-2026.11.21.md#实验二pepset蛋白线性肽已知表位的短片段骨架召回)。

### 初始8 Å条件与切换前记录

以下保留初始8 Å方案及切换前的分时点结果。2026-11-17 10:53:43（Asia/Shanghai）向调度器2071683发送停止派发请求，10:54:12运行状态进入stopping。当时85个调度任务等待，2qos、3agy、5nqv、5ei3、5fml、3emw、4r5i、3h1z的8个生成任务继续完成；原全长实验定义归档于 [rfd4/archive/20261116_linear_5mer_full_length](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_full_length/README.md)。

在PepSet二聚体已知表位上比较初代RFdiffusion（RFD1）、RFD4和BoltzGen，检验生成模型能否提供更高覆盖的天然结合骨架来源。首轮固定5肽，逐个指定距天然肽重原子≤8 Å且受体单独SASA>0的受体残基，每位点初始100个骨架样本；通过受体对齐后的N/CA/C/O窗口RMSD评价召回，前期不运行AF3。已有RFD4与RFD3结果的骨架采样量及部分输入不同，本实验采用共同队列、位点和骨架预算进行比较。

本轮选择已有AF3全长预测成功且晶体主链无内部缺失的样本，允许侧链缺失。通过定义已明确为：seed42、43、44的全部模型中，任一同模型同时满足肽pLDDT≥70、ipTM≥0.7、受体对齐后完整肽骨架RMSD<2.5 Å。170个PepSet二聚体中共有110例通过；其中26例因主链缺口或异常键、9例因非X射线结构、8例因天然肽含Cys不进入本轮，主名单为67例。此前误用最高ipTM代表模型判据得到56例，现已补入符合任一模型通过的11例。

本轮结构合格总体为97例，另30例无通过模型，保留为候补。67例主名单有428个天然5mer窗口，43例支持全部4–9肽长度；保留10例天然肽侧链缺失和21例受体侧链缺失。生成热点按8 Å重新准备后，2,899个候选残基中排除239个受体单独SASA=0残基，保留2,660个位点；按每位点100个采样槽位，每模型名义预算266,000次。原数据选择报告中的1,329个位点对应此前5 Å定义，原428个评价窗口保留。数据集选择已完成，RFD4按蛋白长度升序执行至本次停止派发请求，当前在途任务继续完成。

2026-11-17完成67例的冗余分析：受体序列和UniProt身份均为67种，全部2,211对局部序列比对中，双向覆盖率≥80%时没有一致性≥50%的配对；≥40%和≥30%分别得到66和64组。CATH注释覆盖61例，按完整超家族组合分为45组，另6个未分类案例各自保留，共51组。对四个双向覆盖≥80%的受体对进一步拟合共同N/CA/C/O，1ywo–5xhz、4xc2–5d94和1rxz–5dai的天然5mer最佳RMSD分别为0.993、1.308和1.107 Å，显示局部结合骨架存在重叠；1czy–1lb6为3.512 Å。建议保留全部67例，并在模型比较时补充家族分组统计；本次未改变名单或生成输入。完整[序列比对](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/receptor_sequence_pairs.csv.gz)、[天然界面比较](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/native_interface_pairs.csv.gz)及[家族分组](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/family_identity_groups.csv.gz)已保存，定义和分母见本期周报。

当前67例另完成原始完整观测受体的Cα结构全配对比较，共2,211对，采用tmtools 0.3.0的TM-align，固定配对方向，取按两侧长度分别归一化的TM-score较小值（Min TM）。Min TM≥0.5/0.6/0.7/0.8/0.9下分别有17/13/8/3/1对，涉及25/22/15/6/2个靶点；各阈值下同时满足双侧覆盖均≥80%的配对数为12/12/8/3/1。最高的1rxz–5dai为0.9133，最低覆盖97.17%，对应Cα最小二乘RMSD为1.580 Å。3obq–3r42和1w80–3h1z的Min TM为0.7508和0.6152，但结构对应的接触集合Jaccard均为0，整体折叠相似性与结合表面重叠需分别统计。接触定义为原始复合物重原子距离≤5 Å，包含SASA=0残基。见[结构相似性报告](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/structure_similarity.md)及[全部配对表](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/receptor_structure_pairs.csv.gz)。

结合模式去重使用“受体相似、相同位点、肽结合姿态相似”的联合工作判据，全部比较采用原始完整观测受体。先以Min TM≥0.5筛出17对，再要求映射后受体接触集合双向重叠均≥50%，得到12个同位点配对。用全部TM对应受体残基的N/CA/C/O进行一次全局Kabsch拟合，将同一变换用于肽；在主阈值2.5 Å下选定一个连续N→C肽偏移对应。要求逐残基主链RMSD≤阈值的几何对应覆盖双方观测肽各≥80%，且整段对应主链的总体RMSD≤阈值。代表按分辨率优先、同分辨率保留较长肽排序；被移除样本的全部天然肽界面残基还须得到几何对应，保留代表的额外界面残基继续保留。这些数值作为本数据集的分析标准，另以2、1.5、1 Å检验阈值敏感性。

2.5 Å下唯一相似结合模式候选为1rxz–5dai：观测肽长11/9 aa，原始编号1rxz L3–11↔5dai L330–338，对应主链RMSD为0.9114 Å，双方几何覆盖为9/11（81.82%）与9/9（100%）。5dai的天然界面8/8个残基全部覆盖（L336 SER为非接触残基），1rxz额外L1、L2均为界面残基；两者分辨率均为2.0 Å，因此方案保留1rxz、移除5dai。其余16对中，9对同位点但肽姿态不同，2对肽长度仅部分对应，5对位点不同或部分重叠（1对明确不同、4对部分重叠或未确定），均保留。2xcb–5lyn的Min TM为0.8325，肽姿态RMSD为7.5208 Å；1ywo–3i5r的接触重叠为92.3%/80.0%，肽方向余弦为−0.8805、姿态RMSD为13.5567 Å，支持分别保留。

下表从67例起始队列模拟结合模式去重；四个阈值使用同一2.5 Å选定的连续对应，保留数均要求被移除样本的完整天然界面有代表。

| Pose threshold (Å) | Similar-pose pairs | Proposed retained complexes |
| ---: | ---: | ---: |
| 2.5 | 1 | 66 |
| 2.0 | 1 | 66 |
| 1.5 | 1 | 66 |
| 1.0 | 0 | 67 |

1 Å下1rxz–5dai仅5个对应残基达标，未达到双方80%几何覆盖。仅受体结构归组的54例用于受体层面的模拟；当前结合模式方案建议保留66例，实际队列及全部模型任务继续保持67例。方法、逐对结果和模拟名单见[结合模式报告](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/binding_mode_report.md)、[配对数值表](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/binding_mode_pairs.csv)、[阈值汇总](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/binding_mode_summary.csv)及[建议名单](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy/binding_mode_proposed_selection.csv)。

2026-11-17将生成阶段主评价改为界面残基骨架覆盖，允许使用5mer中准确的连续部分；完整窗口召回保留为辅助结果。受体对齐后按同名N/CA/C/O计算逐残基RMSD，连续对应保持N→C，主阈值<2.5 Å，另报<2/<1.5/<1 Å。主表采用逐残基覆盖，并给出至少连续2–5个残基全部达标的支持。以天然肽距受体<5 Å的界面位置为分母，各位置取不同样本及热点的并集；每样本对每位置最多计一次命中。实现与使用见[分析入口](../../../method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/README.md)。

截至12:42:30，已完成48例已有记录的重分析，共142,126个有效骨架；主批次在tmux中使用8个CPU进程，5ei3在确认旧分析结束后补入。主表为40例完整预算、1,420个热点、142,000个有效骨架，天然肽界面364个位置；8例部分预算共126个样本另列。主阈值下覆盖349/364＝95.88%，复合物等权宏平均95.77%，28/40例界面全部覆盖；至少连续2、3、4、5残基支持分别为325、298、283、262个位置。相同40例的旧窗口召回为135/264＝51.14%，两者分别采用位置和窗口分母。新分析未修改原窗口结果或生成状态；收尾中的复合物由原任务入口自动采用新口径。已保存[主汇总](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/interface_coverage/coverage.csv)、[逐复合物结果](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/interface_coverage/complex_coverage.csv.gz)、[逐残基结果](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/interface_coverage/residue_coverage.csv.gz)和[同队列新旧指标](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/interface_coverage/window_comparison.csv)。

2026-11-17补充8/7/6/5 Å热点子集比较，固定上述40例、每热点100个原样本，以逐残基界面覆盖统计。四个范围分别覆盖349/347/342/340个位置（分母364），样本量为142,000/113,600/84,300/71,900；完全覆盖分别28/27/23/22例。5 Å比8 Å少49.37%的样本、少9个覆盖位置，7 Å少20%的样本、少2个位置。按当前节省计算的目标，建议下一轮优先5 Å；接近原覆盖范围的方案为7 Å，当前生成输入仍为8 Å。完整[距离对照](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/hotspot_radius/radius_summary.csv.gz)及[丢失位置](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/hotspot_radius/lost_interface_residues.csv.gz)保留四阈值和采样前缀结果。

同日核查27例裁剪建议，按包含边界残基的删除规则、原作者编号和实际序列位置计算。18例满足标注一致、删除区距天然肽≥10 Å、新端点到<5 Å接触区至少5 aa缓冲；其中10例未切开缓存二级结构注释。5j3q P20、3agy N263、3s9c L145分别与当前结构Y20、R263、S145不符，按数字边界的统计均标记为候选。6b27、2vzg、2xpn、3r42、5nqv、3s9c会删去10 Å内结构；5ei3缓冲为4 aa，数值候选K192-可恢复到5 aa。2vzg删除中段后保留33+20 aa，两端C–N相距24.78 Å；3g2s会分开SG距离2.04 Å的C34/C73配对。6b27去掉K374、G397、K398三个热点后，已有骨架池仍覆盖9/9个界面位置，但裁剪后生成效果尚待检验。[27例完整表](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/crop_proposals/crop_proposal_summary.csv.gz)、[调整候选](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/analysis/crop_proposals/crop_adjustment_candidates.csv.gz)及[文献与源码笔记](../../../method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261116_linear/crop_literature.md)已保存。

RFD1官方建议约10 Å上下文并保留二级结构、减少断链；5 aa并无本次检索支持的跨模型验证。RFD/Boltz的训练token裁剪不作为本轮推理半径依据，内部删除须保留模型实际支持的断点或编号间隙；当前连续重编号入口需要在正式裁剪准备时调整。此次没有生成裁剪结构、改变热点输入或启动新模型；后续仍采用天然肽界面逐残基RMSD和残基占比，不要求连续窗口。

固定5肽代码按[benchmark_model_5mer](../../../method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/README.md)内的四个脚本组织。每热点保留100个骨架及前10/25/50/100样本曲线；覆盖和窗口两种结果均记录命中样本数与贡献热点数。11个缺失TIP原子坐标的位点继续保留。

已完成完整8 Å热点预算的45个复合物（1,662个热点、166,200个有效5肽骨架、417个天然界面残基、305个天然5mer滑动窗口）在<2.5、<2.0、<1.5、<1.0 Å下的残基级界面覆盖率分别为402/417（96.40%）、380/417（91.13%）、344/417（82.49%）、284/417（68.11%），同队列滑动窗口补充召回率分别为153/305（50.16%）、122/305（40.00%）、106/305（34.75%）、78/305（25.57%）。在5 Å热点与受体裁剪方案下，首批完成的4个复合物（1w80、4bt9、5crw、6b27）在<2.5 Å下界面残基覆盖率均为100%（34/34），其中6b27裁剪受体（G352-，58 aa）在<2.5至<1.0 Å四个阈值下均覆盖9/9个天然界面残基，与完整受体同热点子集相比无覆盖损失。三模型按[统一调度器](../../../method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/run_benchmark.py)以RFD4→BoltzGen→初代RFdiffusion顺序推进（初代RFD的`SE3nv`环境已完成CUDA构建修复）。

结果见[数据集报告](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_selection/report.md)、[主名单](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_selection/selected_complexes.csv)、[候补](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_selection/reserve_complexes.csv)。主实验热点表位于[hotspots_mapping.csv](../../../runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv)，逐模型任务清单和运行脚本位于[任务目录](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/_work)。后续比较4–9肽、连续拼接、序列过滤和直接生成；生成器选择规则继续按计划讨论。

完整方案与完成条件见[20261116_bbscreening/PLAN.md](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/merlin/original_definition/PLAN.md)，入口见[实验目录](../../../method_development/rfdscreening/bbscreening_benchmark/rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/README.md)，本期方案记录见[2026.11.15–2026.11.21周报](reports/2026.11.15-2026.11.21.md)。完整运行与交付分别使用`runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset`及`final/rfdscreening/bbscreening_benchmark`。首轮完成判据为三个模型全部声明条件及预算前缀结果齐全，并形成有配对证据支持的选择结论或无法稳定选择的依据。

## 2026-11-16：统一协议扩展至KEAP1、PD1与WDR5

本轮将已有MDM2、PDL1和IL23R的RFD4表面扫描扩展至KEAP1、PD1和WDR5，检验候选产出与表面覆盖在其他AFscreening已测靶点上的表现。三个靶点于2026-11-16进入RFD4生成，并于2026-11-17 00:21:34（Asia/Shanghai）按用户要求暂停；所属生成任务与接续流程均已退出，GPU0、2、4已释放。已有输入、生成结果、日志及未完成轮次状态保留。完整科学参数和分阶段结果维护于[本周报告](reports/2026.11.15-2026.11.21.md)。

固定已有模型快照、`medium/front_loaded`的60步采样、每热点100个5–12 aa无Cys原生序列—结构样本、单样本batch、SASA>0单残基热点及TIP/Gly-Pro ALL/Ala CB规则。受体固定序列和骨架相对几何，侧链自由生成。生成后沿用接触与排斥筛选，再按唯一序列执行AF3 seeds42/43/44、每seed5个sample和10次recycle。共同模型通过阈值为ipTM>0.70、肽pLDDT>70、受体对齐后的肽骨架RMSD<2.5 Å。

| Target | Crystal chain/range | Coordinate residues | RFD4 GPU | AF3 GPUs | Stage |
|---|---|---:|---:|---|---|
| KEAP1 | 7K2H B327–609 | 283 | 0 | 0, 1 | Paused |
| PD1 | 5GGS Z31–143 | 113 | 2 | 2, 3 | Paused |
| WDR5 | 6DY7 A31–334 | 304 | 4 | 4, 5 | Paused |

KEAP1采用7K2H链B327–609，共283个WT残基，与已有312–624 WT输入中的对应序列完全一致；晶体缺少两端312–326和610–624，各15个残基，AF3输入按相同映射裁剪MSA与模板。当前受体得到257个SASA>0热点，全部保留，每热点100个无Cys样本，总计划25,700个。原生输入验证确认，RFD4在施加热点选择前补齐缺失原子身份，Y329、E540、E542、S592和E593五个热点均保留有效条件特征；1,132个受约束骨架原子的坐标全部有效。缺失的未约束侧链坐标保持未指定，沿用RFD4原生采样。KEAP1运行记录于2026-11-16 20:02:31（Asia/Shanghai）进入RFD4阶段，使用GPU0。已有AFscreening的7K2G参照保留，后续按共同残基编号比较（原 2FLU 候选文件已随 2026-12-08 KEAP1/PD1/WDR5 暂停原始生成清理移除）。

PD1和WDR5分别完成113和304个受体残基的准备，获得103和258个表面热点，对应10,300和25,800个生成样本。运行记录于2026-11-16 19:33:13和19:33:14（Asia/Shanghai）分别进入RFD4阶段，使用GPU2和GPU4。暂停时保留的原生结构文件数为PD1 6,165、KEAP1 1,398、WDR5 1,548；该数量按原始生成文件统计，无Cys接收样本和筛选通过序列尚待汇总。三个靶点均在RFD4阶段暂停，尚未进入接触筛选及AF3。

既定流程为每靶点使用一张GPU生成，完成后立即筛选，再在分配给该靶点的两张GPU上运行加速AF3，三个流程独立推进。当前保持暂停，恢复需另行授权。本轮保留每热点预算和seed42起始、补采轮次递增seed的规则；单卡生成改变历史双卡运行的随机流分配，实际轮次与资源设置随运行记录保存。

实验归入`surface/20261023_rfd4_scan`，靶点配置位于[实验定义目录](../../../method_development/rfdscreening/surface/20261023_rfd4_scan/targets)，完整运行数据位于[运行目录](../../../runs/rfdscreening/surface/20261023_rfd4_scan/targets)，最终结果位于[交付目录](../../../final/rfdscreening/surface/20261023_rfd4_scan/targets)（KEAP1/PD1/WDR5 暂停原始生成已于 2026-12-08 清理）。热点数由本轮晶体受体的SASA计算确定，每靶点目标样本量为100×热点数。

完成判据为每个热点保留100个无Cys样本、全部筛选通过的唯一序列完成15个AF3模型、父结构—序列配对具备完整指标和实际接触统计。结果分别报告生成样本、筛选通过配对、送测唯一序列、通过唯一序列及覆盖残基；与AFscreening比较时使用共同6–12 aa区间和共同受体编号，保留AFscreening的锚点保持评价。

## 当前结论与进展

本项目初步评估RFDscreening能否补充AFscreening的表面结合区域探索。本轮在MDM2、PDL1和IL23R分别获得48、21和37条无Cys联合通过序列，IL23R覆盖三个天然界面外片区。这些区域均已有原始AFscreening重复锚点支持，当前结论支持将RFDscreening作为补充设计路线：为共同潜在区域增加序列与骨架候选，并通过不同生成路线加强区域支持。本轮尚未观察到原始重复锚点覆盖范围之外的独立结合片区，详见[本周实验报告](reports/2026.10.19-2026.10.25.md)。

**2026-10-22补充Cys条件。** 已完成三靶点的ProteinMPNN命令未排除Cys。新设计默认使用`mpnn.omit_AA="C"`，CLI传入`--omit_AA C`，固定受体A并在设计肽B时排除Cys。三份已完成运行配置显式记录`omit_AA=""`以保留实际历史协议，原始模型和指标继续保留。按现有序列事后筛出无Cys子集，MDM2/PDL1命中仍为48/21条，IL23R由38减为37条，命中热点由11减为10。被排除的唯一通过候选是天然界面L113条件的CPPGLLC，因此无Cys子集的天然界面命中数为0；其余37条位于既有非天然界面片区。以下总结果表保留原始允许Cys条件，无Cys统计见[附表](reports/data/PDL1_IL23R/no_cys_summary.csv)。

IL23R天然界面在当前参数与预算下无Cys零通过，已有高置信度序列主要未保持RFD父骨架姿态。本轮RFD3设置、每热点10条骨架及MPNN温度0.1、每骨架10次采样尚未优化；生成条件与采样覆盖均是待比较因素。该区域可作为后续参数优化的参考，结合三个天然界面外片区的通过结果，继续以区域覆盖和候选产出评估方法。结构及序列比较作为优化线索保留于[天然界面分析](reports/2026.10.19-2026.10.25.md#native-interface-cys-20261022)。

MDM2、PDL1和IL23R均已完成逐表面残基扫描、AF3预测、metrics及表面分布。各靶点内部按唯一序列去重预测，成功要求同一模型同时满足ipTM>0.70、肽pLDDT>70及受体对齐后的肽骨架RMSD<2.5 Å。

| 靶点 | 命中输入热点/扫描热点 | 命中唯一序列/预测唯一序列 | 命中父骨架 | 三seed均有通过的配对 | 15/15通过的配对 |
| --- | --- | --- | --- | --- | --- |
| MDM2 | 6/79 | 48/5408（0.888%） | 12/790 | 35 | 16 |
| PDL1 | 7/102 | 21/7435（0.282%） | 8/1020 | 4 | 1 |
| IL23R | 11/278 | 38/19929（0.191%） | 16/2780 | 26 | 10 |

PDL1于2026-10-20 07:58:07完成全流程，116,940行metrics全部status=ok。IL23R于2026-10-22 06:03结束AF3、11:26:04完成后处理：2780条骨架、27,800次序列采样、19,929条唯一序列和298,935个独立模型；21,315个父骨架—序列配对产生319,725行metrics，seed/sample完整，无重复或缺失，六项指标均为有限值。

IL23R的38条命中序列来自11个输入热点，H313为11/80条、V162为6/68条、A228为5/66条、V294为5/71条、S226为4/79条，其余命中来源为L113、W242、C253、N266、F311和F312。H313的11条中10条在三个seed均有通过模型，4条15/15通过；V294的5条均仅通过1–3个模型，尚无三seed共同支持。全部403个通过模型对应38个唯一配对。

对每条命中序列选取表中RMSD最低的通过模型，按≤5 Å重原子距离描述接触：27/38代表同时接触225–231与311–316组成的片区，25/38代表接触其指定hotspot。V162、C253、V294条件下13条序列的代表模型距指定残基为5.63–10.62 Å，实际位置分别偏向168–180、254–281和上述主片区。热点图按生成条件归属着色，实际接触详见[代表模型接触表](reports/data/PDL1_IL23R/IL23R_representative_contacts.csv)。主片区包含当前24–317构建体的C端附近残基，H313距截断点仅4个残基；空间结论适用于该受体构建体。

IL23R的107个RSA<20%输入热点中，V162/W242/C253/V294/H313五个热点产生25/38条命中序列和7/10条15/15通过序列。这五个热点均不在RSA≥20%的入口名单，结果继续支持采用SASA>0纳入规则。

IL23R于10月21日06:32实际扩展至GPU6/7/2/3/4/5；AFscreening最终report完成、controller退出且四卡释放后才接续。10月22日上午发现指标进程池通信阻塞，改为有界分批提交并于10:23续跑；1500行真实模型的全部指标及顺序与原实现一致，23项相关测试通过，最终全量分析与校验成功。所有时间均为Asia/Shanghai。完整结果、稳定序列和空间解释见[本周实验](reports/2026.10.19-2026.10.25.md#实验以sasa0表面残基为热点的短肽设计与结合区域分析)。

**2026-10-22用户明确的主比较：原始5肽筛选及重复锚点区域。** 本议题以`screening_targets/154pattern/<靶点>/analysis/sidechain_clusters/`已有的samples、candidates、members和表面覆盖表为依据，AFscreening保留ipTM>0.5的原始5肽，重复锚点使用全部eligible候选。MDM2、PDL1、IL23R分别有29732、30475、20824条初筛通过的唯一5肽，合格重复锚点中心分别为8282、12343、6749。RFDscreening通过片段覆盖的MDM2口袋、PDL1两片表面、IL23R四片表面，均在这些原始重复锚点结果中已有支持。

IL23R的225–231/311–316片区原本就含排名第7的SH000007（NSHNI中的Ser），有553条不同5肽、557个唯一序列×位置支持；RFDscreening在该片区得到27条通过序列。此结果支持“原始5肽提供重复侧链位置线索，局部骨架生成及序列设计进一步获得具有骨架保持支持的肽”。本批主要体现共同区域验证、序列与骨架的补充，以及区域产出权重的差异；未出现可认定为原始筛选完全遗漏的独立表位。MDM2、PDL1的RFD全部通过接触残基均有原始eligible中心覆盖；IL23R有少量已有片区的边缘接触延展，317号残基因5MZV参考缺失单独注明。详细证据见[原始5肽与锚点对照](reports/2026.10.19-2026.10.25.md#initial-5mer-anchor-comparison-20261022)。

原始目录已有数据足以支持上述区域判断。本轮额外全模型接触提取在用户指出重复读取前已完成，保留为补充材料；后续主分析直接复用既有表。以下B6拼接对照按用户要求作为补充参照保留。

**2026-10-22与当前AFscreening B6的空间对照：** 三个靶点均支持共同结合片区与不同序列来源的互补，本批尚未识别出B6完整通过候选完全未覆盖的独立片区。MDM2共同覆盖p53口袋；PDL1共同覆盖106–110/128–134附近及54–66/113–125附近两片表面；IL23R共同覆盖天然界面、168–180、225–231/311–316和242–281附近四片表面。对照使用B6三个预算的完整通过候选及实际模型接触，详情见[本周跨方法对照](reports/2026.10.19-2026.10.25.md#rfds-afs-comparison-20261022)。

此前IL23R分布比较引用2026-10-10的旧B2/B3集合；当前B6已补齐6–9肽并保留两方法Top200。其每方法300万档有170条联合loose序列的代表同时接触225–231和311–316，其中143条联合tight。因此该片区应列为当前两方法共同支持的位置。RFDscreening的48/21/38条通过序列分别与当前B6三个预算的全部入选序列无重叠，体现同片区下的序列多样性补充。两条路线共同使用AF3复预测，现有互证属于计算设计证据。

MDM2已完成全部79个SASA>0热点：790条骨架、7900次序列采样、5408条唯一序列和81,120个唯一AF3模型。6028个父骨架—序列配对产生90,420行评价，全部status=ok，seed/sample齐全，无重复行或缺失指标。

按ipTM>0.70、肽pLDDT>70、肽骨架RMSD<2.5 Å联合筛选，全局得到48条唯一命中序列、12条父骨架和454个唯一通过模型，分布在L57、G58、M62、V75、V93和I99六个输入热点。35条命中序列在三个seed下各有至少一个模型通过，其中16条的15个模型全部通过。V75命中18/81条唯一序列；G58的8条命中序列均为15/15通过。其余73个热点在本次预算和阈值下无命中。

2026-10-19（Asia/Shanghai）补充任务于11:30:13完成新增270条骨架、11:30:42完成新增2700次MPNN采样、13:35:37完成新增1793条唯一序列的26,895个AF3模型。全量metrics和表面图随后更新完成。原52热点的14条命中序列及100个通过模型保持；新增27热点在L57/G58/V75/I99获得34条命中序列、10条父骨架和354个通过模型。这表明本次RSA≥20%筛选确实漏掉了能够产生预测支持设计的低暴露口袋位置。

首轮52热点的指标和表面输出保存在[首轮记录](../../../runs/rfdscreening/surface/20261016_rfd3_scan/MDM2/results/records/rsa20)，重新计算后其61,290行指标全部保持一致。当前[热点表](../../../final/rfdscreening/surface/20261016_rfd3_scan/MDM2/surface_hotspots.csv)及[表面图](../../../final/rfdscreening/surface/20261016_rfd3_scan/MDM2/figures/surface_hotspots.png)按79热点统计；每热点序列去重后，任一模型同时满足三项阈值即计该序列命中，颜色深浅对应命中序列比例。

- [2026.10.12–2026.10.18：表面准备、骨架和序列设计](reports/2026.10.12-2026.10.18.md)
- [2026.10.19–2026.10.25：首轮AF3评价与正SASA补充](reports/2026.10.19-2026.10.25.md)
- [运行配置](../../../method_development/rfdscreening/surface/20261016_rfd3_scan/MDM2/config.json)、[逐模型指标](../../../final/rfdscreening/surface/20261016_rfd3_scan/MDM2/metrics.csv.gz)

## 研究问题与方法建立

本项目对同一受体的每个表面残基分配相同骨架生成预算，依次执行RFD3局部条件骨架生成、ProteinMPNN序列设计和AF3复预测，初步评估5–12肽能否覆盖AFscreening已有候选区域之外的表面，以及能否为共同区域补充序列与骨架。

研究动机来自AFscreening候选的空间集中：[IL23R界面分析](../AFscreening/reports/2026.10.05-2026.10.11.md#experiment-12)中，合并B2/B3的553条通过序列有539条位于经典界面，其余14条位于另外两处表面。因此，本项目分别保存指定hotspot、生成位置和AF3预测位置，供后续空间覆盖比较。

当前完整流程为：

```text
受体结构与已有AF3输入
  → SASA/RSA与残基编号映射
  → 每表面残基一个RFD3条件，各生成10条5–12肽骨架
  → 规范受体A/肽B，转换为PDB
  → ProteinMPNN每骨架采样10条序列
  → 唯一序列AF3预测，保留全部父骨架关系
  → 每父骨架—序列—seed—sample计算连续指标
  → 同一规则筛选与表面分布分析
```

研究条件限定为所选受体构象、普通残基线性肽及固定生成预算。表面扫描结果按实际接触区域与通过候选汇总。

## 2026-10-23：RFD4表面短肽扫描方案

目的：初步评估RFD4能否为MDM2、PDL1、IL23R增加通过的多肽候选，并比较其与RFD3及AFscreening的区域覆盖。

采用RFD4直接联合生成序列与结构，每个SASA>0表面热点生成100个5–12 aa无Cys线性肽样本，直接使用原生序列进行AF3复预测。ProteinMPNN重设计步骤取消。

受体均采用晶体结构：MDM2为1YCR A25–109（85残基、79热点），PDL1为4ZQK A18–132（115残基、105热点），IL23R为5MZV C24–316（293残基、280热点）。PDL1的133–134及IL23R的317缺少晶体坐标，使用实际解析端点并同步适配AF3输入。共464个SASA>0热点，目标为46,400个无Cys生成样本。

热点采用RFD4原生的`C_HOT=true`与`select`原子选择表达式。TIP/ALL保留为本项目选原子规则的简称：准备配置时将TIP展开为具体原子名，Gly/Pro选择整个残基，Ala选择CB；RFD4接收转换后的实际原子选择。

流程：**晶体受体与SASA>0表面热点 → RFD4联合生成100个样本/热点 → 无Cys序列检查 → AF3复预测 → metrics与表面分布比较。** 完整实验步骤已写入[本周周报](reports/2026.10.19-2026.10.25.md)的RFD4方案部分。

本方案将上一轮每热点“10条骨架×10次MPNN采样”改为“100个RFD4序列—结构联合样本”，用于比较两条完整设计路线的表面探索结果。旧RFD3采用事后无Cys子集，新流程采用生成条件及输出序列检查，两者按各自实际协议记录。2026-10-23已完成三个靶点各一个真实样本的完整流程验证，45个AF3模型的metrics均完整有效。全量任务已在tmux会话`rfdscreening_RFD4`的`full`窗口启动，使用GPU6、7，按MDM2→PDL1→IL23R依次完成RFD4生成、AF3、metrics和接触区域统计。RFD4统一调用模型仓库的`run.sh generate`。运行入口与配置见[本轮目录](../../../method_development/rfdscreening/surface/20261023_rfd4_scan/README.md)。

RFD4接口依据本地 `/home/junjiechen/install/RFdiffusion4-proteina/docs/`（`reference/annotations.md`、`how-to/binder-in-10-lines.md`、`how-to/run-the-model.md`）。本地可用CLI位于`/home/junjiechen/install/RFdiffusion4-proteina/.venv/bin/rfd4-generate`。

## 已确定的输入与生成协议

| 项目 | 采用定义 |
| --- | --- |
| 首轮受体 | 1YCR链A原编号25–109，共85残基；序列与已有MDM2_25-109_WT_data.json一致 |
| 编号 | 受体规范为A1–85，生成肽为B；保存原链号、残基号与规范编号映射 |
| SASA | 受体选定链，1.4 Å探针、100个球面采样点 |
| RSA | SASA除以各氨基酸的Tien等人2013最大参考面积，采用Wilke表 |
| 当前表面集合 | SASA严格>0，配置min_rsa=0.0；首轮RSA≥0.20记录单独保留 |
| hotspot | 每个入选残基独立设置；一般用TIP，Gly/Pro用ALL，Ala用唯一侧链重原子CB |
| 原子选择 | ALL包含准备结构中的全部残基重原子；选中残基内部不再按原子SASA过滤 |
| RFD3预算 | 每hotspot使用n_batches=10、diffusion_batch_size=1、seed42 |
| 肽长与形式 | 每batch从5–12抽取一个长度；线性肽，is_non_loopy省略以使用模型默认 |
| contig | MDM2为5-12,/0,A1-85；受体固定 |
| ProteinMPNN | 固定A链，仅设计B；proteinmpnn_v_48_020.pt，temperature=0.1 |
| MPNN预算 | batch_size=10、number_of_batches=1、seed42；每骨架固定采样10次 |
| AF3 | seeds42/43/44，每seed5个sample，10recycles；受体复用MSA/template，多肽空MSA/template |
| 执行 | RFD3与MPNN使用原生CLI，AF3使用AFscreening加速runner；IL23R先用GPU6/7，后续预测使用2–7 |

RFD3的hotspot同时影响接触条件与生成中心：`infer_ori_strategy="hotspots"`依据选中原子和12 Å内固定原子的平均坐标确定朝外方向，再外移10 Å。多个hotspot在单次输入中共同形成一个中心；本项目每次只指定一个表面残基。

2026-10-16讨论曾提出固定各长度名额，随后确定每batch独立抽取长度。实际长度分布随骨架清单保存，预算按热点计数。

表面定义经历两步：首轮RSA≥0.20选中52残基；随后核对1YCR中p53 F19/W23/L26的≤4 Å受体接触，发现L57、G58、I61、V75在首轮被排除。2026-10-19据此补充其余27个正SASA残基。首轮配置、映射、骨架和序列清单保存在[首轮记录](../../../runs/rfdscreening/surface/20261016_rfd3_scan/MDM2/results/records/rsa20)。

## 序列复用与预算口径

设表面残基数为H、全部采样中的唯一序列数为U，则生成10H条骨架、100H次MPNN采样和15U个唯一AF3模型。每条原始采样记录保留hotspot、父骨架和采样编号。

相同预测输入下，同一序列共享一组AF3模型；同一父骨架内的重复序列合并评价，不同父骨架分别计算RMSD。因此，预测模型数与评价行数采用不同分母：评价行数等于唯一父骨架—序列配对数乘15。

补充流程保留已有骨架和采样，只给未完成任务分配GPU；RFD3使用skip_existing恢复结构，MPNN复用完整FASTA，AF3跳过完成序列。2026-10-16迁卡续跑保留原271条骨架，剩余249条使用重建的进程随机流；该随机过程差异保留在周报。

## 预测前后比较与指标

每个RFD3复合物作为其设计序列的父参考。预测与参考分别声明受体/肽链，链内残基按有序位置对应；设计肽序列可以不同于父骨架参考序列。

受体匹配残基的N、CA、C、O进行proper Kabsch拟合，得到的同一刚体变换作用于肽。肽全部L个位置的4L个骨架原子直接与父参考比较，RMSD为`sqrt(sum(||x_AF3_aligned-x_RFD3||²)/(4L))`。

| 字段 | 定义 |
| --- | --- |
| target_alignment_rmsd_A | 受体N/CA/C/O拟合RMSD，Å |
| peptide_backbone_rmsd_A | 受体对齐后，肽N/CA/C/O相对父骨架RMSD，Å |
| iptm | 同一seed/sample的summary原始ipTM |
| peptide_plddt | 同一模型CIF中全部肽原子B_iso算术平均，0–100 |
| pae_min | 两方向chain_pair_pae_min的较小值，Å |
| ipae | 两方向chain_pair_pae_min的算术均值，Å |

链级PAE矩阵通过实际链顺序取值；summary的chain_ids若按token重复，按首次出现顺序去重。2026-10-16讨论曾提出完整链间PAE均值，后续已确定上述两方向最小值均值定义。

`metrics.csv`以“hotspot—父骨架—唯一序列—seed—sample”为行，保留肽长、结构与summary来源、status及缺失原因。缺失骨架原子或映射不完整时，同行记录具体错误及已读取指标。

当前筛选使用ipTM>0.70、肽pLDDT>70、肽骨架RMSD<2.5 Å。逐模型连续数值全部保留；其他loose/tight分级尚待确定。

## 代码与产物职责

[使用说明](../../../src/rfdscreening_full_surface/README.md)维护运行命令和参数接口。表面扫描由 `pipeline.py` 调度，受体准备、原生后端转换、AF3 和结果分析分别由对应模块负责。当前运行写入 `runs/`，已有 `results/data/` 布局按运行实际位置读取。BBscreening 和片段拼接有各自的研究入口。各层的配置、执行状态和数据归属见[状态所有权地图](architecture.md#三状态所有权地图)。

统一分析从BioScript复制必要函数后独立运行。各项目负责提供自己的真实参考关系，D肽镜像及修饰残基适配继续由相应项目准备。

## 2026-10-19 – 10-22：历史讨论与执行记录（已结案）

已授权的正SASA补充流程、90,420行指标计算及79热点成功分布已完成并核验。当前结果支持保留SASA>0作为该表面扫描的纳入规则，RSA继续作为暴露程度描述指标。

2026-10-19用户授权将相同完整流程用于PDL1和IL23R。两靶点分别沿用AFscreening已有的PDL1 18–134（117残基）和IL23R 24–317（294残基）WT构建体。输入采用各自已经通过单体QC且ranking_score最高的seed42/sample0模型：PDL1与8ALX的115个对应残基骨架RMSD为0.919570 Å，IL23R与5MZV的293个对应残基为1.444040 Å。完整单体的主链与侧链原子齐全，序列与相应现有AF3输入一致；按已有residue_map还原UniProt编号后提取链A用于RFD3。输入来源及编号保存在各运行`results/data/target/source.json`中。

PDL1完成102个SASA>0热点、1020条骨架、10200次序列采样；IL23R完成278个热点、2780条骨架、27800次序列采样。每热点10条5–12线性肽骨架、TIP/Gly-Pro ALL/Ala CB、ProteinMPNN 020权重与温度0.1、AF3 seeds42/43/44和每seed五个sample、六项metrics及成功阈值全部沿用。AF3按各靶点内唯一序列去重，PDL1为7435条、IL23R为19929条。两个靶点按PDL1→IL23R依次运行并完成指标校验与表面图；IL23R后续预测已按授权扩展为六卡。

2026-10-19 16:50:54（Asia/Shanghai）在tmux会话`rfdscreening_PDL1_IL23R`启动[接续脚本](../../../method_development/rfdscreening/surface/20261016_rfd3_scan/run_pdl1_il23r.sh)（两靶已于 10-20/10-22 全部完成交付）。启动核验时PDL1两卡各输出2条带metadata骨架，受体序列保持、肽长在5–12范围；IL23R配置与全部条件已准备并通过原生解析，每个靶点在metrics完成后检查行数、seed/sample与指标完整性，再生成表面分布。

运行入口：[PDL1配置](../../../method_development/rfdscreening/surface/20261016_rfd3_scan/PDL1/config.json)、[IL23R配置](../../../method_development/rfdscreening/surface/20261016_rfd3_scan/IL23R/config.json)。表面图使用各自单体前后视角，沿用相同命中率配色和统计口径。两份输入共有380个条件，零SASA残基排除；本次仅增加靶点，各自输出独立保存。

2026-10-22结果分析已补充38个命中序列代表AF3模型的受体接触残基及指定hotspot最小距离，5 Å仅用于描述代表结构的接触分布，成功筛选继续沿用原三项阈值。全量生成骨架和AF3模型的位置转移统计尚未开展。

与AFscreening比较时，优先使用同一受体编号体系和实际接触表面；统一受体构建体、肽长和AF3协议，并注明两路线的生成预算。空间覆盖建议按“序列—受体残基”去重，seed/sample作为额外支持信息。

## 方法参考

下列资料来自2026-10-16原讨论；实际运行定义以本地生效配置为准。

- [RFD3输入与热点说明](https://raw.githubusercontent.com/RosettaCommons/foundry/production/models/rfd3/docs/input.md)
- [RFD3热点定位实现](https://raw.githubusercontent.com/RosettaCommons/foundry/production/models/rfd3/src/rfd3/utils/inference.py)
- [ProteinMPNN参数说明](https://raw.githubusercontent.com/dauparas/ProteinMPNN/main/README.md)
- [LigandMPNN采样接口](https://raw.githubusercontent.com/dauparas/LigandMPNN/main/run.py)
- [AF3置信度输出](https://raw.githubusercontent.com/google-deepmind/alphafold3/main/docs/output.md)
- Tien等，2013，最大残基溶剂可及面积，DOI：10.1371/journal.pone.0080635。
