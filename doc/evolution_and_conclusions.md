# FragStitch 方法演进决策链与历史实验结论总表

本文件沉淀片段拼接从 V1 原型演进至当前精简核心引擎（`engine/`，分支 `refactor/streamlined-pipeline`）的完整科学决策链、关键数值证据、已封账的负结果与原始运行出处。实时引擎参数见 [engine/README.md](../engine/README.md)，仓库架构与统一评价口径见 [architecture_and_metrics.md](architecture_and_metrics.md)，日常活跃主线见 [INDEX.md](../INDEX.md)。

---

## 一、V1 → V3.2 冻结生产基线演进（2026-11-25 至 2026-12-04）

> 退役 V1/V2 源码存档于旧仓 Git 附注标签 `archive/rfdscreening-v1-v2-20261208`（`63af813`）；V3.0 冻结数值附录见 [engine/EVOLUTION_V1_TO_V3.md](../engine/EVOLUTION_V1_TO_V3.md)；V3.2 冻结引擎位于 `engine` 标签 `v3.2-stage1-frozen`（`37707d8`）。

| 阶段 | 时间 | 核心实验与关键实证证据 | 锁定决策 / 淘汰项 |
| :--- | :--- | :--- | :--- |
| **1. 片库边界与接缝底线** | 11-25 | 57 例开发集上 `5mer+3mer` 跨度仅 `14/57`；单起点原型产出 `0` 全长链；`whole_source` 剔除 `12%` 异常片段；`affected` 全受影响键联合优化将内部肽键损失 $J_z$ 从 `64.13` 压至 `5.73`（接受 `1,724/2,400`）。 | 锁定 `whole_source`、跨来源统一反式肽键、`affected` 联合优化；淘汰 `5mer+3mer` 混合库与单起点生长。 |
| **2. 8-mer 主库与双向搜索** | 11-26 至 11-28 | 切换 RFD4 `k=16` 8-mer 主库；双向 PUCT 构造成功率 `6/8 → 7/8`；边际覆盖先验使覆盖率从 `0.5822` 升至 `0.6533`；局部闭合接受数 `se3_slsqp (1,722) ≈ tiered (1,723) >> torsion (1,374)`。 | 锁定 RFD4 `k=16` 8-mer 主库、双向 PUCT + 边际覆盖先验、`se3_slsqp` 闭合与 15 模型固定分母 AF3 协议。 |
| **3. 去树内 Q 值与反式预筛** | 11-29 至 12-01 | Stage-1 12 靶 `50K` 预算下，关闭树内 `Q` 值令 `Hit@100` 升 `+10.50 pp`（`32.25% → 42.75%`）；刚体反式预筛使命中簇由 `31` 增至 `58`（`+87.1%`, `p=0.0039`）；开启 `oxygen_torsion` 使命中簇跌至 `51`。 | 锁定 `use_value_in_selection=False`、`trans_seam_screen=True`、`0.70` 主链碰撞底线；关闭 `oxygen_torsion`。 |
| **4. V2 零误差重构与单变量消融** | 12-01 至 12-02 | 12 靶 `10K` 预算单变量消融：`maximal_valid_roots` 压缩根池 `95.8%` 且主簇 `+16.2%`；完整 `≥1–4 0.70` 碰撞将漏网违规 `215 → 0`；`accept_raw_valid=False` 使 CPU 增 `1.37×` 且主簇降 `22`；`displacement_weight=0` 使贴边原子增 `5.9×`；`torsion` 闭合主簇暴跌 `22%–44%`；`K=8` 并行分片墙钟加速 `6.08×` 且三长度桶主簇最高。 | 锁定 `10K` 预算 `K=8` 分片、`full_0p70_vdw`、`maximal_valid_roots`、`accept_raw_valid=True`、`E_disp=1.0`、`se3_slsqp/W2` 与 `pool.npz` 差分存储。 |
| **5. 正交解耦、三独立种子与去冗余** | 12-02 至 12-04 | 累计 `168 × 10K` 搜索与 `12,307` 对 AF3：纯骨架 `S_BB_soft = S_BB − 0.20·G` 消除旧排序顶部倒挂（`+11.66 pp → -1.13 pp`）；紧尺度 `07_06` 在三独立种子取得 $H_{\text{nw}}=444.33 \pm 9.61$（3/3 胜基线 `406.33`）；放宽距离尺度令 `d_CN` 贴墙率从 `2.54%` 飙至 `48.29%`；移除旧离散侧链修复（`sequence_only`）在 `990/990` Top-100 上 `0` 差异且下游 CPU 加速 `7.42×`。 | 锁定紧归一化尺度、`S_BB_soft`、`whole_source`、`hierarchical`、`r_bb=1.5 Å`、`sequence_only`；淘汰旧 `tmol` 弛豫排序与离散侧链修复。 |
| **6. Stage-2 11 靶留出盲测** | 12-04 | `20261203_v3_stage2_blind_11targets`（`20261203_run1`）零调参 `10K` 取得全板 `31.82% Hit@100 / 23.09% High@100`；`L6–14` 9 靶达成 `9/9` 靶命中（`38.78% Hit / 28.22% High`）；`L18–19` 两靶仅 `1/200`。 | 正式打标 `v3.2-stage1-frozen`，确立长肽突破为主攻方向。 |

---

## 二、V3.2 后关键方法推进与脱耦评价体系建立（2026-12-04 至 2026-12-11）

| 实验 ID / 运行出处 | 引擎版本 | 核心问题与验证规模 | 关键实证结论与裁决 |
| :--- | :--- | :--- | :--- |
| `20261204_stitching_vs_direct_at_equal_budget`（`20261205_equal_budget_eval`） | `v3.2-stage1-frozen` | 23 靶等预算 `100H` Direct 补采与簇流失漏斗 | 确立 `cap10_self` 选样策略，建成 9 靶等预算 `Direct 100H` 对照底座。 |
| `20261205_hotspot_expansion_for_long_peptides`（`20261205_run1`） | `v3.2-stage1-frozen` | 长肽 8 Å 外圈扩热点（`H8 = H5 ∪ Outer_5_8`）先导 | 显式扩展外圈热点令候选池大幅放量（`3plu: 0 → 87`、`2cny: 217 → 855`），沉淀 `recovered_outer_8mer` 底座。 |
| `20261208_af3_validation_across_peptide_lengths`（`20261208_stitch_l6_19_rep14`） | `v3.2` / `v3.3` | 6–19 aa 跨长度池建设与 14 靶 21 任务初步验证 | 建成 **55 靶 / 44 家族**干净线性 8-mer 来源池（零旧裁切穿模，14 靶满 `H8`）及 14 靶固定开发面板 `DEV14`。 |
| `20261209_direct_prescreen_and_overlap_priority`（`20261209_checkpoint1_cpu` / `checkpoint2_af3_strict`） | `feat/direct-prescreen` | 直接接缝刚体预筛 + 严格重叠优先（14 靶 21 任务配对 AF3） | 短肽 6 靶命中 `261 → 268`、AF3 簇 `36 → 41`；长肽纯重叠 AF3 命中率 **`74.9%`**（`134/179`），低应变直连 `51.1%`，高应变 `Jz > 15` 仅 **`12.6%`**；揭示旧打分函数下高应变直连挤占低应变名额。 |
| `20261210_strain_tier_scoring_and_overlap_relaxation`（`20261210_checkpoint2_af3`） | `main@653849a`（`v3.4-strain-tier-ready`） | 应变分层 `15/30` 分配与 `0.40→0.70 Å` 重叠阈值放宽（7,363 条 AF3） | 应变分层 `15/30` 在全部 `8/8` 拼接池一致提升 AF3 命中（`L12–19` `+25` 至 `+72` 条）并合入 `main`；全受体重叠阈值维持默认 **`0.40 Å`**（放宽在扣除 `4uqy` 后 7 长靶无净增益且压缩短肽）；刚性核心被 AF3 侧链重排挽救的高质量占比 `92%–94%`。 |
| `20261210_typed_dp_navigation_and_trimmed_roots`（`20261210_b1_cpu` / `b2_v2_cpu` / `checkpoint1_af3`） | `8c8d8a6` (B1) / `f65d6d4` (B2-v2) | 分型最小直连数 DP 软导航（B1）与修剪根（B2） | 保留 **B1** 作为搜索基座；**B2-v2** 否决进入生产默认并维持 `off`。 |
| `20261211_decoupled_backbone_evaluation_and_calibration`（阶段 1–4B，`archive/fragment-stitch-v3-1211-20261212` / `da0a817`） | `ad4a242` → `75b7bcc` → `da0a817` | 脱耦纯物理骨架标定、局部共价精修、5 种子达标与多设计器验证 | **阶段 1**：`W_v3_wide_ncac124` 在 `496` 独立 PepBDB 家族整链通过 `95.4%`、`full_070` `100%`、`Interface_OK` TPR `190/196 (96.9%)`。**阶段 2A–2C**：锁定 `A+guard` 纯物理局部精修（`CorePose 185→431`，零 `Interface_OK` 破坏）与 `B1 + v2_rigid_body`，5 独立确认种子 `20/21` 任务达标覆盖全 `14/14` 长度（`L6–19`）。**阶段 3**：全 14 靶对齐 `Direct 100H`；`10K→50K` 外窗簇 `1.81×`、`LONG13 2.14×`；`2N` 跨半库产出 `55.6 ± 3.4` 严格新颖簇。**阶段 4A–4B**：证实 `full_070` 边界门控有效性（14 对临界对照 `0/14 Hit_60`）；否定 `L6–9 balanced_roots_v1`（AF3 `2/12` 低于基线 `5/12`）；全 14 靶 5 种子 `Top-3` 下 `ProteinMPNN` 命中由盲抽 `26.2%/16.7%` 升至 `54.8%/47.6%`，84 骨架配对 `Hybrid 5+5` (`62/84`) > `RFD4-IF` (`60/84`) > `ProteinMPNN` (`55/84`) > `LigandMPNN` (`49/84`)。 |

---

## 三、精简引擎 `v1 → v5` 重构、28 靶泛化与搜索诊断（2026-12-12 至 2026-12-14）

> 当前活跃实验位于 [experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/](../experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/README.md)，引擎分支 `refactor/streamlined-pipeline`（提交 `004cc2f` 定版 `v5`，`c25ccb4` 新增零侵入只读搜索观察器 `observer` 与 17 项 8 节点穷举单测）。

### 3.1 单变量演进与全 28 靶（`DEV14 + 盲测 NEW14`）上游实证（P0 统一回放口径，3 种子 `[42,101,102]` × 10K）

| 里程碑（引擎提交） | 核心改动 | 关键实测结论 |
| :--- | :--- | :--- |
| **`v1 → v3`**（`8ef0258` → `305a43d`） | 精简六阶段统一架构 + 最小访问根轮转 + 双端保守可达性 DP + 固定坐标序 2.5 Å 聚类 + 精修外置 | `DEV14` 核心簇从 `123.0` 恢复至 `323.7`（超过 `1211` `319.3`），暴露长链碎步（`6.37` 步）与 `rigid_core → full_070` 流失问题。 |
| **`v4` P0–P2 + `all_heavy` 对照**（`7628c5e`） | 互斥评估记账 + 完成/生长交替大步分层 + 重叠保守界 + 双球交集解析投影闭合 + 单变量 `early_receptor_view: rigid_core → all_heavy` | `DEV14` 统一核心簇升至 **`557.3 ± 2.5`**（`+74.5%` vs `1211`）；`all_heavy` 相对 `rigid_core` 在静态晶体 `full_070` 下达 `25W/5T/12L`（核心 `+42.3`、精修碰撞淘汰 `107.3 → 0`、CPU `-9.9%`）。保留 `physics.early_receptor_view` 为活跃研究开关（`rigid_core` 多准入 `+3,622` 片段与 `+60.3` 刚性核心簇，留待后续检验 AF3 诱导契合价值）。 |
| **`v5-P1/P2/P3`**（`5405d2c` / `004cc2f`） | **P1** 分块向量化比特等价提速（`5i7z` 墙钟 `6.40×`、总 CPU `2.40×`）；**P2** 分片内源姿态 2.5 Å 簇轮转开根；**P3** `direct` 族四轴方向先验 $\log(1+r^2)$（14/14 靶降拒，直连二级结构保真率 `36.20% → 43.01%`） | **全 28 靶统一 P0 回放（`1211 → v5`）**：独立核心簇 **`746.3 → 1,561.3 (2.09×)`**（`DEV14 2.15×`, `NEW14 盲测 2.00×`, `L11–15 2.82×`, `L16–20 3.31×`, 84 运行配对 `75W/4T/5L`）；`P-SEA H/E` 核心簇 **`281.0 → 569.3 (2.03×)`**（`DEV14 98.7→258.3`, `NEW14 182.3→311.0`）；`DEV14` 互作广度 `RecC5 = 428.3 vs Direct 256 (+67.3%)`、严格新颖簇 `566.3/种子`。 |

### 3.2 28 靶下游选样、`P1-A / P1-B / Step 0A` 诊断与统一评测口径定案

1. **零参数选样与 `RFD4-IF (p@10)` 28 靶历史终验**（`20261213_all28_rfd4if_p10_final`）：
   - 规则 1（簇内优先 `src_disp ≤ 0.50 Å` 距质心最近成员）在全 28 靶相对旧质心获 `+3 Hit_60`（`3W/25T/0L`，但 `L11–15` 11 次替换为 `+0`）；规则 2（按 `n_distinct_sources` 排序）在盲测 `NEW14` 回退 `-3`（`0W/11T/3L`），已正式否决。
   - `Top-3` 下 `v5 (old_rank_new_rep)` 取得 `ALL28 32/84 Hit_60`（达标靶 `18/28` vs `1211` `16/28`，`L6–10 10/10`、`L16–20 3/7 vs 1/7`）。
2. **`P1-A` 中段（`L11–15` 11 靶）选样漏斗**（`20261213_p1a_mid_length_selection_audit`）：
   - 全部 `1211` 胜出代表在 `v5` 池内匹配为 `pool_core 31/31 (13/13 Hit_60)` → 准入层 `31/31 (13/13)` → `Top-3` 骤降至 `14/31 (6/13)` → **`Top-10` 恢复至 `24/31 (12/13，NEW14 7/7 = 100%)`** → `Top-20 28/31 (13/13)`。证明几何损失集中在 `Top-3` 截断。
3. **`P1-B` 与 `Step 0A` 长段（`L16–20` 7 靶）搜索损耗**（`20261213_p1b_long_search_audit`、`20261213_step0_direct_3bucket_audit`）：
   - `70,000` 次评估中 `56/56` 分片全部预算截尾，`83.5%`（`5,005/5,992`）活跃根在截尾前零终态；`overlap` 仅拒 `0.71%`，`direct` 占 `84.6%` 预算并贡献 `99.84%` 拒绝（`81.5%` 拒绝率）与 `81.5%` 长段终态。
   - `Step 0A` 10 靶 `10/10` 比特一致三桶回放证实：`L16–20` 计费 `direct` 中 **`92.9%`（`55,034/59,222`）落在 `B3_neither_turn_new_overlap`**（两轮均无新重叠），`B1` 同轮仅 `4.3%`、`B2` 跨轮仅 `2.8%`，排除了“仅改动作轮次优先级即可解决长段拒绝”的假设。
4. **统一下游主线口径锁定（2026-12-13）**：
   - 正式停用主线中的 `RFD4-IF` 与 `LigandMPNN`（`L11–20 RFD4-IF` 全簇实验在完成 Stage 1 `l16_20` 143 簇后于 Stage 2 暂停）。
   - 主线统一下游锁定为 **`ProteinMPNN`（`proteinmpnn_v_48_020.pt`, `T=0.1`, `omit_AA=C`, `10` 条, `seed=42`）+ 拼接原生 `Raw`（`1` 条）+ `15` 模型 AF3**，用于全 28 靶 `2,273` 核心簇的 Phase 0 全簇基线沉淀（正在旧仓运行中，完成后交接至本仓）。

---

## 四、已结案与暂停历史实验速查台账（原旧仓 `INDEX.md §2.3` 全部 10 项）

以下 10 项历史实验经全仓软链与代码引用审计确认零现役主线依赖，核心正/负结论与原始运行出处完整封存于本表：

| 实验目录 ID | 状态 | 研究问题与适用范围 | 核心证据与结论 | 原始运行目录与版本出处 |
| :--- | :---: | :--- | :--- | :--- |
| `20261205_search_rules_and_candidate_yield` | `locked` | 搜索动作（扩窗/双端会合/0.75 硬球/氧扭转）与内层 PUCT 静态 Q 值回传受控消融 | 全部验证为负结论，维持默认关闭。 | `20261205_search_action_ablations/` · `20261205_puct_value_ablation/`（`v3.2`） |
| `20261205_partial_diffusion_vs_original_backbones` | `locked` | RFD4 局部扩散精修对长肽拼接骨架的挽救效果 | 命中 `3 → 3` 零挽救，淘汰局部扩散后精修。 | `20261205_run1/`（`v3.2`；AF3 池隔离于 `shared/af3_sources/`） |
| `20261205_stitching_with_boltzgen_fragments` | `locked` | 3 个预选靶验证 V3 冻结拼接承接 BoltzGen 片段的跨生成器迁移 | 流程可无改动迁移并产出有效 AF3 命中，验证上游生成器解耦可行性。 | `20261205_run1/`（`v3.2`；AF3 池隔离于 `shared/af3_sources/`） |
| `20261205_sampling_budget_and_method_mix` | `locked` | 50/100/200 槽采样缩放与 50+50 混合互补（补齐 42 条 AF3） | 证实拼接与 Direct 50+50 混合在终态空间净增 `+6` 终态簇。 | `20261205_budget_scaling/` · `20261205_hybrid_50plus50_completion/` · `20261205_budget_baseline_audit/`（`v3.2`） |
| `20261205_leave_one_target_out_ranking` | `locked` | 23 靶按靶标家族留一的零样本排序核查 | 三特征替换令核心 19 靶 `P@20` 下降 `-14.21 pp`，维持首轮 `S_BB_soft`；其 `references/rama8000-*.data`（`3.55 MB`）已由 `engine/src/fragment_stitch_v3/rama_ref2015.npz` 替代。 | `20261205_run1/`（`v3.2`） |
| `20261205_feedback_vs_static_parent_selection` | `locked` | 5 靶 `2×15` 配对反馈选样先导与回顾性探针窗边界诊断 | 预先锁定停扩并揭示 `p_G` 主导 13/16 窗外新簇，锁稿 18 靶反馈 Protocol v1。 | `20261205_paired_feedback_pilot/` · `20261207_retrospective_probe_selection/`（`v3.2`） |
| `20261208_score_layer_rama_filter` | `locked` | Score 层 Rosetta `REF2015_fd` Rama 硬排除 + 拼接阶段 `Union19` 软引导单变量对照 | Score 层硬排除使设计态异常 `196 → 0`、满槽 11 靶 Hit 持平 `416 → 416`、`<60°` 保真 Hit `+7`（已合入 `v3.3`）；拼接阶段 `Union19` 在 `0.50 Å` 球内救回 `0/145` 正 $\phi$ 孤岛，封账停用。 | `20261208_run1/` · `20261209_stitch_rama_guidance/`（`v3.3` / `a322c96`） |
| `20261210_upstream_seam_accounting_and_loss_audit` | `locked` | 上游重构阶段 A：新键真实 $J_z$、重复动作双标与首次丢失点只读审计（全 14 靶 21 任务） | 量化 `overlap`/`direct` 动作标签混淆与走廊重复，直接支撑 B1 与后续 `v1→v5` 重构。 | `20261210_run1/STAGE_A_REPORT.md`（`575b466`） |
| `20261205_bridging_gaps_between_fragments` | `paused` | FragPDB 片段间固定端点短桥原型可行性 | 完成候选检查点与 30/30 自重插阳控；线性主线暂停引入外部片段库，保留至后续环肽或短桥需求。 | `20261205_run1/`（`v3.2`） |
| `20261205_stitching_on_held_out_targets` | `paused` | 历史 44 靶独立 CPU 拼接与单靶 Direct 记录 | 干净线性子集已并入 `20261208` 55 靶池，未执行完整 AF3 终表。 | `20261205_run1/`（`v3.2`） |
