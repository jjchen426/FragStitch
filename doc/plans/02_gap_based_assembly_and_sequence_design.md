# Plan 02：骨架组装审计、四臂对称序列精修与目标骨架归因

> **对应模块**：模块二「骨架组装与骨架预筛」（含层级 1A 对称序列精修环节）  
> **本步核心定位（2026-12-07 修订）**：保持冻结 V3 核心拼接器与严格 `full_070` 审计零改动，**线性主线暂停引入 `FragPDB` 外部片段库**；对齐代码级 `full_070` 原子集与冻结重叠规则，锁定 `LigandMPNN / protein_mpnn` 精修规范、**四单元对称对照**及三类目标骨架归因口径。  
> **状态（2026-12-11 校准）**：**已完成/冻结部分**：`FragPDB` 阶段 D1 候选检查点与 30/30 自重插阳控已完成归档，线性主线暂停外部短桥；`full_070` 原子集与三类归因边界沿用。**现行替代口径**：文中 2026-12-07 版“每骨架 2,000 采样精修”适用历史 `Raw` 检查点时期；现行序列可设计性评估已统一收口至 [20261211 总控](../../../../method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/README.md) 阶段 4（每盲选簇代表固定 10 条 ProteinMPNN + 1 条 `Raw`，并等预算横向对比 LigandMPNN / RFD4 IF）。

---

## 一、冻结 V3 核心实证口径与历史止损边界

1. **冻结 V3 核心实现（`v3.2-stage1-frozen` `37707d8`，`presets/linear_production_v3.json`）**：
   - 执行**完整片段滑窗重叠 ＋ `SE(3)-SLSQP` 局部接缝微调（`closure_window=2`）＋ 内层 PUCT 宽探索（`use_value_in_selection=False`）＋ 严格 `full_070` 碰撞审计**，在全部试验中保持零改动。
   - **真实重叠规则与长肽长度衰减边界**：冻结 V3 在**重叠匹配分支**默认允许 `min_overlap_residues = 1`（[proposals.py](../../../../method_development/rfdscreening/fragment_stitch/engine/src/fragment_stitch_v3/stitch/linear/proposals.py#L23) 中从最大共享重叠向 `min_overlap` 搜索），代码另含零共享残基的直接成键提案（[proposals.py](../../../../method_development/rfdscreening/fragment_stitch/engine/src/fragment_stitch_v3/stitch/linear/proposals.py#L219)），并不硬性要求 5 残基重叠（此前“$8+8-5=11$”仅属高重叠几何示意，不能确立普适的 11/12 绝对分界）。实际导致 `L12–20` 产出衰减的原因，是固定 `8-mer` 片段在更长目标链上需要多段级联（如高重叠或跨亚口袋情形下 `L18–20` 常需 3–5 段以上衔接），一旦内–外圈之间缺少方向相容、无碰撞的过渡片段，整链可达路径便迅速衰减。
2. **严格 `full_070` 审计与下游侧链/全原子审计分工（代码对齐）**：
   - **骨架阶段 `full_070`（[pool.py](../../../../method_development/rfdscreening/fragment_stitch/engine/src/fragment_stitch_v3/stitch/pool.py#L251-L259)、[geometry.py](../../../../method_development/rfdscreening/fragment_stitch/engine/src/fragment_stitch_v3/stitch/geometry.py#L65-L155)）**：核验肽链四原子主链（`N / CA / C / O`，半径 `BACKBONE_VDW_RADII`）的两类非键对——① **肽主链内部**（线性 `dual_audit` 传入线性骨架边，排除共价图距离 1 与 2 的原子对；含声明交联边的排除仅适用于显式传入交联边的通用函数）；② **肽主链对受体全部重原子**（`receptor_radii`），均须满足排斥阈值 `0.70 × (r_a + r_b)` 违规为 `0`（输出为 `full_070_clash_free` 标志），与键长/键角/二面角几何标志 `v1_valid` 分别输出并均须通过。
   - **序列解析与全原子阶段**：`raw_resolved_constrained` 阶段独立检查侧链硬碰撞（`clash_cutoff_A=1.8, vdw_overlap_cutoff_A=1.0`）；完整含侧链复合物的全原子碰撞与构象稳定性由下游结构预测、能量评估与 MD 复核承担。
3. **历史止损记录**：刚体局部扩窗 `closure_window=3`、双端会合 `enable_meet=True`、硬球 `0.75 Å`、放开 `oxygen_torsion` 均已淘汰（[REPORT.md](../../../../runs/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/20261205_search_action_ablations/REPORT.md)）；`RFD4 partial diffusion`（`f=0.30`）在 4 个 `L12–15` 靶上 `3→3` 零挽救（[plan03_summary.json](../../../../runs/rfdscreening/fragment_stitch/experiments/20261205_partial_diffusion_vs_original_backbones/20261205_run1/plan03_summary.json)）；无筛选全链默认 MPNN 替换 `Raw` 在 2,106 对中无净收益（`Raw 18.82% > MPNN 17.66%`，因此新的筛选式精修须经受控检验，不预设为必经步骤）。
4. **`FragPDB` 阶段 D1 归档与暂停决定**：资产留存于 [CHECKPOINT1_REPORT.md](../../../../runs/rfdscreening/fragment_stitch/experiments/20261205_bridging_gaps_between_fragments/20261205_run1/CHECKPOINT1_REPORT.md)（`13/13` 单测、`30/30` 自重插阳控通过，5/6 靶得到 `222–1,903` 条中间链，并定位了 D1 硬禁裁/关微调致 `6h7b 33→0` 回归的规则缺陷）。为避免外部片段库混入归因变量，线性主线暂缓 `FragPDB`，仅在扩热点路径可达性受限或下游环肽（[Plan 07](07_app_cyclic_induced_proximity.md)）确需短桥闭环时再作为专用算子恢复并独立验证。

---

## 二、骨架预筛与设计态去重（模块二末端）

- **零放宽几何门禁**：全部送入序列与排序阶段的候选须满足 `full_070` 违规为 `0` 及成键几何通过。
- **设计态分簇与溯源保全**：在统一受体坐标系下按主链 `N/CA/C/O RMSD < 2.5 Å`（或设计态接触模式）划分**送验前设计态簇**，并完整保留每条候选各自的 `Raw` 序列、父片段来源与真实装配路径记录，明确区隔于揭晓后的预测终态档案。

---

## 三、层级 1A 序列精修规格、四单元对称对照与目标骨架归因

### 3.1 工具、版本、参数与配额守恒定义
- **协同生成上游（层级 0）**：默认直通上游自带 `Raw` 序列建档，直接检验骨架与原序列的一步自洽。
- **进入层级 1A 序列精修时（纯骨架上游，或针对多簇代表做单轮序列深化）**：
  - **固定工具与权重**：沿用本机 `LigandMPNN` 仓库中的 `protein_mpnn`（`ligandmpnn` 环境，权重 **`proteinmpnn_v_48_020.pt`**，即噪声模型 `020` / 简称权重 `20`），固定受体链 A，仅设计多肽链 B（默认是否禁用 Cys 由试验配置事前锁定并对称施于各臂）；
  - **拟用采样与截留规则**：1A 拟采用每条目标骨架采样 **`2,000` 条序列**、采样温度 **`0.1`**，按本机 LigandMPNN 实现（`run-no-pdb.py`）输出的 **`overall_confidence`**（设计掩码残基上的 $\exp(-\text{平均负对数概率})$）降序排列；**先执行唯一序列去重并报告唯一序列数**（防范低温采样反复选中同族近重复），再按每父簇配额 $m_i$ 取 Top-$m_i$ 送验，并严格满足**首轮验证调用数 ＋ 各父簇实际精修复评调用数 $\le$ 共享总预算 $K$**。

### 3.2 强制四单元对称对照（防精修收益混入拼接收益）
只要启用层级 1A 序列精修，任何“纯拼接 vs Direct”的比较均须同时给出四个可读单元：
1. **拼接 Raw**（层级 0 纯拼接）；
2. **Direct Raw**（同预算直接生成整肽）；
3. **拼接 ＋ 1A**（在拼接多簇代表上施加上述固定精修）；
4. **Direct ＋ 1A**（在 Direct 多簇代表上施加**完全对称**的精修：相同父簇选择规则、可设计位点政策、每骨架 `2,000` 采样、唯一序列去重、每簇配额 $m_i$、共享总预算 $K$ 与环外复核抽样）。

归因分析同时报告**两来源各自精修前后差值**（`拼接+1A − 拼接 Raw`、`Direct+1A − Direct Raw`）及其**差中差**；若两来源精修后增幅相近，该增益明确归为**通用序列精修收益**；仅当差中差为正或 `拼接 Raw` 本身存在独立/互补优势时，才归功于片段重组。

### 3.3 严格按送验前目标骨架划定的四类归因与 `419/637` 分账口径
设送验前指定的目标骨架为 $X$、送验序列为 $s$、无模板结构预测主模型终态为 $Y$：

| 观测结果 | 严格归属与记账规则 |
|---|---|
| **Raw 序列的 $Y$ 在受体对齐后恢复目标骨架 $X$（`<2.5 Å`）且满足置信度门槛** | 计为**Raw 一步计算自洽命中（`Hit` / `High`）**，归功于产生 $X$ 的路线（片段拼接或 Direct） |
| **经 1A 新序列精修后的 $Y$ 恢复原目标骨架 $X$（`<2.5 Å`）且满足置信度门槛** | 单列为**“精修后恢复 $X$”**，与 Raw 一步自洽命中分列记账并扣减共享总预算 $K$ |
| **$Y$ 偏离 $X$（`≥2.5 Å`）、高置信且留在目标结合口袋内**（预测接触 `≥50%` 位于声明表位） | 计为**口袋内高置信替代候选**并单独保留（原目标骨架 $X$ 恢复计失败，不混入一步自洽 `Hit`）。如 `Plan 04` 全池记录为探针 `419` / 正式 `637` 条设计链（其中严格 `backbone_refold_in_site` 为 **`408 / 617`**），汇报时强制**分别列示设计链数、唯一分子数与终态簇数**，防止同一 AF3 输入因匹配多条设计骨架重复记功 |
| **以 AF3 替代姿势 $Y$ 为新目标骨架执行序列精修并复验恢复 $Y$** | 单列为**“AF3 提议骨架上的衍生设计”**，不计入片段拼接本身的一步恢复成绩；且须在对照实验中给 Direct 臂的口袋内替代候选完全相同的衍生精修机会 |
| **$Y$ 偏离口袋或低置信** | 计为未命中，不进入筛出候选集 |
