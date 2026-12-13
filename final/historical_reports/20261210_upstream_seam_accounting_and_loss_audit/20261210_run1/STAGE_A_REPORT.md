# 阶段 A 只读审计报告：全 14 靶 / 21 任务上游接缝口径、重复动作与首次丢失点实证

- **实验 ID**：`20261210_upstream_seam_accounting_and_loss_audit`（运行 `20261210_run1`）
- **引擎分支与基线**：`feat/upstream-graph-corridor-refactor`（基于 `main@653849a` / `v3.4-strain-tier-ready`，仅新增只读旁路模块 `stitch/diagnostics.py` 与极薄默认关闭观察者钩子 `search(..., observer=None)`）
- **覆盖面板**：完整固定线性开发池 **14 靶 / 21 任务（L6–19）**：
  - 短肽（L6–11，6 靶 6 任务）：`5gu4_h5 (L6)`、`5i7z_h5 (L7)`、`2xcb_h5 (L8)`、`3obq_h5 (L9)`、`4m5s_h5 (L10)`、`1rxz_h5 (L11)`
  - 长难肽（L12–19，8 靶 15 任务）：`2cch_h5 (L12)`、`4uqy_h5/h8 (L13)`、`5ei3_h5/h8 (L14)`、`2vzg_h5/h8 (L15)`、`4iga_h5/h8 (L16)`、`6dei_h5/h8 (L17)`、`3plu_h5/h8 (L18)`、`2cny_h5/h8 (L19)`
- **产出表**：
  - [table_a1_full21.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_full21.csv) · [table_a1_meta.json](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_meta.json) · [part2_a1_a4_meta.json](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/part2_a1_a4_meta.json)
  - [table_a2_a3b_full21.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a2_a3b_full21.csv)
  - [table_a3a_full21.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a3a_full21.csv)
  - [table_a4_full21.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a4_full21.csv)

---

## 一、L1 数学与无侵入不变量核验（全部通过）

1. **回归单测**：`pytest --ignore=tests/test_evaluate.py` 通过 **92 passed, 3 skipped, 210 subtests**（补全归档 V1/V2 源码后 95 passed, 0 skipped）。
2. **A1 物理新键口径一致性**：固定 14 靶 / 21 任务口径共 **153,526 条**历史候选池状态（`table_a1_full21.csv` 另含 `5fml_h5/h8` 249 条，合计 153,775 条），两种分母下均满足 `unmatched_new_bonds = 0`、`direct_seam_strain` 逐位比对偏差 `0`。
3. **A3a 保守分型 DP 下界定理自证**：在全部 **21 任务 × 3 臂共 100,777 条**真实历史候选上：
   - 无位移容差的纯源坐标图（`0.40 Å` / `0.60 Å`）因前步 SLSQP 移动原子出现 `163 + 206 + 161 = 530` 条违例；
   - 按三角不等式加来源位移上限容差 `overlap_limit + effective_cap`（`0.90 Å` / `1.10 Å`）后，违例数降至严格 **`0 / 100,777`（0.000%）**，零反例。
4. **A2 观察者无侵入与环境口径核查**：同一环境下（`chembio` `scipy 1.15.2` 或 `foundry` `scipy 1.18.0`），`observer=None` 与 `observer=SearchDiagnosticObserver()` 的搜索评估轨迹完全一致（如 `2cch_h5` shard 0 均为 `hits=9, ref=1080, fam_ev={root:75, ov:292, dir:883}`）；同时发现 `chembio`（SciPy 1.15.2 Fortran SLSQP）与归档实验所用的 `foundry`（SciPy 1.18.0 新 C SLSQP）在边界裁剪迭代上存在微小数值差异（`9 vs 10`）。**后续全部 B/C/D 受控对照的 Control 与 Treatment 须严格在同一 `chembio` 环境下配对运行**。

---

## 二、四张核心审计表定量结论

### 表 A1：物理新键真实 $J_z$ vs 动作标签混淆及 AF3 命中验证

| 臂（覆盖任务） | 总状态数 | 纯重叠数 `ov_only` | `ov_only` 中 `max_overlap_jz > 15` 占比 | `>30` 数量 | 含直连 `has_dir` | 混合路径中 `ov_jz > dir_jz` | `dir≤15` 但 `ov>15` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `control_v32` (20) | 40,300 | 17,384 | **26.9%** (4,678) | 2,236 | 22,916 | 1,281 | 454 |
| `arm3a` (21) | 42,274 | 33,372 | **27.9%** (9,298) | 4,379 | 8,902 | 1,276 | 363 |
| `ov0p40_full` (17) | 16,622 | 10,440 | **32.7%** (3,416) | 1,590 | 6,182 | 1,135 | 289 |
| `ov0p50_full` (16) | 17,715 | 12,323 | **30.1%** (3,713) | 1,701 | 5,392 | 989 | 228 |
| `ov0p60_full` (17) | 18,203 | 13,777 | **29.6%** (4,076) | 1,670 | 4,426 | 639 | 184 |
| `ov0p70_full` (17) | 18,412 | 14,696 | **29.3%** (4,299) | 1,781 | 3,716 | 433 | 111 |

- **AF3 真实命中率按纯重叠真实 `max_overlap_jz` 分层（合并 `ov0p40..0p70_full` 全部 4 组 `tier` 候选）**：
  - 全量 4 组：`≤5` **61.8%**（581/940）、`5–15` **66.4%**（423/637）、`15–30` **61.4%**（151/246）、**`>30` 67.8%（162/239）**；
  - 困难长肽 `L12–19` 剔除 `2cny`：`≤5` **82.8%**（332/401）、`5–15` **67.3%**（109/162）、`15–30` **68.8%**（55/80）、**`>30` 73.0%（73/100）**。
- **第一性原理结论**：已评估纯重叠候选在 `max_overlap_jz > 30` 时仍保持 67.8%（162/239，长难靶去 `2cny` 73.0%）的高 AF3 命中率，足以直接否定对重叠新键套用 `direct > 30` 降级规则；重叠区连续局部折叠使 AF3 更易松弛离散端切微阶跃保留为机理假说（须注意生产允许单残基重叠）。**严禁在打分分层中将 `max_overlap_jz > 30` 视同 `direct > 30` 降级。**

### 表 A2 + A3b：同物理后继双标浪费、目录走廊集中度与根漏斗（全 14 靶 / 21 任务 × 2 臂 = 42 组，336/336 单分片回放）

| 臂 / 分组 | 中位双标冗余占比（池加权） | 中位 Top-1 / Top-5 走廊占目录行数 | $D_{\min}(0.40)=0$ 根已评估 / 入目录 | $D_{\min}(0.90)=0$ 根已评估 / 入目录 | 总评估 `ov / dir` | `unassessed` 失败（96%+ 为位移超限） |
|---|---:|---:|---:|---:|---:|---:|
| `control_v32` / 全 21 任务 | 10.1% (**52.0%**) | 42.1% / **87.0%** | 3,883 / 19,992 (19.4%) | 5,053 / 24,643 (20.5%) | 61,587 / 134,250 | 83,803 |
| `control_v32` / 短肽 L6–11 (6) | **48.9%** (59.5%) | **83.5% / 99.9%** | 3,503 / 13,555 (25.8%) | 4,154 / 15,301 (27.1%) | 24,904 / 30,513 | 7,723 |
| `control_v32` / 长肽去 `2cny` (13) | 3.8% (5.1%) | 33.1% / **73.0%** | **49 / 334 (14.7%)** | **447 / 1,801 (24.8%)** | 24,007 / 97,229 | **72,749** |
| `arm3a` / 全 21 任务 | 14.7% (**55.4%**) | **58.4% / 95.9%** | 3,896 / 19,992 (19.5%) | 5,121 / 24,643 (20.8%) | 91,057 / 104,534 | 61,720 |
| `arm3a` / 短肽 L6–11 (6) | **50.9%** (62.8%) | **86.8% / 99.9%** | 3,483 / 13,555 (25.7%) | 4,180 / 15,301 (27.3%) | 42,865 / 12,514 | 5,342 |
| `arm3a` / 长肽去 `2cny` (13) | 8.7% (9.7%) | **54.4% / 93.7%** | **63 / 334 (18.9%)** | **460 / 1,801 (25.5%)** | 33,756 / 87,270 | **54,007** |

- 在长肽剔除 `2cny` 的 13 项任务中，即便只看现行 `maximal_valid_roots` 下已存在的 334 条 $D_{\min}(0.40)=0$ 根，也有 **81.1%–85.3%** 在 10,000 次评估内从未获得任何一次评估（`2cch_h5` 0/1、`5ei3_h8 arm3a` 0/8、`2vzg_h8` 0/2、`6dei_h8` 0/3、`6dei_h5 arm3a` 0/1）；按每个前缀目录取前 5 走廊再按目录行数加权汇总，Top-5 走廊占据了 **73%–99.9%** 的动作行；`control_v32` 的 72,749 次 `unassessed` 中 **70,869 次**死于 `source_displacement_cap`（`arm3a` 为 54,007 次中的 **52,770 次**）。

### 表 A3a：长肽 15 项任务的 `maximal_valid_roots` 表达锁死诊断（全 14 靶三大物理区态）

说明：`all_d0_src` 统计在松弛图上**至少存在一条合法子区间根具备零直连全长游走**的源片段数（实际装配仍须经 owner 去重、闭合与碰撞核验）。全 15 项长肽任务（L12–19）严格分化为三类区态：
1. **端区已充裕（2 项）**：`2cny_h5/h8`（`maximal` 已有 2,166 / 3,937 条 `0.40 Å` 纯重叠源）。
2. **`maximal_valid_roots` 端基外摆显著压缩纯重叠源（8 项长肽 + 2 项中短肽 `4m5s_h5` / `1rxz_h5`）**：
   - 其中 **6 项难靶的极大根仅剩 1–8 源**：`2cch_h5`（**1 → 805，805×**）、`6dei_h5`（**1 → 264，264×**）、`2vzg_h8`（**2 → 537，268×**）、`6dei_h8`（**3 → 335，112×**）、`5ei3_h5`（**6 → 1,211，202×**）、`5ei3_h8`（**8 → 1,651，206×**）；另 2 项为 `4uqy_h8`（**162 → 1,033，6.4×**）与 `4uqy_h5`（**151 → 289，1.9×**）；
   - 即使在 `0.90 Å` 保守容差下，`maximal` 相对全子区间仍损失 **3.6×–38.6×**（如 `2cch_h5` 33 → 1,273、`2vzg_h8` 60 → 2,233、`6dei_h8` 172 → 2,081）。
3. **源库客观无 `0.40 Å` 纯重叠通路（5 项超难任务）**：`2vzg_h5`、`4iga_h5/h8`、`3plu_h5/h8` 在开放全部子区间后 `all_d0_src_040` 依然严格为 **0**，须分别跟踪两类路径：① `0.40 Å` 下一次直连可达（$D_{\min}(0.40)\le 1$：971–2,210 源）；② 仅在加来源球容差 `0.90 Å` 后零直连可达（484–1,650 源）。

### 表 A4：`save_pool` 空 `State.parents` 与 `choose_representatives` 早删审计（全 41 非空组）

- **`save_pool` 空 `State.parents`**：100% 代表的绝对 `G_i` 下降，但因全体候选同步扣除自身亲本，`sbb_soft_score` 排序几乎不变（`control_v32` Spearman 中位 **0.9969**、Top-100 重叠中位 **1.00**；`arm3a` Spearman 中位 **0.9975**、Top-100 重叠中位 **0.99**；未测换入槽 AF3 命中差暂记未知，留阶段 D 清理）。
- **`choose_representatives` 按发现序早删**：`39.7%`（`control_v32`，3,819/9,630）与 `40.8%`（`arm3a`，3,859/9,465）的唯一序列存在多条骨架，其中 **58.7%–63.2%**（2,267–2,413 条）未选到最低 `max_all_new_jz` 骨架，**1,167–1,263 条**差值超过 5（留阶段 D 修复，届时将显式区分 `direct` 与 `overlap` 应变）。
