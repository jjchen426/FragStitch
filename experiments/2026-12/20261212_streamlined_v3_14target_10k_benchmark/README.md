# [进行中] 精简拼接引擎（v1→v5）28 靶跨靶点泛化、全簇可设计性基线沉淀与搜索诊断

- **代码版本**：引擎 `c25ccb466bba59552f391ef09a84e0dddbfe3e26`（分支 `refactor/streamlined-pipeline`）；历史起源提交 `AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（归档标签 `archive/rfdscreening-pre-fragstitch-cutover-20261214`）。
- **实验日期与状态**：`2026-12-12` 至 `2026-12-14`；状态 `active`（**Phase 0 全 28 靶全簇基线已完成，待归档**；后续瓶颈路线图见本地 `doc/plan/20261214_stitching_bottlenecks_and_roadmap.md`）。
- **精简目的**：在固定 `DEV14 + NEW14` 共 `28` 靶（`L6–20`）与 `10,000` 搜索预算下，用单一统一下游（`ProteinMPNN p@10 + Raw p@1 + 15-模型 AF3`）量化精简引擎 `v5` 相对冻结旧版 `1211 Stage 2C` 的全簇可设计性真实增益、排序缺口与接缝瓶颈。
- **配置与入口**：[settings.json](settings.json) · [new14_manifest.json](new14_manifest.json)（已适配为相对 `FragStitch` 根目录的 `runs/bbscreening_benchmark/` 路径）· [GOAL_LOG.md](GOAL_LOG.md) · [call.sh](call.sh)
- **运行目录**：历史已完成运行与后续新运行均位于 `runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/`（新独立运行按 `r001`、`r002` 编号）。

## 一、受控对照条件与评测口径

1. **盲测隔离**：固定相同晶体受体、相同 RFD4 8-mer 来源片段清单、相同主评价表位 `H5` 与配对随机种子（`42, 101, 102`）；`NEW14` 保持盲测验证。
2. **统一下游标准（2026-12-13 锁定）**：固定单一 `ProteinMPNN`（`proteinmpnn_v_48_020.pt`，`T=0.1`，`omit_AA=C`，每簇代表 `10` 条序列，`seed=42`）+ 每簇 `1` 条拼接原生 `Raw` 序列（分列独立统计）+ `15` 模型 AF3；主线停用 `RFD4-IF` 与 `LigandMPNN`。
3. **准入与命中口径**：上游准入为 `full_070=True`（完整受体无碰撞）；下游命中为 `StrictPass`（`ipTM >= 0.60`、`align_RMSD <= 2.5 Å`、`AF3_ep >= 0.50`），`pred_clash == 0` 独立记录。
4. **归档边界**：Phase 0 全 28 靶结果已落盘至 `runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/20261213_allcluster_all28_mpnn_p10_raw/`，标注为 **已完成，待归档**，获明确授权后再整理入 `final/`。

## 二、Phase 0 全 28 靶全簇基线实证结论（已完成，待归档）

来源运行：`runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/20261213_allcluster_all28_mpnn_p10_raw/{REPORT.md,summary.json,allcluster_slice_summary.csv,allcluster_per_target.csv}`（`seed=42`，`28` 靶，`2,273` 核心簇代表，`18,043` 条唯一 15 模型 AF3 预测：`15,841` MPNN + `2,220` Raw）。

| 切片（靶数） | 核心簇 `N (1211→v5)` | `MPNN ΣS (1211→v5)` | `ΔΣS` / 胜平负 | 达标靶 (`1211→v5`) | 共同靶等权 `S/N` | `Raw ΣS (1211→v5)` | 独有通过 vs 对方全池 (`v5/1211`) | `v5` 离线 `Top-3 / Top-10`（上限） |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ALL_INCLUDED` (28) | `745→1,528` (`2.05×`) | **`98→136`** | `+38` / `17W/10T/1L` | `16→21` (`+5`) | `13.0%→10.7%` (`n=25`) | `44→49` | `41 / 8` (`5.1×`) | `28 (56) / 56 (128)` |
| `ALL_DEV14` (14) | `319→688` | **`53→75`** | `+22` / `9W/5T/0L` | `10→11` | `17.5%→12.1%` (`n=13`) | `30→31` | `24 / 4` | `14 (31) / 30 (73)` |
| `ALL_NEW14` 盲测 (14) | `426→840` | **`45→61`** | `+16` / `8W/5T/1L` | `6→10` (`+4`) | `8.1%→9.3%` (`n=12`) | `14→18` | `17 / 4` | `14 (25) / 26 (55)` |
| `L6–10` (10) | `380→498` | **`59→72`** | `+13` / `7W/2T/1L` | `8→9` | `17.0%→16.7%` (`n=10`) | `27→30` | `8 / 3` | `15 (26) / 29 (69)` |
| `L11–15` (11) | `331→921` | **`36→57`** | `+21` / `8W/3T/0L` | `7→9` | `11.0%→6.1%` (`n=11`) | `12→18` | `29 / 5` | `10 (23) / 20 (52)` |
| `L16–20` (7) | `34→109` | **`3→7`** | `+4` / `2W/5T/0L` | `1→3` | `8.3%→8.6%` (`n=4`) | `5→1` | `4 / 0` | `3 (7) / 7 (7)` |
| `L6–12_MAIN` (14) | `600→1,045` | **`82→103`** | `+21` / `10W/3T/1L` | `11→12` | `15.9%→13.6%` (`n=14`) | `33→37` | `23 / 5` | `20 (35) / 40 (95)` |
| `L13–20_SUPPL` (14) | `145→483` | **`16→33`** | `+17` / `7W/7T/0L` | `5→9` | `9.3%→7.1%` (`n=11`) | `11→12` | `18 / 3` | `8 (21) / 16 (33)` |

- **`v5` 接缝类型通过率（`MPNN StrictPass@10` / `Raw StrictPass@1`）**：`pure_overlap` 为 **`38/216 (17.6%)`**（Raw `17/216`），`mixed` 为 **`48/620 (7.7%)`**（Raw `17/620`），`pure_direct` 为 **`50/692 (7.2%)`**（Raw `15/692`）。`mixed + pure_direct` 贡献全板 `98/136 (72.1%)` 与 `L11–20` `61/64 (95.3%)` 的达标簇。
- **两大瓶颈**：其一，离线 `cluster_size` 排序在 `Top-3` 仅回收 `28/56 (50.0%)` 的上限达标簇（`L11–15` 为 `10/23`，`5ei3` 与 `2cch` 各有 `6` 个达标簇但 `Top-3` 为 `0/3`）；其二，`direct/mixed` 接缝单簇通过率低于 `pure_overlap` 约 `10 pp`，且在 `L16–20` 承担 `84.6%` 搜索预算与 `92.9%` 无重叠硬拒。

## 三、本实验子实验脚本与运行目录对照

| 脚本文件 | 职责与对应运行目录（均位于 `runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/`） |
| :--- | :--- |
| [run_allcluster_all28_mpnn_af3.py](run_allcluster_all28_mpnn_af3.py) | **Phase 0 主评测脚本**：执行全 28 靶全簇代表准备、一次性 `ProteinMPNN (p@10)` + `Raw (p@1)`、统一去重 `15` 模型 AF3 预测与逐切片/逐接缝评估。对应运行：`20261213_allcluster_all28_mpnn_p10_raw/`（已完成，待归档）。 |
| [run_p0_unified_audit.py](run_p0_unified_audit.py) | **P0 统一上游回放与池加载模块**：在 `DEV14 + NEW14` 共 `28` 靶 × `3` 种子上复算物理核心簇、P-SEA 二级结构与互作广度，并被 Phase 0 主脚本复用。对应运行：`20261213_p0_unified_replay_audit/`。 |
| [run_v5_designability_af3.py](run_v5_designability_af3.py) | **下游公共辅助模块**：提供规范受体模板加载、连续序列核验、AF3 15 模型解析、主链几何/Rama/SS 计算与面板加载。对应运行：`20261213_v5_dev14_designability_af3/`。 |
| 共用审计模块 | `audit_replay.py` 与 `test_audit_replay.py` 已提取至 [benchmark/audit_replay.py](../../../benchmark/audit_replay.py) 与 [benchmark/tests/test_audit_replay.py](../../../benchmark/tests/test_audit_replay.py)（`6/6` 单测通过）。 |
| 历史已完结探索脚本（9 份） | `run_benchmark.py`、`run_new14_1211_baseline.py`、`run_new14_streamlined.py`、`run_p1a_mid_length_audit.py`、`run_p1b_long_search_audit.py`、`run_step0_direct_3bucket_audit.py`、`run_v5_selector_factorial_af3.py`、`run_v5_rfd4if_p10_all28.py`、`run_allcluster_l11_20_af3.py`（已停用的 `RFD4-IF` 与早期单次对照脚本）保留于旧仓附注标签 `AFscreening@archive/rfdscreening-pre-fragstitch-cutover-20261214`（提交 `84a4879`），其有效原始产物保留于 `runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/`；已中止的 `20261213_allcluster_l11_20_rfd4if_p10` 原始数据已清理，Stage 1 报告归档于 [final/historical_reports/20261213_allcluster_l11_20_rfd4if_p10_stage1_l16_20/](../../../final/historical_reports/20261213_allcluster_l11_20_rfd4if_p10_stage1_l16_20/)。 |
