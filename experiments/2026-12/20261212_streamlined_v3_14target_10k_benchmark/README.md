# [进行中] 精简拼接引擎（v1→v5）28 靶跨靶点泛化、全簇可设计性基线沉淀与搜索诊断

- **实验 ID**：`20261212_streamlined_v3_14target_10k_benchmark`
- **状态**：`active`（进行中；Phase 0 全 28 靶 `ProteinMPNN + Raw + 15-模型 AF3` 运行仍在旧仓稳定执行，待跑完后正式交接与归档）
- **历史来源**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（路径 `method_development/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/`）；核心引擎提交 `c25ccb466bba59552f391ef09a84e0dddbfe3e26`（分支 `refactor/streamlined-pipeline`）。
- **人工配置与入口**：[settings.json](settings.json) · [new14_manifest.json](new14_manifest.json)（历史来源快照，含 `47` 处旧仓数据绝对路径，在新仓独立复跑前须先做路径适配）· [GOAL_LOG.md](GOAL_LOG.md) · [call.sh](call.sh)
- **新运行目录规范**：后续在 `FragStitch` 启动的独立运行写入 `runs/2026-12/20261212_streamlined_v3_14target_10k_benchmark/<R>/`（`<R>` 为 `r001`、`r002` 等）。

## 一、研究问题与受控对照条件

1. **核心问题**：在固定 `DEV14 + NEW14` 共 `28` 靶（`L6–20`）和固定 `10,000` 搜索预算（`8` 分片）下，检验精简重构后的线性多肽拼接引擎（`v1→v5`，当前 `c25ccb4`）相对冻结旧版 Stage 2C 基线（`20261211`、`da0a817`）在纯物理骨架产出、全簇外部一致性与搜索效率上的真实表现。
2. **单一变量与盲测隔离**：固定相同晶体受体、相同 RFD4 8-mer 来源片段清单、相同主评价表位 `H5` 与配对随机种子（`42, 101, 102`）；严格封存 `NEW14` 标签仅作一次性盲测呈现。
3. **统一下游评测口径（2026-12-13 锁定）**：下游固定为单一 `ProteinMPNN`（`proteinmpnn_v_48_020.pt`，`T=0.1`，`omit_AA=C`，每骨架 `10` 条，`seed=42`）+ 每骨架 `1` 条拼接原生 `Raw` 序列（分列独立统计）+ `15` 模型 AF3；主线停用 `RFD4-IF` 与 `LigandMPNN`。
4. **停止条件与归档边界**：当前阶段以全 `28` 靶（`2,273` 核心簇）全簇外部一致性基线沉淀为收口节点；结果整理与 `final/` 归档须在运行完成并获明确授权后执行（当前标注：**待归档**）。

## 二、已有运行与结论出处（保留于旧仓只读引用）

全部已完成与正在写入的既有运行原位保留于 `/home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/`：

| 阶段 / 主题 | 状态 | 旧仓运行子目录与报告 |
| :--- | :--- | :--- |
| `v1→v5` 上游重构与 28 靶统一泛化审计（`P0`） | 已完成 | `20261212_10k_cpu*`、`20261213_10k_cpu_v{3,4,5}*`、`20261213_new14_{1211_baseline,v5_all_heavy}/`、`20261213_p0_unified_replay_audit/REPORT.md` |
| 全 28 靶 `Top-3` 选样析因与单设计器 `RFD4-IF` 终验 | 已完成 | `20261213_{v5_dev14_designability_af3,v5_dev14_selector_2x2_af3,1211_new14_designability_af3,v5_new14_selector_ab_af3,all28_rfd4if_p10_final}/REPORT.md` |
| 中段选样漏斗（`P1-A`）、长段损耗（`P1-B`）与直连三桶审计（`Step 0A`） | 已完成 | `20261213_{p1a_mid_length_selection_audit,p1b_long_search_audit,step0_direct_3bucket_audit}/REPORT.md` |
| `L11–20` `RFD4-IF` 全簇中心外评 | Stage 1 已落盘，Stage 2 已暂停 | `20261213_allcluster_l11_20_rfd4if_p10/stage_summaries/l16_20/REPORT.md`（已暂停，因主线停用 `RFD4-IF`） |
| 全 28 靶 `ProteinMPNN (p@10) + Raw (p@1) + AF3` 全簇外评（Phase 0） | **运行中（旧仓稳定执行，待交接与归档）** | `20261213_allcluster_all28_mpnn_p10_raw/`（`tmux` 会话 `allcl_all28_mpnn`，待完成后整理并按授权归入 `final/`） |

## 三、旧目录全部 14 个 Python 脚本逐项归属清单（2026-12-13 核对）

| 脚本（来源：`AFscreening@84a4879` 或工作树） | Git 状态 | 分类 | 处置与说明 |
| :--- | :--- | :--- | :--- |
| `audit_replay.py` | 已跟踪 | 共用逻辑 | 已提取至 `benchmark/audit_replay.py`，脱耦旧仓绝对路径，统一指向 `FragStitch/engine/src` |
| `test_audit_replay.py` | 已跟踪 | 共用逻辑 | 已提取至 `benchmark/tests/test_audit_replay.py`（`6/6` 离线单测通过） |
| `run_benchmark.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（DEV14 `v1→v5` 10K CPU 对照已完成） |
| `run_new14_1211_baseline.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（NEW14 1211 冻结基线已完成） |
| `run_new14_streamlined.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（NEW14 `v5` CPU 已完成） |
| `run_p0_unified_audit.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（28 靶 3 种子 `P0` 统一回放审计已完成） |
| `run_p1a_mid_length_audit.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（`P1-A` 中段漏斗与 LOSO 审计已完成） |
| `run_p1b_long_search_audit.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（`P1-B` 长段损耗审计已完成） |
| `run_step0_direct_3bucket_audit.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（`Step 0A` 10 靶三桶回放 `10/10` 比特一致已完成；后续如新跑需基于新仓独立运行目录重构，不引入旧仓回退路径） |
| `run_v5_designability_af3.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（DEV14 `v5` `Top-3` 下游验证已完成） |
| `run_v5_selector_factorial_af3.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（DEV14 2×2 选样析因已完成） |
| `run_v5_rfd4if_p10_all28.py` | 已跟踪 | 已完结 | 留存旧仓原位复现（全 28 靶单设计器 `RFD4-IF` `Top-3` 已完成） |
| `run_allcluster_l11_20_af3.py` | 已跟踪 | 已完结（已暂停） | 留存旧仓原位（`RFD4-IF` 路线已暂停停用） |
| `run_allcluster_all28_mpnn_af3.py` | **未跟踪（运行中）** | **归属待核** | 当前正由 `allcl_all28_mpnn` 作业在旧仓执行；按迁移纪律保留原位不干预，待作业结束且代码去旧仓路径依赖后正式迁入 `FragStitch` 并提交 |
