# FragStitch 仓库架构、评价口径与数据集面板规范

本文件为 `FragStitch` 的唯一架构职责、物理准入/AF3 命中评价口径与固定数据集面板规范。项目导航见 [INDEX.md](../INDEX.md)，历史实验决策链与负结果见 [evolution_and_conclusions.md](evolution_and_conclusions.md)，仓库纪律见 [AGENTS.md](../AGENTS.md)。

---

## 一、仓库职责边界与模块关系

`FragStitch` 专注片段拼接算法研发与天然肽窗口召回基准；表面短肽扫描流水线（`src/rfdscreening_full_surface/`）继续留在 `/home/junjiechen/work/AFscreening` 维护。

| 目录 / 模块 | 职责定位 | 关键入口与测试 |
| :--- | :--- | :--- |
| **`engine/`** | 核心片段拼接算法（独立 Git 子模块 `fragment_stitch`，当前固定于 `c25ccb4` / 分支 `refactor/streamlined-pipeline`） | 六阶段核心库（`prepare → stitch → refine → score → design → evaluate`），入口 [engine/README.md](../engine/README.md)，单测 `engine/tests/`（`foundry` 环境 `221` 项）。 |
| **`benchmark/bbscreening_benchmark/`** | 天然肽窗口召回基准（RFD / RFD4 / BoltzGen，`0.70` 完整受体 VDW 口径） | 主入口 [run_benchmark.py](../benchmark/bbscreening_benchmark/scripts/benchmark_model/run_benchmark.py) 与 [export_final.py](../benchmark/bbscreening_benchmark/scripts/benchmark_model/export_final.py)，单测 `scripts/tests/`（`chembio` 环境）。 |
| **`benchmark/audit_replay.py`** | 跨实验共用 P0 统一回放、核心重聚与 AF3 失败分项审计模块 | [audit_replay.py](../benchmark/audit_replay.py) · 单测 [test_audit_replay.py](../benchmark/tests/test_audit_replay.py)（`6/6` 离线单测）。 |
| **`experiments/<YYYY-MM>/<exp>/`** | 当前活跃拼接实验定义（只放 `README.md`、精简 `settings.json`、入口脚本与清单，禁止放运行产物） | 当前活跃：[20261212_streamlined_v3_14target_10k_benchmark](../experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/README.md)。 |
| **`runs/`**（根级 Git 忽略） | 全部原始运行产物、缓存与状态账本（新运行按 `<R>` 目录隔离，已完成运行禁止覆盖） | 已承接 `runs/bbscreening_benchmark/`（436 GiB 实体，旧仓留相对兼容软链）。 |
| **`final/`** | 经用户明确授权后发布的正式报告、图表与基准交付附件（`export_final.py` 与 全部 42 份非归档基准 `run.sh` 均默认拦截未授权写入） | 已承接 [final/bbscreening_benchmark/](../final/bbscreening_benchmark/README.md)（`9,021` 跟踪文件，含 `2,323` 份 `complete_rmsd.npz`）。 |

---

## 二、统一评价口径（上游物理准入与下游 AF3 命中严格分离）

### 2.1 上游纯物理骨架准入与纯骨架产出（0 GPU，Stitch 与 Direct 完全相同）

| 指标 | 计算对象 | 唯一锁定口径 |
| :--- | :--- | :--- |
| **`Geom_OK`** | 设计态完整主链坐标 | 准确长度 $L$、连续有限 `N/Cα/C/O`；共价外窗 **`W_v3_wide_ncac124`**（`N–Cα–C ∈ [98°, 124°]`，保留天然 `cis`）；整链与完整受体 **`full_070`**（`≥ 1–4` 原子对，`0.70 × (r_i + r_j)` 无碰撞）；2 状态链式化学可行性 DP（`ref2015` 99.95% Rama/pre-Pro 与含两端虚拟 $C_\beta$ `0.70` 无碰撞）。**`W_fragpdb_p999`**（`CORE_SMOOTH_WINDOW`）用于核心窗诊断与局部共价精修触发。 |
| **`Interface_OK`** | 设计态完整主链坐标 | 同靶统一在预先声明的主评价表位 **`H5`** 上校验（`H8` 仅作敏感性参考）：肽主链（`N/Cα/C/O`）距受体重原子 **`≤ 5.0 Å`** 内存在 `≥ 2` 条肽位点与表位残基均不重复的接触边（精确二部最大匹配），且表位接触残基占比 `≥ 50%`。**`Valid = Geom_OK ∧ Interface_OK`**。 |
| **`core_recluster_clusters` / `N_pose_2p5A`** | 全部 `Valid`（或核心窗）设计态骨架 | 固定受体坐标系下按 `< 2.5 Å` 确定性首代表贪心聚类（`cluster_poses(core_coords, radius_A=2.5, order=None)`）。 |
| **`N_unique_vs_direct_2p5A`** | Stitch 与 Direct 双方 `Valid` 设计骨架 | 标签无关序联合归簇，报告 Stitch 独有 / 共享 / Direct 独有，并附跨池全量最近邻 `≥ 2.5 Å` 校验。 |

### 2.2 下游序列设计与 AF3 外部一致性评价（2026-12-13 锁定主线标准）

上游所有进入下游的簇代表均已满足设计态 **`full_070 = True`**（上游骨架准入条件）。下游统计将**上游准入**、**AF3 命中**与**预测态碰撞**严格分列，避免混用口径：

| 维度 | 唯一锁定标准 |
| :--- | :--- |
| **序列重设计** | 单一逆折叠主线固定为 **`ProteinMPNN`**（`proteinmpnn_v_48_020.pt`、`T = 0.1`、`omit_AA = C`、每骨架 `10` 条、`seed = 42`），并同步保留每骨架 `1` 条拼接原生 **`Raw`** 序列分列对照（`Raw` 允许保留合法原生 `C`）。主线停用 `RFD4-IF` 与 `LigandMPNN`。 |
| **AF3 预测协议** | 固定 `3 seeds (42, 43, 44) × 5 samples = 15` 模型（肽链无 MSA）；受体必须使用连续真实序列，缺残基从 `_entity_poly_seq`/RCSB/UniProt 补齐且模板仅映射有坐标残基。主模型按 `peptide_plddt ↓`、`iptm ↓`、`pae_min ↑`、`seed ↑`、`sample ↑` 唯一选定。 |
| **AF3 `Hit` 判据** | 仅由主模型三项预测一致性判定：**`peptide_plddt > 70`** ∧ **`iptm > 0.70`** ∧ **`peptide_backbone_rmsd_A < 2.5 Å`**（严格不等号）。 |
| **AF3 `StrictPass` (`Hit_60`)** | 满足 **`Hit`** 且全部内部残基圆周二面角偏差 **`max(|Δφ|, |Δψ|) < 60°`**。 |
| **AF3 `High` 判据** | **`peptide_plddt > 85`** ∧ **`iptm > 0.85`** ∧ **`peptide_backbone_rmsd_A < 2.5 Å`**。 |
| **预测态碰撞记录** | `pred_full_070`（AF3 主模型相对参考受体的 `0.70` VDW 无碰撞布尔值）单独列报，用于结构合理性审计，与 `Hit` / `StrictPass` 判定解耦。 |
| **空间后缀纪律** | 汇总表必须显式区分设计态聚类（`hit_clusters_design_2p5A`）与预测终态聚类（`hit_clusters_af3_2p5A`），并标明种子、槽数、唯一序列数与分母。 |

---

## 三、热点圈层与重原子距离定义

| 概念 | 唯一口径 |
| :--- | :--- |
| **BBscreening 热点** | 天然肽重原子距受体 `≤ 5.0 Å` 且完整受体 `SASA > 0`；采用 `BENCHMARK_TIP_ATOMS`（旧热点复现收敛于 `benchmark/bbscreening_benchmark/scripts/old_hotspot/`）。 |
| **片段拼接 `H5 / H8` 圈层** | 内圈 `H5`：`d ≤ 5.0 Å, SASA > 0`；外圈 `Outer_5_8`：`5.0 < d ≤ 8.0 Å, SASA > 0`；`H8 = H5 ∪ Outer_5_8`。生成可用 `H5` 或 `H8`，主评价表位统一锁定为 `H5`。 |
| **接触距离口径** | `Interface_OK` 主链接触用 `≤ 5.0 Å`；BBscreening `span5A` 用 `≤ 5.0 Å`；片段接触标注用 `≤ 4.5 Å`；`evaluate/interface.py` 全原子界面审计用 `< 5.0 Å`。 |
| **`0.70` VDW 碰撞底线** | 肽主链（`N/CA/C/O`，含 `≥ 1–4` 对）自身及对受体重原子 `0.70 × (r_i + r_j)` 无碰撞；BBscreening 中 RFD4/BoltzGen 对各自扩散输出自带受体全部非水重原子审计，初代 RFD 与片段拼接对固定全长参考受体全部非水重原子审计。 |

---

## 四、固定基准与开发数据集面板

| 面板 | 规模与长度 | 用途与隔离边界 | 权威来源 |
| :--- | :--- | :--- | :--- |
| **`DEV14` 固定开发面板** | `14` 靶 / `21` 任务（`L6–19` 每整数长度 1 靶：`5gu4, 5i7z, 2xcb, 3obq, 4m5s, 1rxz, 2cch, 4uqy, 5ei3, 2vzg, 4iga, 6dei, 3plu, 2cny`；全部 14 靶均具备等预算 `Direct 100H` 对照） | 拼接算法开发、单变量消融与搜索/选样诊断（单列 `2cny` L19 深槽）。 | 原旧仓 `20261208` 55 靶底表与 `20261211` 总控 |
| **`NEW14` 独立扩展盲测面板** | `14` 靶（`L6–20`：`5njc, 4leb, 2fgr, 5nqv, 6b27, 4z2o, 4lzf, 4oyk, 5v3r, 3h1z, 4txr, 4xek, 1yfn, 2nnu`；与 `DEV14` 零 PDB/UniProt 重合；其中 `2fgr/4z2o/3h1z` 晶体原生肽 AF3 `ipTM < 0.70`，仍保留在主分母内） | 仅作跨靶点泛化一次性验证，禁止用于任何排序拟合或超参调优。 | [new14_manifest.json](../experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/new14_manifest.json) |
| **55 靶干净线性来源池** | `55` 靶 / `44` 独立家族（`6–19 aa`，`141,400` 条 `RFD4 k16 8-mer`） | 片段拼接全量可用池（当前物理资产留存于旧仓 `runs/rfdscreening/shared/fragments/`，待全量迁出规划落地后整体切换）。 | 旧仓 `method_development/rfdscreening/shared/README.md` |
| **BBscreening `unified71`** | `50` 线性 + `21` 环肽 = `71` 靶 / `70` 家族（历史 `67` 线性 + `24` 环肽 `0.70` 重筛交付已锁定） | 天然肽 5-mer / 3–10 mer 骨架召回基准。 | [20261207_unified_5mer_benchmark.md](../benchmark/bbscreening_benchmark/shared/dataset_definitions/20261207_unified_5mer_benchmark.md) |
| **Cao 2022 外部盲测面板** | `12` 蛋白 / `13` 位点（`BB/TIP/ALL` `τ = 5.0 Å²`） | 精简引擎方法收敛后的完全独立外部盲测。 | 旧仓 `20261211/.../20261212_cao2022_denovo_prep/CAO2022_READY.md` |

---

## 五、五层测试与运行隔离纪律

1. **单元测试紧跟代码**：`engine/tests/`（`foundry` 环境）、`benchmark/tests/`（`foundry` 环境）、`benchmark/bbscreening_benchmark/scripts/tests/`（`chembio` 环境）。
2. **开发与正式运行隔离**：临时 smoke 写入 `runs/_work/`；正式运行写入 `runs/<YYYY-MM>/<exp>/<R>/` 或 `runs/bbscreening_benchmark/<...>_runs/<RUN_ID>/`，且必须使用干净提交（`dirty=false`），由 `run.json` 自动记录 `{engine, parent_repo}` 双仓版本。
3. **`final/` 发布门禁**：`export_final.py` 与 全部 42 份非归档基准 `run.sh` 均禁止默认覆盖历史 `locked` 运行与直接写入 `FragStitch/final/`，仅在显式授权并设置 `FRAGSTITCH_ALLOW_FINAL_PUBLISH=1`（或 `--allow-final-publish`）时发布。
