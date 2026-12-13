# FragStitch 项目导航

本文件为 `FragStitch` 的唯一主线与基准导航入口。完整目录规范、运行纪律与 `final/` 收尾规则见 [AGENTS.md](AGENTS.md) 与 [README.md](README.md)。

- **切换日期**：`2026-12-14`
- **接管范围**：核心拼接引擎引用（`engine/`）、核心文档与历史结论总表（`doc/`）、活跃拼接实验（`experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/`）、共用审计模块（`benchmark/audit_replay.py`）以及完整的 `bbscreening_benchmark` 项目（代码 `benchmark/bbscreening_benchmark/`、正式成果 `final/bbscreening_benchmark/`、历史运行实体 `runs/bbscreening_benchmark/`）。
- **旧仓分工**：`/home/junjiechen/work/AFscreening` 保留成熟应用、`src/rfdscreening_full_surface/`、17 项 `locked` 与 2 项 `paused` 历史拼接实验及历史复现入口；正在旧仓运行的 `allcl_all28_mpnn` 作业结束后交接至本仓。

## 一、当前活跃主线

| 目录 / 主题 | 状态 | 研究问题 | 说明与入口 |
| :--- | :--- | :--- | :--- |
| `doc/` | `active` | 方法演进决策链、历史实验正/负结论总表、统一评价口径与固定面板规范 | [演进与历史结论总表](doc/evolution_and_conclusions.md) · [架构与评价口径](doc/architecture_and_metrics.md) |
| `engine/` | `active` | 核心片段拼接算法（`fragment_stitch_v3`，子模块固定提交 `c25ccb4`） | [engine/README.md](engine/README.md) · [engine/EVOLUTION_V1_TO_V3.md](engine/EVOLUTION_V1_TO_V3.md) |
| `experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/` | `active` | 精简拼接引擎（`v1→v5`）28 靶跨靶点泛化、全簇可设计性基线沉淀与搜索诊断 | [实验 README](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/README.md) · [call.sh](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/call.sh) |
| `benchmark/bbscreening_benchmark/` | `active` / `locked` | 天然肽窗口召回基准（20 组核心 + 7 组消融 `locked`；统一 71 靶更正补充 `active`） | [基准 README](benchmark/bbscreening_benchmark/README.md) · [正式成果 final/bbscreening_benchmark/](final/bbscreening_benchmark/README.md) |

## 二、仓库内检索方法

在 `FragStitch/` 根目录直接按状态、主题或工具引用检索（实际执行事实以 `runs/` 记录为准）：

```sh
# 通用 GNU grep（本机默认可用）
grep -rnE --include='README.md' '^# \[进行中\]' experiments
grep -rnE --include='README.md' '全簇|可设计性|搜索诊断' experiments
grep -rlF --include='*.sh' 'benchmark/' experiments

# 如安装了 ripgrep（rg）
rg -g 'README.md' '^# \[进行中\]' experiments
```

## 三、旧仓历史与出处对照

- **历史总索引（保留于旧仓）**：`/home/junjiechen/work/AFscreening/method_development/rfdscreening/INDEX.md`（检索 17 项 `locked`、2 项 `paused` 历史片段拼接实验、`surface/` 表面扫描与旧版外层演进稿 `fragment_stitch/EVOLUTION_V1_TO_V3.md`）。
- **原活动实验位置**：`/home/junjiechen/work/AFscreening/method_development/rfdscreening/fragment_stitch/experiments/20261212_streamlined_v3_14target_10k_benchmark/`（来源提交 `AFscreening@84a4879`）。
- **引擎内层演进稿**：随 `engine/` 子模块提供，位于 [engine/EVOLUTION_V1_TO_V3.md](engine/EVOLUTION_V1_TO_V3.md)（与旧仓外层历史稿分别保留）。
- **共享只读资产与工具说明**：[shared/README.md](shared/README.md) · [tools/README.md](tools/README.md)。
