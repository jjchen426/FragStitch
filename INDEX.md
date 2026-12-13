# FragStitch 项目导航

本文件汇总 `FragStitch` 的当前活跃主线、接管基准项目、常用检索方式及旧仓历史入口。完整目录规范与协作规则见 [AGENTS.md](AGENTS.md) 与 [README.md](README.md)。

## 一、当前活跃主线

| 目录 / 主题 | 状态 | 研究问题 | 说明与入口 |
| :--- | :--- | :--- | :--- |
| `engine/` | `active` | 核心片段拼接算法（`fragment_stitch_v3`，子模块固定提交 `c25ccb4`） | [engine/README.md](engine/README.md) · [engine/EVOLUTION_V1_TO_V3.md](engine/EVOLUTION_V1_TO_V3.md) |
| `experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/` | `active` | 精简拼接引擎（`v1→v5`）28 靶跨靶点泛化、全簇可设计性基线沉淀与搜索诊断 | [实验 README](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/README.md) · [call.sh](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/call.sh) |
| `benchmark/bbscreening_benchmark/` | `active` / `locked` | 天然肽窗口召回基准（20 组核心 + 7 组消融 `locked`；统一 71 靶更正补充 `active`） | [基准 README](benchmark/bbscreening_benchmark/README.md) · [正式成果 final/bbscreening_benchmark/](final/bbscreening_benchmark/README.md) |

## 二、仓库内检索方法

在 `FragStitch/` 根目录直接检索实验状态、主题或工具引用（实际执行情况以 `runs/` 记录为准）：

```sh
rg -g 'README.md' '^# \[进行中\]' experiments
rg -g 'README.md' '全簇|可设计性|搜索诊断' experiments
rg -l -F -g '*.sh' 'tools/' experiments
```

## 三、旧仓历史与出处对照

- **历史总索引（保留于旧仓）**：`/home/junjiechen/work/AFscreening/method_development/rfdscreening/INDEX.md`（保留 17 项 `locked`、2 项 `paused` 历史片段拼接实验、`surface/` 表面扫描及旧版外层演进稿 `fragment_stitch/EVOLUTION_V1_TO_V3.md`）。
- **引擎内层演进稿**：随 `engine/` 子模块提供，位于 [engine/EVOLUTION_V1_TO_V3.md](engine/EVOLUTION_V1_TO_V3.md)（与旧仓外层历史稿分别保留，互不覆盖）。
- **共享只读资产说明**：见 [shared/README.md](shared/README.md)。
