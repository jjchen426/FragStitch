# FragStitch 项目导航

本文件为 `FragStitch` 的唯一主线与基准导航入口。完整目录规范、运行纪律与 `final/` 收尾规则见 [AGENTS.md](AGENTS.md) 与 [README.md](README.md)。

- **切换日期**：`2026-12-14`
- **接管范围**：核心拼接引擎（`engine/`）、核心文档与历史结论总表（`doc/`）、活跃与全部 19 项历史拼接实验（`experiments/2026-12/`）、共用审计模块（`benchmark/audit_replay.py`）、共享资产与历史运行（`shared/`、`runs/shared/`、`runs/2026-12/`、`runs/archive/`）、历史归档报告（`final/historical_reports/`），以及完整的 `bbscreening_benchmark` 项目（代码 `benchmark/bbscreening_benchmark/`、正式成果 `final/bbscreening_benchmark/`、历史运行实体 `runs/bbscreening_benchmark/`）。
- **旧仓分工**：`/home/junjiechen/work/AFscreening` 仅维护成熟应用（`src/afscreening/`）、旧全表面扫描（`src/rfdscreening_full_surface/` 及 `surface/`）与其他非拼接项目；旧仓已对迁出前提交打附注标签 `archive/rfdscreening-pre-fragstitch-cutover-20261214`（`84a4879`）并退出非 `full_surface` 维护。

## 一、当前活跃主线

| 目录 / 主题 | 状态 | 研究问题 | 说明与入口 |
| :--- | :--- | :--- | :--- |
| `doc/` | `active` | 方法演进决策链、历史实验正/负结论总表、统一评价口径与固定面板规范 | [演进与历史结论总表](doc/evolution_and_conclusions.md) · [架构与评价口径](doc/architecture_and_metrics.md) |
| `engine/` | `active` | 核心片段拼接算法（`fragment_stitch_v3`，子模块固定提交 `c25ccb4`） | [engine/README.md](engine/README.md) · [engine/EVOLUTION_V1_TO_V3.md](engine/EVOLUTION_V1_TO_V3.md) |
| `experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/` | `active` | 精简拼接引擎（`v1→v5`）28 靶跨靶点泛化、全簇可设计性基线沉淀（Phase 0 已完成，待归档）与搜索诊断 | [实验 README](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/README.md) · [call.sh](experiments/2026-12/20261212_streamlined_v3_14target_10k_benchmark/call.sh) |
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

## 三、已结案与暂停历史拼接实验索引（`experiments/2026-12/` + `final/historical_reports/`）

全部 19 项历史片段拼接实验已按“单一复现入口 `run.py` + 版本/结论 `README.md` + 归档报告 `final/historical_reports/`”收束进本仓；全部有用正/负结果原始数据已整树迁入本仓 `runs/2026-12/`，已验证错误或中止支线的原始数据已清理并沉淀报告。完整演进决策链见 [doc/evolution_and_conclusions.md](doc/evolution_and_conclusions.md)，归档报告总目录见 [final/historical_reports/README.md](final/historical_reports/README.md)。

| 实验目录（`experiments/2026-12/`） | 状态 | 引擎版本 | 原始数据去向 | 入口 |
| :--- | :---: | :---: | :--- | :--- |
| `20261211_decoupled_backbone_evaluation_and_calibration` | `locked` | `da0a817` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261211_decoupled_backbone_evaluation_and_calibration/README.md) · [run.py](experiments/2026-12/20261211_decoupled_backbone_evaluation_and_calibration/run.py) |
| `20261210_typed_dp_navigation_and_trimmed_roots` | `locked` | `f65d6d4` | 已迁入本仓 `runs/2026-12/`（已清错误 `b2_v1`） | [README](experiments/2026-12/20261210_typed_dp_navigation_and_trimmed_roots/README.md) · [run.py](experiments/2026-12/20261210_typed_dp_navigation_and_trimmed_roots/run.py) |
| `20261210_upstream_seam_accounting_and_loss_audit` | `locked` | `575b466` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261210_upstream_seam_accounting_and_loss_audit/README.md) · [run.py](experiments/2026-12/20261210_upstream_seam_accounting_and_loss_audit/run.py) |
| `20261210_strain_tier_scoring_and_overlap_relaxation` | `locked` | `653849a` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261210_strain_tier_scoring_and_overlap_relaxation/README.md) · [run.py](experiments/2026-12/20261210_strain_tier_scoring_and_overlap_relaxation/run.py) |
| `20261209_direct_prescreen_and_overlap_priority` | `locked` | `653849a` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261209_direct_prescreen_and_overlap_priority/README.md) · [run.py](experiments/2026-12/20261209_direct_prescreen_and_overlap_priority/run.py) |
| `20261208_af3_validation_across_peptide_lengths` | `locked` | `a322c96` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261208_af3_validation_across_peptide_lengths/README.md) · [run.py](experiments/2026-12/20261208_af3_validation_across_peptide_lengths/run.py) |
| `20261208_score_layer_rama_filter` | `locked` | `a322c96` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261208_score_layer_rama_filter/README.md) · [run.py](experiments/2026-12/20261208_score_layer_rama_filter/run.py) |
| `20261205_hotspot_expansion_for_long_peptides` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_hotspot_expansion_for_long_peptides/README.md) · [run.py](experiments/2026-12/20261205_hotspot_expansion_for_long_peptides/run.py) |
| `20261205_feedback_vs_static_parent_selection` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_feedback_vs_static_parent_selection/README.md) · [run.py](experiments/2026-12/20261205_feedback_vs_static_parent_selection/run.py) |
| `20261205_leave_one_target_out_ranking` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_leave_one_target_out_ranking/README.md) · [run.py](experiments/2026-12/20261205_leave_one_target_out_ranking/run.py) |
| `20261205_sampling_budget_and_method_mix` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_sampling_budget_and_method_mix/README.md) · [run.py](experiments/2026-12/20261205_sampling_budget_and_method_mix/run.py) |
| `20261205_stitching_with_boltzgen_fragments` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_stitching_with_boltzgen_fragments/README.md) · [run.py](experiments/2026-12/20261205_stitching_with_boltzgen_fragments/run.py) |
| `20261205_partial_diffusion_vs_original_backbones` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_partial_diffusion_vs_original_backbones/README.md) · [run.py](experiments/2026-12/20261205_partial_diffusion_vs_original_backbones/run.py) |
| `20261205_search_rules_and_candidate_yield` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261205_search_rules_and_candidate_yield/README.md) · [run.py](experiments/2026-12/20261205_search_rules_and_candidate_yield/run.py) |
| `20261205_bridging_gaps_between_fragments` | `paused` | `37707d8` | 已清原始数据（报告留存 `final/`） | [README](experiments/2026-12/20261205_bridging_gaps_between_fragments/README.md) · [run.py](experiments/2026-12/20261205_bridging_gaps_between_fragments/run.py) |
| `20261205_stitching_on_held_out_targets` | `paused` | `37707d8` | 已清原始数据（报告留存 `final/`） | [README](experiments/2026-12/20261205_stitching_on_held_out_targets/README.md) · [run.py](experiments/2026-12/20261205_stitching_on_held_out_targets/run.py) |
| `20261204_stitching_vs_direct_at_equal_budget` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261204_stitching_vs_direct_at_equal_budget/README.md) · [run.py](experiments/2026-12/20261204_stitching_vs_direct_at_equal_budget/run.py) |
| `20261203_v3_stage2_blind_11targets` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261203_v3_stage2_blind_11targets/README.md) · [run.py](experiments/2026-12/20261203_v3_stage2_blind_11targets/run.py) |
| `20261201_direct_rfd4_fixed_budget` | `locked` | `37707d8` | 已迁入本仓 `runs/2026-12/` | [README](experiments/2026-12/20261201_direct_rfd4_fixed_budget/README.md) · [run.py](experiments/2026-12/20261201_direct_rfd4_fixed_budget/run.py) |

## 四、专题计划、周报与共享资产入口

- **专题研究方案（01–09）与总纲**：[doc/rfdscreening.md](doc/rfdscreening.md) · `doc/plans/` · [55 靶干净线性来源池底表](doc/usable_linear_dataset_55targets.md) · `doc/reports/`（BBscreening 与片段拼接周报）。
- **共享只读资产与工具说明**：[shared/README.md](shared/README.md) · [shared/PROTOCOL.md](shared/PROTOCOL.md) · [tools/README.md](tools/README.md)。
