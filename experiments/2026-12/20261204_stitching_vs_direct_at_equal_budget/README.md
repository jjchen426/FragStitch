# [已结案] 23 靶等预算对比与候选簇流失漏斗（Direct 100H 与 cap10_self 确立）

- **实验 ID**：`20261204_stitching_vs_direct_at_equal_budget`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261204_stitching_vs_direct_at_equal_budget/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261204_stitching_vs_direct_at_equal_budget/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

按 100×热点数补采 Direct RFD4，完成冻结 V3 与 Direct 等预算复核及候选簇流失漏斗审计。

## 二、核心结论

正向基线数据：确立 `cap10_self` 选样策略并沉淀 9 靶等预算 Direct `100H` 轨迹底座。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261204_direct_rfd4_topup/generation_summary.json](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261204_direct_rfd4_topup/generation_summary.json)
- [20261205_cluster_loss_funnel/REPORT.md](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_cluster_loss_funnel/REPORT.md)
- [20261205_cluster_loss_funnel/e1_funnel_per_target.csv](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_cluster_loss_funnel/e1_funnel_per_target.csv)
- [20261205_cluster_loss_funnel/e1_funnel_summary.json](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_cluster_loss_funnel/e1_funnel_summary.json)
- [20261205_equal_budget_eval/REPORT.md](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/REPORT.md)
- [20261205_equal_budget_eval/af3_run_summary.json](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/af3_run_summary.json)
- [20261205_equal_budget_eval/checkpoint1_summary.csv](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/checkpoint1_summary.csv)
- [20261205_equal_budget_eval/checkpoint1_summary.json](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/checkpoint1_summary.json)
- [20261205_equal_budget_eval/checkpoint2_summary.csv](../../../final/historical_reports/20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval/checkpoint2_summary.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `funnel_audit` | `method_development/rfdscreening/fragment_stitch/experiments/20261204_stitching_vs_direct_at_equal_budget/run_e1_funnel_audit.py` |
| `topup` | `method_development/rfdscreening/fragment_stitch/experiments/20261204_stitching_vs_direct_at_equal_budget/run_topup.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261204_stitching_vs_direct_at_equal_budget/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage funnel_audit --run-id repro_001 -- --help
```
