# [已结案] 上游重构阶段 A：物理新键应变、重复动作与首次丢失点只读审计

- **实验 ID**：`20261210_upstream_seam_accounting_and_loss_audit`
- **状态**：`locked`
- **核心引擎版本**：`575b4662ab3b14df26cf80af7c1f9daea86b812f`（标签 / 分支：`feat/upstream-graph-corridor-refactor@575b466`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261210_upstream_seam_accounting_and_loss_audit/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

零算法改动下审计实际新键真实 Jz、同物理后继重复动作占比、分型最小直连数下界与首次丢失点。

## 二、核心结论

核心正向诊断：量化动作标签混淆与走廊重复，直接确立阶段 B 分型 DP 导航与后续 `v1→v5` 精简重构依据。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261210_run1/STAGE_A_REPORT.md](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/STAGE_A_REPORT.md)
- [20261210_run1/table_a1_full21.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_full21.csv)
- [20261210_run1/table_a1_meta.json](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_meta.json)
- [20261210_run1/table_a1_part2_short4_ov40.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_part2_short4_ov40.csv)
- [20261210_run1/table_a1_seam_strain.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a1_seam_strain.csv)
- [20261210_run1/table_a2_a3b_full21.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a2_a3b_full21.csv)
- [20261210_run1/table_a3a_dp_expressibility.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a3a_dp_expressibility.csv)
- [20261210_run1/table_a3a_full21.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a3a_full21.csv)
- [20261210_run1/table_a3a_part2_remaining11.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a3a_part2_remaining11.csv)
- [20261210_run1/table_a4_full21.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a4_full21.csv)
- [20261210_run1/table_a4_part2_short4.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a4_part2_short4.csv)
- [20261210_run1/table_a4_state_parents.csv](../../../final/historical_reports/20261210_upstream_seam_accounting_and_loss_audit/20261210_run1/table_a4_state_parents.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `audit_21` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/run_stage_a_complete_21tasks.py` |
| `audit_base` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/run_stage_a_audit.py` |
| `replay_160cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_upstream_seam_accounting_and_loss_audit/run_stage_a_replay_160cpu.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261210_upstream_seam_accounting_and_loss_audit/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage audit_21 --run-id repro_001 -- --help
```
