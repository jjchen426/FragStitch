# [已结案] 5 靶配对反馈选样先导与回顾性窗边界诊断

- **实验 ID**：`20261205_feedback_vs_static_parent_selection`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_feedback_vs_static_parent_selection/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

在 5 靶上开展 2×15 配对反馈停扩先导，并回顾性诊断窗边界得分分差来源。

## 二、核心结论

正向诊断证据：揭示 `p_G` 主导 13/16 窗外新簇，锁稿 18 靶反馈 Protocol v1。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_paired_feedback_pilot/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/CHECKPOINT1_REPORT.md)
- [20261205_paired_feedback_pilot/CHECKPOINT2_REPORT.md](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/CHECKPOINT2_REPORT.md)
- [20261205_paired_feedback_pilot/checkpoint1_summary.json](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/checkpoint1_summary.json)
- [20261205_paired_feedback_pilot/checkpoint2_2x15_summary.csv](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/checkpoint2_2x15_summary.csv)
- [20261205_paired_feedback_pilot/checkpoint2_2x15_summary.json](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/checkpoint2_2x15_summary.json)
- [20261205_paired_feedback_pilot/locked_round1_manifest.json](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/locked_round1_manifest.json)
- [20261205_paired_feedback_pilot/prerequisite_audit.csv](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/prerequisite_audit.csv)
- [20261205_paired_feedback_pilot/shared_af3_ingestion_audit.json](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot/shared_af3_ingestion_audit.json)
- [20261207_retrospective_probe_selection/REPORT.md](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261207_retrospective_probe_selection/REPORT.md)
- [20261207_retrospective_probe_selection/WINDOW_BOUNDARY_DIAGNOSTIC.md](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261207_retrospective_probe_selection/WINDOW_BOUNDARY_DIAGNOSTIC.md)
- [20261207_retrospective_probe_selection/exp1_per_pdb_summary.csv](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261207_retrospective_probe_selection/exp1_per_pdb_summary.csv)
- [20261207_retrospective_probe_selection/exp1_per_pool_summary.csv](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/20261207_retrospective_probe_selection/exp1_per_pool_summary.csv)
- 其余 `1` 份汇总表与阶段报告见 [final/historical_reports/20261205_feedback_vs_static_parent_selection/](../../../final/historical_reports/20261205_feedback_vs_static_parent_selection/)。

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `pilot_cp1` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/pilot/run_checkpoint1.py` |
| `pilot_cp2` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/pilot/run_checkpoint2.py` |
| `pilot_full_cp2` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/pilot/run_full_checkpoint2.py` |
| `probe_exp1` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/probe/run_exp1.py` |
| `diagnose_boundary` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_feedback_vs_static_parent_selection/probe/diagnose_window_boundary.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_feedback_vs_static_parent_selection/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage pilot_cp1 --run-id repro_001 -- --help
```
