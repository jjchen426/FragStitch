# [已结案] 直接接缝刚体预筛与重叠优先调度单变量对照

- **实验 ID**：`20261209_direct_prescreen_and_overlap_priority`
- **状态**：`locked`
- **核心引擎版本**：`653849a8199bfaa59f045865b079b7ab7959b2ae`（标签 / 分支：`v3.4-strain-tier-ready`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261209_direct_prescreen_and_overlap_priority/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：只读底座数据正被旧仓共享软链或在跑作业 `PID 3986305` 引用，当前原位留存于 `AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261209_direct_prescreen_and_overlap_priority/`，待在跑作业结束后于 Wave 2 整树迁入 `FragStitch/runs/`。

## 一、实验目的

在固定 0.40 Å 重叠阈值下执行 2×3 析因对照（刚体预筛 × 重叠优先）并完成全 14 靶 21 任务配对 AF3 验证。

## 二、核心结论

关键正向+诊断结论：长肽纯重叠 AF3 命中 74.9%（134/179）远高于高应变直连 12.6%，揭示高应变挤占缺陷；同时为 `20261211` 提供 469 条 `prepare` 软链底座（待 Wave 2 迁入）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261209_checkpoint1_cpu/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint1_cpu/CHECKPOINT1_REPORT.md)
- [20261209_checkpoint1_cpu/CHECKPOINT1_REPORT_with_5fml.md](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint1_cpu/CHECKPOINT1_REPORT_with_5fml.md)
- [20261209_checkpoint1_cpu/target_summary.csv](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint1_cpu/target_summary.csv)
- [20261209_checkpoint1_cpu/target_summary_with_5fml.csv](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint1_cpu/target_summary_with_5fml.csv)
- [20261209_checkpoint2_af3_strict/CHECKPOINT2_REPORT.md](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint2_af3_strict/CHECKPOINT2_REPORT.md)
- [20261209_checkpoint2_af3_strict/backfill_short4/backfill_summary.json](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint2_af3_strict/backfill_short4/backfill_summary.json)
- [20261209_checkpoint2_af3_strict/target_summary.csv](../../../final/historical_reports/20261209_direct_prescreen_and_overlap_priority/20261209_checkpoint2_af3_strict/target_summary.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `cp1_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261209_direct_prescreen_and_overlap_priority/run_checkpoint1_cpu.py` |
| `cp2_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261209_direct_prescreen_and_overlap_priority/run_checkpoint2_af3.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261209_direct_prescreen_and_overlap_priority/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage cp1_cpu --run-id repro_001 -- --help
```
