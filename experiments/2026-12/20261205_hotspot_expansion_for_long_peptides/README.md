# [已结案] 长肽 8 Å 外圈扩热点先导与外圈片段底座

- **实验 ID**：`20261205_hotspot_expansion_for_long_peptides`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：只读底座数据正被旧仓共享软链或在跑作业 `PID 3986305` 引用，当前原位留存于 `AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/`，待在跑作业结束后于 Wave 2 整树迁入 `FragStitch/runs/`。

## 一、实验目的

在 3PLU/2CNY 等长肽靶上显式扩展 5–8 Å 外圈热点（H8 = H5 ∪ Outer_5_8），验证候选池放量并核查 11 靶外圈漏斗。

## 二、核心结论

正向证据与共享底座：扩热点使 3plu 候选由 0 升至 87、2cny 由 217 升至 855；其 `recovered_outer_8mer/` 被 `shared/fragments/` 软链引用（待 Wave 2 随共享资产一起迁入 `FragStitch/runs/`）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_hotspot_baseline_audit/PLAN01_STEP0_REPORT.md](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_hotspot_baseline_audit/PLAN01_STEP0_REPORT.md)
- [20261205_hotspot_baseline_audit/plan01_step0_11targets_summary.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_hotspot_baseline_audit/plan01_step0_11targets_summary.json)
- [20261205_hotspot_baseline_audit/plan01_step0_11targets_table.csv](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_hotspot_baseline_audit/plan01_step0_11targets_table.csv)
- [20261205_run1/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/CHECKPOINT1_REPORT.md)
- [20261205_run1/README.md](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/README.md)
- [20261205_run1/anchor_summary.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/anchor_summary.json)
- [20261205_run1/checkpoint1_summary.csv](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/checkpoint1_summary.csv)
- [20261205_run1/checkpoint1_summary.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/checkpoint1_summary.json)
- [20261205_run1/generation_summary.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/generation_summary.json)
- [20261205_run1/recovered_outer_8mer/recovery_audit.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/recovered_outer_8mer/recovery_audit.json)
- [20261205_run1/stitch_summary.json](../../../final/historical_reports/20261205_hotspot_expansion_for_long_peptides/20261205_run1/stitch_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `checkpoint1` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/run_checkpoint1.py` |
| `generate_outer` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/generate_outer.py` |
| `summarize` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/summarize.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_hotspot_expansion_for_long_peptides/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage checkpoint1 --run-id repro_001 -- --help
```
