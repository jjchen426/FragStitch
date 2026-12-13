# [已结案] Direct RFD4 固定预算基线（每靶 1,000 次生成对照）

- **实验 ID**：`20261201_direct_rfd4_fixed_budget`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261201_direct_rfd4_fixed_budget/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261201_direct_rfd4_fixed_budget/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

在固定每靶 1,000 次直接生成预算下建立线性多肽 Direct RFD4 基线轨迹与汇总指标，作为后续等预算对照底座。

## 二、核心结论

正向基线数据：建成 23 靶固定 1,000 次 Direct RFD4 生成轨迹与指标表，为后续等预算 `100H` 对照提供底座。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261201_fixed1000/REPORT.md](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/REPORT.md)
- [20261201_fixed1000/af3_run_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/af3_run_summary.json)
- [20261201_fixed1000/dpep_targets_manifest.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/dpep_targets_manifest.json)
- [20261201_fixed1000/generation_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/generation_summary.json)
- [20261201_fixed1000/independent_audit.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/independent_audit.json)
- [20261201_fixed1000/inputs_manifest.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/inputs_manifest.json)
- [20261201_fixed1000/macro_comparison.csv](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/macro_comparison.csv)
- [20261201_fixed1000/per_target_comparison.csv](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/per_target_comparison.csv)
- [20261201_fixed1000/preflight/batch_10_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/preflight/batch_10_summary.json)
- [20261201_fixed1000/preflight/batch_20_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/preflight/batch_20_summary.json)
- [20261201_fixed1000/preflight_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/preflight_summary.json)
- [20261201_fixed1000/recovery_summary.json](../../../final/historical_reports/20261201_direct_rfd4_fixed_budget/20261201_fixed1000/recovery_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `audit_test` | `method_development/rfdscreening/fragment_stitch/experiments/20261201_direct_rfd4_fixed_budget/test_audit.py` |
| `hotspots_test` | `method_development/rfdscreening/fragment_stitch/experiments/20261201_direct_rfd4_fixed_budget/test_hotspots.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261201_direct_rfd4_fixed_budget/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage audit_test --run-id repro_001 -- --help
```
