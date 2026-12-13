# [已结案] 采样预算缩放与 50+50 混合方法互补验证

- **实验 ID**：`20261205_sampling_budget_and_method_mix`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_sampling_budget_and_method_mix/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_sampling_budget_and_method_mix/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

评估 50/100/200 槽预算缩放曲线，并补齐 42 条 AF3 检验拼接与 Direct 50+50 混合在终态空间的互补性。

## 二、核心结论

正向证据：50+50 混合在终态空间净增 +6 个互异命中簇，证实拼接与 Direct 互补价值。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_budget_baseline_audit/PLAN03_BASELINE_REPORT.md](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_baseline_audit/PLAN03_BASELINE_REPORT.md)
- [20261205_budget_baseline_audit/plan03_e0_e10_summary.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_baseline_audit/plan03_e0_e10_summary.json)
- [20261205_budget_baseline_audit/plan03_e0_per_target_audit.csv](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_baseline_audit/plan03_e0_per_target_audit.csv)
- [20261205_budget_baseline_audit/plan03_e10_50plus50_audit.csv](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_baseline_audit/plan03_e10_50plus50_audit.csv)
- [20261205_budget_scaling/REPORT.md](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/REPORT.md)
- [20261205_budget_scaling/af3_missing_manifest.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/af3_missing_manifest.json)
- [20261205_budget_scaling/e10_scaling_summary.csv](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/e10_scaling_summary.csv)
- [20261205_budget_scaling/e10_scaling_summary.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/e10_scaling_summary.json)
- [20261205_budget_scaling/generation_200h_summary.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/generation_200h_summary.json)
- [20261205_budget_scaling/prepared/dpep_targets_manifest.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/prepared/dpep_targets_manifest.json)
- [20261205_budget_scaling/stitch_summary.json](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_budget_scaling/stitch_summary.json)
- [20261205_hybrid_50plus50_completion/REPORT.md](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/20261205_hybrid_50plus50_completion/REPORT.md)
- 其余 `5` 份汇总表与阶段报告见 [final/historical_reports/20261205_sampling_budget_and_method_mix/](../../../final/historical_reports/20261205_sampling_budget_and_method_mix/)。

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `scaling` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_sampling_budget_and_method_mix/run_e10_scaling.py` |
| `complete_50plus50` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_sampling_budget_and_method_mix/complete_e10.py` |
| `plot` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_sampling_budget_and_method_mix/render_plot.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_sampling_budget_and_method_mix/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage scaling --run-id repro_001 -- --help
```
