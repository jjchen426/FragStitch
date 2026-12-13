# [已结案] 局部扩散精修 vs 原始拼接骨架配对消融

- **实验 ID**：`20261205_partial_diffusion_vs_original_backbones`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_partial_diffusion_vs_original_backbones/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_partial_diffusion_vs_original_backbones/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

检验 RFD4 局部扩散精修对同一批长肽拼接骨架的几何与 AF3 命中挽救效果。

## 二、核心结论

有效负结果：长肽骨架命中维持 3 → 3 零挽救，淘汰 RFD4 局部扩散后精修路径（保留原始结果）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_run1/af3_missing_manifest.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/af3_missing_manifest.json)
- [20261205_run1/af3_run_summary.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/af3_run_summary.json)
- [20261205_run1/inputs/input_validation_report.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/inputs/input_validation_report.json)
- [20261205_run1/inputs/parents_manifest.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/inputs/parents_manifest.json)
- [20261205_run1/partial_generation_summary.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/partial_generation_summary.json)
- [20261205_run1/per_target_cell_summary.csv](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/per_target_cell_summary.csv)
- [20261205_run1/plan03_summary.json](../../../final/historical_reports/20261205_partial_diffusion_vs_original_backbones/20261205_run1/plan03_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `run_partial` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_partial_diffusion_vs_original_backbones/run_partial_and_audit.py` |
| `build_inputs` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_partial_diffusion_vs_original_backbones/build_inputs.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_partial_diffusion_vs_original_backbones/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage run_partial --run-id repro_001 -- --help
```
