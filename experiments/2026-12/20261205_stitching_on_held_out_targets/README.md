# [已暂停] 历史 44 靶独立 CPU 拼接记录（已中止，干净子集已并入 55 靶池）

- **实验 ID**：`20261205_stitching_on_held_out_targets`
- **状态**：`paused`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_on_held_out_targets/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：原 `runs/` 已中止实验的原始数据已按精简规则清理，结论报告与核心汇总表留存于 `final/historical_reports/20261205_stitching_on_held_out_targets/`，可通过同目录 `run.py` 复现。

## 一、实验目的

早期 44 靶留出池独立 CPU 拼接与单靶 Direct 摸底记录（未跑完整 AF3 终表）。

## 二、核心结论

已中止且被替代（干净线性子集已并入 `20261208` 55 靶干净来源池）：原 `runs/` 7.6 MB 原始产物已清理，汇总清单与 CSV 留存于 `final/historical_reports/`，保留本单一复现入口。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_run1/e9_44holdout_manifest.json](../../../final/historical_reports/20261205_stitching_on_held_out_targets/20261205_run1/e9_44holdout_manifest.json)
- [20261205_run1/e9_44holdout_summary.csv](../../../final/historical_reports/20261205_stitching_on_held_out_targets/20261205_run1/e9_44holdout_summary.csv)
- [20261205_run1/prepared/direct_hotspots_manifest.json](../../../final/historical_reports/20261205_stitching_on_held_out_targets/20261205_run1/prepared/direct_hotspots_manifest.json)
- [20261205_run1/prepared/dpep_targets_manifest.json](../../../final/historical_reports/20261205_stitching_on_held_out_targets/20261205_run1/prepared/dpep_targets_manifest.json)
- [20261205_run1/stitch_summary.json](../../../final/historical_reports/20261205_stitching_on_held_out_targets/20261205_run1/stitch_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `holdout` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_on_held_out_targets/run_e9_holdout.py` |
| `inventory` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_on_held_out_targets/build_e9_inventory.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_stitching_on_held_out_targets/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage holdout --run-id repro_001 -- --help
```
