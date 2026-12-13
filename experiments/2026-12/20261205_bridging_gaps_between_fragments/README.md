# [已暂停] 片段间缺口短桥原型可行性（FragPDB，已中止暂停）

- **实验 ID**：`20261205_bridging_gaps_between_fragments`
- **状态**：`paused`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_bridging_gaps_between_fragments/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：原 `runs/` 已中止实验的原始数据已按精简规则清理，结论报告与核心汇总表留存于 `final/historical_reports/20261205_bridging_gaps_between_fragments/`，可通过同目录 `run.py` 复现。

## 一、实验目的

检验使用外部 FragPDB 供体库进行固定端点短桥接的可行性（含 30/30 自重插阳控）。

## 二、核心结论

已中止支线（线性主线暂停引入外部片段库）：原 `runs/` 235 MB 原始产物已按精简规则清理，结论报告与汇总 CSV 完整留存于 `final/historical_reports/`，保留本单一复现入口。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_run1/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/CHECKPOINT1_REPORT.md)
- [20261205_run1/README.md](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/README.md)
- [20261205_run1/checkpoint1_summary.csv](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/checkpoint1_summary.csv)
- [20261205_run1/checkpoint1_summary.json](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/checkpoint1_summary.json)
- [20261205_run1/conclusion.md](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/conclusion.md)
- [20261205_run1/input_summary.json](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/input_summary.json)
- [20261205_run1/library_index_summary.json](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/library_index_summary.json)
- [20261205_run1/recommendation.md](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/recommendation.md)
- [20261205_run1/report_metrics.json](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/report_metrics.json)
- [20261205_run1/tier4_gap_requests_summary.json](../../../final/historical_reports/20261205_bridging_gaps_between_fragments/20261205_run1/tier4_gap_requests_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `checkpoint1` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_bridging_gaps_between_fragments/run_checkpoint1.py` |
| `prepare` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_bridging_gaps_between_fragments/prepare_inputs.py` |
| `audit` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_bridging_gaps_between_fragments/audit.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_bridging_gaps_between_fragments/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage checkpoint1 --run-id repro_001 -- --help
```
