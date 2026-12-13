# [已结案] 上游重构阶段 B：分型最小直连数 DP 软导航（B1）与修剪根（B2）单变量对照

- **实验 ID**：`20261210_typed_dp_navigation_and_trimmed_roots`
- **状态**：`locked`
- **核心引擎版本**：`f65d6d49299f975fab89eb0bcbef9f06d01ba339`（标签 / 分支：`feat/upstream-graph-corridor-refactor@f65d6d4 (B1=8c8d8a6)`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261210_typed_dp_navigation_and_trimmed_roots/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留有用原始结果（`20261210_b1_cpu`、`20261210_b2_v2_cpu`、`20261210_checkpoint1_af3`）于 `runs/2026-12/20261210_typed_dp_navigation_and_trimmed_roots/`；已清理未提交错误首轮 `20261210_b2_cpu/`（94 MB），其报告保留于 `final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/`。

## 一、实验目的

串行开展两项单变量对照：B1 紧/宽双层分型 DP 软导航与 B2 单源重叠活性修剪根。

## 二、核心结论

B1 正向保留作搜索基座；B2-v2 有效负结果维持默认 `off`（保留 `b1_cpu`、`b2_v2_cpu`、`checkpoint1_af3` 原始数据；未提交的错误首轮 `20261210_b2_cpu/` 94 MB 原数据已清理，其报告沉淀至 `final/historical_reports/`）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261210_b1_cpu/STAGE_B1_REPORT.md](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b1_cpu/STAGE_B1_REPORT.md)
- [20261210_b1_cpu/summary_b1_grouped.json](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b1_cpu/summary_b1_grouped.json)
- [20261210_b2_cpu/STAGE_B2_REPORT.md](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b2_cpu/STAGE_B2_REPORT.md)
- [20261210_b2_cpu/summary_b2_grouped.json](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b2_cpu/summary_b2_grouped.json)
- [20261210_b2_v2_cpu/STAGE_B2_V2_REPORT.md](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b2_v2_cpu/STAGE_B2_V2_REPORT.md)
- [20261210_b2_v2_cpu/summary_b2_grouped.json](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_b2_v2_cpu/summary_b2_grouped.json)
- [20261210_checkpoint1_af3/CHECKPOINT1_AF3_REPORT.md](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_checkpoint1_af3/CHECKPOINT1_AF3_REPORT.md)
- [20261210_checkpoint1_af3/summary_checkpoint1_grouped.json](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_checkpoint1_af3/summary_checkpoint1_grouped.json)
- [20261210_checkpoint1_af3/target_summary.csv](../../../final/historical_reports/20261210_typed_dp_navigation_and_trimmed_roots/20261210_checkpoint1_af3/target_summary.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `b1_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_typed_dp_navigation_and_trimmed_roots/run_stage_b1_benchmark.py` |
| `b2_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_typed_dp_navigation_and_trimmed_roots/run_stage_b2_benchmark.py` |
| `cp1_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_typed_dp_navigation_and_trimmed_roots/run_stage_b_cp1_af3.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261210_typed_dp_navigation_and_trimmed_roots/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage b1_cpu --run-id repro_001 -- --help
```
