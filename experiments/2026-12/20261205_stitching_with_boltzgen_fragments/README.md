# [已结案] BoltzGen 跨生成器片段迁移先导

- **实验 ID**：`20261205_stitching_with_boltzgen_fragments`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_with_boltzgen_fragments/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_stitching_with_boltzgen_fragments/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

在 3 个预选靶上将上游片段库由 RFD4 替换为 BoltzGen，验证冻结 V3 拼接算法的跨生成器迁移能力。

## 二、核心结论

正向证据：流程可无改动承接 BoltzGen 片段并产出有效 AF3 命中，验证拼接核与上游生成器解耦。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_run1/README.md](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/README.md)
- [20261205_run1/checkpoint1_summary.csv](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/checkpoint1_summary.csv)
- [20261205_run1/checkpoint1_summary.json](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/checkpoint1_summary.json)
- [20261205_run1/checkpoint2_af3_summary.csv](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/checkpoint2_af3_summary.csv)
- [20261205_run1/checkpoint2_af3_summary.json](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/checkpoint2_af3_summary.json)
- [20261205_run1/dry_run_report.json](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/dry_run_report.json)
- [20261205_run1/generation_summary.json](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/generation_summary.json)
- [20261205_run1/specs/e8_specs_manifest.json](../../../final/historical_reports/20261205_stitching_with_boltzgen_fragments/20261205_run1/specs/e8_specs_manifest.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `stitch` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_with_boltzgen_fragments/run_e8_boltzgen.py` |
| `af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_stitching_with_boltzgen_fragments/run_e8_af3.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_stitching_with_boltzgen_fragments/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage stitch --run-id repro_001 -- --help
```
