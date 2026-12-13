# [已结案] Ramachandran 二面角约束单变量对照（打分层硬排除 + 拼接阶段软引导）

- **实验 ID**：`20261208_score_layer_rama_filter`
- **状态**：`locked`
- **核心引擎版本**：`a322c96b306c6e2e93c6525d2f3f76db464db5ac`（标签 / 分支：`v3.3-rama-score-ready`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261208_score_layer_rama_filter/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261208_score_layer_rama_filter/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

阶段一验证打分层 Rosetta `REF2015_fd` 硬排除；阶段二验证拼接阶段 `Union19` 序列无关软引导与剪枝。

## 二、核心结论

阶段一正向合入（异常 196→0、Hit 416→416、`<60°` 保真 Hit +7）；阶段二有效负结果（`0.50 Å` 球内救回 0/145 正 φ 孤岛，封账停用）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261208_run1/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/CHECKPOINT1_REPORT.md)
- [20261208_run1/CHECKPOINT2A_CACHED_REPORT.md](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/CHECKPOINT2A_CACHED_REPORT.md)
- [20261208_run1/CHECKPOINT2_REPORT.md](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/CHECKPOINT2_REPORT.md)
- [20261208_run1/af3_missing_manifest.json](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/af3_missing_manifest.json)
- [20261208_run1/checkpoint2_summary.json](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/checkpoint2_summary.json)
- [20261208_run1/checkpoint2_target_summary.csv](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/checkpoint2_target_summary.csv)
- [20261208_run1/checkpoint2a_cached_summary.json](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/checkpoint2a_cached_summary.json)
- [20261208_run1/checkpoint2a_cached_target_summary.csv](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/checkpoint2a_cached_target_summary.csv)
- [20261208_run1/target_summary.csv](../../../final/historical_reports/20261208_score_layer_rama_filter/20261208_run1/target_summary.csv)
- [20261209_stitch_rama_guidance/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261208_score_layer_rama_filter/20261209_stitch_rama_guidance/CHECKPOINT1_REPORT.md)
- [20261209_stitch_rama_guidance/target_summary.csv](../../../final/historical_reports/20261208_score_layer_rama_filter/20261209_stitch_rama_guidance/target_summary.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `phase1_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_score_layer_rama_filter/run_checkpoint1_score_rama.py` |
| `phase1_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_score_layer_rama_filter/run_checkpoint2_af3_and_torsion.py` |
| `phase2_stitch_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_score_layer_rama_filter/run_phase2_checkpoint1_stitch_rama.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261208_score_layer_rama_filter/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage phase1_cpu --run-id repro_001 -- --help
```
