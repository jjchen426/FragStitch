# [已结案] 6–19 aa 55 靶跨长度来源池建设与 14 靶初步 AF3 验证

- **实验 ID**：`20261208_af3_validation_across_peptide_lengths`
- **状态**：`locked`
- **核心引擎版本**：`a322c96b306c6e2e93c6525d2f3f76db464db5ac`（标签 / 分支：`v3.3-rama-score-ready`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：只读底座数据正被旧仓共享软链或在跑作业 `PID 3986305` 引用，当前原位留存于 `AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/`，待在跑作业结束后于 Wave 2 整树迁入 `FragStitch/runs/`。

## 一、实验目的

建成 6–19 aa 55 靶 / 44 家族干净 RFD4 8-mer 来源池（补采缺失长度与外圈热点）并完成 14 靶 21 任务初步 AF3 验证。

## 二、核心结论

核心正向资产与只读底座：产出 55 靶干净来源池（`shared/fragments/` 含 41,300 条软链指向本目录运行体，待 Wave 2 随共享资产一起迁入 `FragStitch/runs/`）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261208_mainline_a_precheck/REPORT.md](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_mainline_a_precheck/REPORT.md)
- [20261208_mainline_a_precheck/per_target_precheck.csv](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_mainline_a_precheck/per_target_precheck.csv)
- [20261208_mainline_a_precheck/summary.json](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_mainline_a_precheck/summary.json)
- [20261208_rfd4_outer8a_4uqy_4dg3/summary.json](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_outer8a_4uqy_4dg3/summary.json)
- [20261208_rfd4_outer8a_5fml/summary.json](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_outer8a_5fml/summary.json)
- [20261208_rfd4_regen_missing_lengths/STAGE1_REPORT.md](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_regen_missing_lengths/STAGE1_REPORT.md)
- [20261208_rfd4_regen_missing_lengths/generation_summary.json](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_regen_missing_lengths/generation_summary.json)
- [20261208_stitch_l6_19_rep14/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_stitch_l6_19_rep14/CHECKPOINT1_REPORT.md)
- [20261208_stitch_l6_19_rep14/CHECKPOINT2_REPORT.md](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_stitch_l6_19_rep14/CHECKPOINT2_REPORT.md)
- [20261208_stitch_l6_19_rep14/checkpoint1_target_summary.csv](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_stitch_l6_19_rep14/checkpoint1_target_summary.csv)
- [20261208_stitch_l6_19_rep14/checkpoint2_target_summary.csv](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_stitch_l6_19_rep14/checkpoint2_target_summary.csv)
- [20261208_stitch_l6_19_rep14/missing_af3_manifest.json](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/20261208_stitch_l6_19_rep14/missing_af3_manifest.json)
- 其余 `2` 份汇总表与阶段报告见 [final/historical_reports/20261208_af3_validation_across_peptide_lengths/](../../../final/historical_reports/20261208_af3_validation_across_peptide_lengths/)。

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `precheck` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/stage0_mainline_a_precheck.py` |
| `regen_missing` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/stage1_generate_rfd4_missing_lengths.py` |
| `outer_5fml` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/run_rfd4_outer8a_5fml.py` |
| `outer_4uqy_4dg3` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/run_rfd4_outer8a_4uqy_4dg3.py` |
| `stitch_rep14` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/stage2_stitch_l6_19_rep14.py` |
| `af3_rep14` | `method_development/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/stage3_af3_and_eval_l6_19_rep14.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261208_af3_validation_across_peptide_lengths/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage stitch_rep14 --run-id repro_001 -- --help
```
