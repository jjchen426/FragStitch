# [已结案] 脱耦纯物理骨架评价标定、6–19 aa 5 种子达标与多设计器验证（阶段 1–4B）

- **实验 ID**：`20261211_decoupled_backbone_evaluation_and_calibration`
- **状态**：`locked`
- **核心引擎版本**：`da0a8179cbb22d52212aff6eca73688f7082d655`（标签 / 分支：`archive/fragment-stitch-v3-1211-20261212`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：只读底座数据正被旧仓共享软链或在跑作业 `PID 3986305` 引用，当前原位留存于 `AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/`，待在跑作业结束后于 Wave 2 整树迁入 `FragStitch/runs/`。

## 一、实验目的

建立脱离 AF3 的纯物理 6 项骨架评价指标，完成 A+guard 局部精修、v2_rigid_body 5 种子达标、全 14 靶等预算 Direct 100H 对齐与阶段 4A/4B 多设计器验证，并准备 Cao 2022 13 位点清单。

## 二、核心结论

现役前代完整基线（`archive/fragment-stitch-v3-1211-20261212`）：全 14 长度达标，确立 `Geom_OK`/`Interface_OK`/`full_070` 物理门控（`0/14` 临界反例验证）与 `L6–9 balanced_roots` 负结论；当前仍在被在跑作业 PID `3986305` 只读消费，待作业结束后于 Wave 2 整树迁入 `FragStitch/runs/`。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261211_stage1_cpu/STAGE1_REPORT.md](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage1_cpu/STAGE1_REPORT.md)
- [20261211_stage1_cpu/stage1_novelty_vs_direct_9targets.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage1_cpu/stage1_novelty_vs_direct_9targets.csv)
- [20261211_stage1_cpu/stage1_novelty_vs_direct_9targets_locked_ncac124.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage1_cpu/stage1_novelty_vs_direct_9targets_locked_ncac124.csv)
- [20261211_stage1_cpu/stage1_summary.json](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage1_cpu/stage1_summary.json)
- [20261211_stage2a_local_closure_cpu/STAGE2A_REPORT.md](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2a_local_closure_cpu/STAGE2A_REPORT.md)
- [20261211_stage2a_local_closure_cpu/stage2a_novelty_9targets.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2a_local_closure_cpu/stage2a_novelty_9targets.csv)
- [20261211_stage2a_local_closure_cpu/stage2a_per_task_summary.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2a_local_closure_cpu/stage2a_per_task_summary.csv)
- [20261211_stage2a_local_closure_cpu/stage2a_summary.json](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2a_local_closure_cpu/stage2a_summary.json)
- [20261211_stage2b_rigid_body_and_5seed_cpu/STAGE2B_REPORT.md](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2b_rigid_body_and_5seed_cpu/STAGE2B_REPORT.md)
- [20261211_stage2b_rigid_body_and_5seed_cpu/step1_v2_rigid_body_seed42/stage2b_v2_novelty_9targets.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2b_rigid_body_and_5seed_cpu/step1_v2_rigid_body_seed42/stage2b_v2_novelty_9targets.csv)
- [20261211_stage2b_rigid_body_and_5seed_cpu/step1_v2_rigid_body_seed42/stage2b_v2_summary.json](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2b_rigid_body_and_5seed_cpu/step1_v2_rigid_body_seed42/stage2b_v2_summary.json)
- [20261211_stage2b_rigid_body_and_5seed_cpu/step2_5seed_confirm_v2_rigid_body/stage2b_5seed_novelty_9targets.csv](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2b_rigid_body_and_5seed_cpu/step2_5seed_confirm_v2_rigid_body/stage2b_5seed_novelty_9targets.csv)
- 其余 `19` 份汇总表与阶段报告见 [final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/](../../../final/historical_reports/20261211_decoupled_backbone_evaluation_and_calibration/)。

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `stage1` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage1_calibration_and_replay.py` |
| `stage2a` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage2a_local_closure.py` |
| `stage2b` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage2b_rigid_body.py` |
| `stage2b_5seed` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage2b_5seed_confirm.py` |
| `stage2c` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage2c_source_anchored_closure.py` |
| `stage3_scaling` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage3_budget_scaling.py` |
| `direct5_backfill` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_backfill_direct5_100h.py` |
| `l6_9_comp` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_l6_9_fair_competition.py` |
| `stage4a_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage4_designability_af3.py` |
| `stage4b_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_stage4b_production_ranking_and_designers.py` |
| `cao2022_prep` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/prepare_cao2022_denovo_bundle.py` |
| `cao2022_apo_check` | `method_development/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/run_cao2022_apo_af3_check.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261211_decoupled_backbone_evaluation_and_calibration/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage stage1 --run-id repro_001 -- --help
```
