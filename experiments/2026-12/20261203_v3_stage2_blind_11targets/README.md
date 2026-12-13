# [已结案] V3 冻结基线 11 靶留出盲测（Stage-2 10K 零调参验收）

- **实验 ID**：`20261203_v3_stage2_blind_11targets`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261203_v3_stage2_blind_11targets/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261203_v3_stage2_blind_11targets/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

零调参迁至独立留出 Stage-2 11 靶标，以 10K 预算验收冻结 V3.2 核心引擎的跨靶点泛化表现。

## 二、核心结论

正向关键里程碑：10K 预算取得全板 31.82% Hit@100 / 23.09% High@100，L6–14 主面板 9/9 靶命中（38.78% Hit），L18–19 仅 1/200 确立长肽攻关方向。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261203_run1/checkpoint1_plan27_summary.json](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/checkpoint1_plan27_summary.json)
- [20261203_run1/prepare_stage2_inputs_summary.json](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/prepare_stage2_inputs_summary.json)
- [20261203_run1/results_plan27_stage2/wave_b_incomplete.csv](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/results_plan27_stage2/wave_b_incomplete.csv)
- [20261203_run1/results_plan27_stage2/wave_b_per_target.csv](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/results_plan27_stage2/wave_b_per_target.csv)
- [20261203_run1/results_plan27_stage2/wave_b_scope_summary.csv](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/results_plan27_stage2/wave_b_scope_summary.csv)
- [20261203_run1/results_plan27_stage2/wave_b_summary.json](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/results_plan27_stage2/wave_b_summary.json)
- [20261203_run1/search_stage2_audit.json](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/search_stage2_audit.json)
- [20261203_run1/search_stage2_summary.json](../../../final/historical_reports/20261203_v3_stage2_blind_11targets/20261203_run1/search_stage2_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| — | 无独立驱动脚本（直接调用固定版本引擎 CLI） |

常用命令（新运行自动隔离写入 `runs/2026-12/20261203_v3_stage2_blind_11targets/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage default --run-id repro_001 -- --help
```
