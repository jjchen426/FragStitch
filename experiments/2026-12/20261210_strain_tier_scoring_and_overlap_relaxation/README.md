# [已结案] 应变分层打分治理与重叠阈值放宽及刚性核心准入对照

- **实验 ID**：`20261210_strain_tier_scoring_and_overlap_relaxation`
- **状态**：`locked`
- **核心引擎版本**：`653849a8199bfaa59f045865b079b7ab7959b2ae`（标签 / 分支：`v3.4-strain-tier-ready`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261210_strain_tier_scoring_and_overlap_relaxation/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261210_strain_tier_scoring_and_overlap_relaxation/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

验证打分层直接接缝应变分层 15/30 分配，以及 0.40→0.70 Å 重叠放宽与刚性核心准入（全 18 组 7,363 条 AF3）。

## 二、核心结论

应变分层 15/30 在 8/8 拼接池一致获正收益并合入 `main@653849a`；全受体重叠放宽为有效负结果维持默认 0.40 Å；证实刚性核心侧链重排挽救高质量达 92%–94%。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261210_checkpoint1_cpu/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint1_cpu/CHECKPOINT1_REPORT.md)
- [20261210_checkpoint1_cpu/MOD1_REPORT.md](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint1_cpu/MOD1_REPORT.md)
- [20261210_checkpoint1_cpu/mod1_summary.csv](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint1_cpu/mod1_summary.csv)
- [20261210_checkpoint1_cpu/mod2_target_summary.csv](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint1_cpu/mod2_target_summary.csv)
- [20261210_checkpoint2_af3/CHECKPOINT2_REPORT.md](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint2_af3/CHECKPOINT2_REPORT.md)
- [20261210_checkpoint2_af3/mod1_target_summary.csv](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint2_af3/mod1_target_summary.csv)
- [20261210_checkpoint2_af3/mod2_target_summary.csv](../../../final/historical_reports/20261210_strain_tier_scoring_and_overlap_relaxation/20261210_checkpoint2_af3/mod2_target_summary.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `cp1_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_strain_tier_scoring_and_overlap_relaxation/run_exp2_cpu.py` |
| `cp2_af3` | `method_development/rfdscreening/fragment_stitch/experiments/20261210_strain_tier_scoring_and_overlap_relaxation/run_exp2_cp2_af3.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261210_strain_tier_scoring_and_overlap_relaxation/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage cp1_cpu --run-id repro_001 -- --help
```
