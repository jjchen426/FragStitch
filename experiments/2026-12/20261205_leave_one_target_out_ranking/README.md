# [已结案] 23 靶按家族留一零样本排序核查

- **实验 ID**：`20261205_leave_one_target_out_ranking`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_leave_one_target_out_ranking/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_leave_one_target_out_ranking/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

在 23 靶上按靶标家族留一交叉验证三特征替换排序模型对固定名额 P@20 的影响。

## 二、核心结论

有效负结果：三特征替换令核心 19 靶 P@20 下降 -14.21 pp，维持首轮纯骨架排序 `S_BB_soft`（其旧 `rama8000-*.data` 已由引擎内置 `rama_ref2015.npz` 替代）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_run1/CHECKPOINT1_REPORT.md](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/CHECKPOINT1_REPORT.md)
- [20261205_run1/af3_budget_by_target.csv](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/af3_budget_by_target.csv)
- [20261205_run1/baseline_comparison.csv](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/baseline_comparison.csv)
- [20261205_run1/checkpoint1_summary.json](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/checkpoint1_summary.json)
- [20261205_run1/cv_metrics.csv](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/cv_metrics.csv)
- [20261205_run1/failed_cache_audit_run.json](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/failed_cache_audit_run.json)
- [20261205_run1/pool_audit.csv](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/pool_audit.csv)
- [20261205_run1/top20_union_audit.csv](../../../final/historical_reports/20261205_leave_one_target_out_ranking/20261205_run1/top20_union_audit.csv)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `checkpoint1` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_leave_one_target_out_ranking/run_checkpoint1.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_leave_one_target_out_ranking/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage checkpoint1 --run-id repro_001 -- --help
```
