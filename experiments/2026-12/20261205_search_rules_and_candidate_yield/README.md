# [已结案] 搜索动作与 PUCT 静态价值回传受控消融

- **实验 ID**：`20261205_search_rules_and_candidate_yield`
- **状态**：`locked`
- **核心引擎版本**：`37707d833b5ea9b677366fb2610637050793580a`（标签 / 分支：`v3.2-stage1-frozen`；该提交对象已内置于本仓 `engine/`，重跑时经 `git archive` 导出至临时目录，不改动活跃 `engine/`）
- **原脚本来源提交**：`AFscreening@84a4879aa6d0461c27bd4cf241e4da4bae346766`（原路径：`method_development/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/`）
- **Python 环境**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **原始数据处置**：保留全部有用原始结果于 `runs/2026-12/20261205_search_rules_and_candidate_yield/`（Wave 1 已迁入本仓，支持直接读取复算）。

## 一、实验目的

在固定 10K 预算下检验扩窗、双端会合、0.75 硬球、氧扭转及内层 PUCT 静态 Q 值回传对候选产量的独立影响。

## 二、核心结论

有效负结果：全部验证项均为负效应或零增益，永久维持默认关闭（保留原始结果供后续防重复试错）。

更完整的跨实验决策链与对照口径见 [演进与历史结论总表](../../../doc/evolution_and_conclusions.md) 与 [架构与评价口径](../../../doc/architecture_and_metrics.md)。

## 三、归档报告与汇总表（`final/historical_reports/`）

- [20261205_puct_value_ablation/REPORT.md](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_puct_value_ablation/REPORT.md)
- [20261205_puct_value_ablation/e6_checkpoint1_summary.csv](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_puct_value_ablation/e6_checkpoint1_summary.csv)
- [20261205_puct_value_ablation/e6_checkpoint1_summary.json](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_puct_value_ablation/e6_checkpoint1_summary.json)
- [20261205_puct_value_ablation/runner_summary.json](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_puct_value_ablation/runner_summary.json)
- [20261205_search_action_ablations/REPORT.md](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_search_action_ablations/REPORT.md)
- [20261205_search_action_ablations/checkpoint1_summary.csv](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_search_action_ablations/checkpoint1_summary.csv)
- [20261205_search_action_ablations/checkpoint1_summary.json](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_search_action_ablations/checkpoint1_summary.json)
- [20261205_search_action_ablations/runner_summary.json](../../../final/historical_reports/20261205_search_rules_and_candidate_yield/20261205_search_action_ablations/runner_summary.json)

## 四、可复现单一入口（`run.py`）

| 阶段键 (`--stage`) | 归档原始脚本路径（`AFscreening@84a4879`） |
| :--- | :--- |
| `actions_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/actions/run_plan02_cpu.py` |
| `actions_analyze` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/actions/analyze_plan02_checkpoint1.py` |
| `puct_cpu` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/puct/run_plan04_e6_cpu.py` |
| `puct_analyze` | `method_development/rfdscreening/fragment_stitch/experiments/20261205_search_rules_and_candidate_yield/puct/analyze_plan04_e6.py` |

常用命令（新运行自动隔离写入 `runs/2026-12/20261205_search_rules_and_candidate_yield/<run_id>/`，拒绝覆盖已有运行或写入 `final/`）：

```bash
# 查看完整版本与阶段元信息
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --info

# 离线核验固定引擎提交与原脚本对象是否齐全
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --dry-run

# 在独立新运行目录复现指定阶段（示例）
/home/junjiechen/miniforge3/envs/foundry/bin/python run.py --stage actions_cpu --run-id repro_001 -- --help
```
