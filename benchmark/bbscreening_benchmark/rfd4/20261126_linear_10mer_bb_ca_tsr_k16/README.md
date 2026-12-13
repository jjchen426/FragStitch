# 20261126_linear_10mer_bb_ca_tsr_k16

使用完整当前热点表：67 个靶点、1329 个热点，每热点 100 个样本，seed 42，bb_ca.tsr_k=16，生成长度 10。其余科学参数沿用对应 8mer k16 配置。共享输入仅重定位路径，保留原始结构、热点顺序及原子条件。

本任务运行至 analysis，骨架覆盖分析保存在运行目录；final 由用户单独控制。Merlin 使用独立 8 卡实例，同一数据集先运行 9mer 再运行 10mer，并在终态 HDFS 归档验证完成后退出。配置中的本机 GPU 数为 6，部署时按 8 卡实例解析运行参数。
## Merlin 运行记录

实例 `22cb9dc83a17295e`；平台规格为 8×A10080GB，节点实卡为 8×A800-SXM4-80GB；顺序为 9mer → 10mer。配置、完整输入和运行依赖已上传 HDFS，平台提交时间为 2026-11-26 15:14（Asia/Shanghai）。

部署包：`hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/deployments/20261126_rfd4_k16_lengths`。运行阶段归档：`hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/stage_archives/20261126_bbscreening_rfd4_tsr_k16_linear_lengths/run_10mer/22cb9dc83a17295e/`。实际归档对象以实例内 observer 的状态文件为准。

共享提交记录：`runs/rfdscreening/bbscreening_benchmark/shared/20261126_rfd4_lengths/merlin_runs.json`。

## junjiechen 恢复与 final 复现

Merlin 原任务于 2026-11-27T15:39:26+08:00 完成；全部 125 个 HDFS 归档已按顺序恢复，输入、热点、每热点 0–99 样本槽位及结构路径检查通过。共 67 个靶点、1329 个热点、132900 个样本。`restoration.json` 与实例配置保存在本目录 `merlin/22cb9dc83a17295e/`；完整历史代码与逐任务 `run_records` 快照保留于 Git 提交 `0c31f358e`。

本次 final 已按完整受体 `0.70` VDW 碰撞口径（2026-12-08）刷新导出，权威通过/不合格计数以 [filter_summary.csv](../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261126_linear_10mer_bb_ca_tsr_k16_filtered/filter_summary.csv) 为准（不合格样本保留原预算分母并贡献零覆盖；`0.70` 前旧口径归档于 `legacy_pre070/`）。raw 与 filtered 的 PNG/PDF 已通过字体和碰撞检查。

运行入口 run.sh 仍执行至 analysis。需要手动重建本次 final 时：

```bash
cd /home/junjiechen/work/AFscreening
af_python=/home/junjiechen/miniforge3/envs/chembio/bin/python
af_scripts=method_development/rfdscreening/bbscreening_benchmark/scripts
af_run=runs/rfdscreening/bbscreening_benchmark/rfd4/20261126_linear_10mer_bb_ca_tsr_k16
af_final=final/rfdscreening/bbscreening_benchmark/rfd4/20261126_linear_10mer_bb_ca_tsr_k16
"$af_python" "$af_scripts/benchmark_model/export_final.py" --run "$af_run" --recompute --workers 8 --destination "$af_final"
"$af_python" "$af_scripts/benchmark_model/geometric_filter.py" "$af_run" --model rfd4 --workers 8
"$af_python" "$af_scripts/benchmark_model/export_final.py" --run "$af_run" --filtered --destination "${af_final}_filtered"
"$af_python" "$af_scripts/final_analysis/plot_final_coverage.py" --input "$af_final" --work-dir "$af_run/_work/figure_analysis/raw"
"$af_python" "$af_scripts/final_analysis/plot_final_coverage.py" --input "${af_final}_filtered" --work-dir "$af_run/_work/figure_analysis/filtered"
```

生成与分析参数、完整性记录及当前文件路径核对时间：2026-11-27T19:26:38+0800。
