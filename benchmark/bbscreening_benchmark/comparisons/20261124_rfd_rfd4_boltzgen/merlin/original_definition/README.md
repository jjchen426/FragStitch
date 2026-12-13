# 几何过滤后的三组覆盖曲线

`final_analysis/plot_benchmark_comparisons.py`读取已有final的完整NPZ，重新计算模型、TSR和长度三组比较，并补充线性seed42与seed142的独立100样本比较。绘图与重采样复用`20261116_bbscreening/final_analysis/`，生成与调度代码保持原有职责。

2026-11-25线性RFD完整回收后，三模型线性图已更新为67靶点、1,329热点、605个天然界面残基。环肽模型比较仍为24靶点、588热点。seed42+142合并200样本的结果由独立的[plot_combined_seed_coverage.py](../20261116_bbscreening/final_analysis/plot_combined_seed_coverage.py)生成，见[合并结果与复现命令](../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md)。

## Run

```bash
PYTHONPATH=/home/junjiechen/.agents/skills/nature-figure/scripts \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261116_bbscreening/final_analysis/plot_benchmark_comparisons.py
```

每次运行直接读取当前来源，无需复制NPZ或原始结构。程序自动取每张图所有条件的完整靶点交集，核对参考、热点、受体裁剪、100槽位预算和几何阈值，再更新同名PNG、PDF与CSV。图件输出到[final入口](../../../final/rfdscreening/20261124_rfd_rfd4_boltzgen/README.md)，完整来源、排除名单和五次重采样明细写入[对应run](../../../runs/rfdscreening/20261124_rfd_rfd4_boltzgen/)。

## Comparisons

| Directory | Arms | Generated length |
| --- | --- | --- |
| models | RFD、RFD4_k16、BoltzGen | 5mer |
| tsr_k | RFD4_k1、RFD4_k8、RFD4_k16 | 5mer |
| fragment_length | RFD4_k16 | 3、4、5、6、7、8mer |

各图用同一批完整靶点比较采样预算下的界面覆盖。逐残基面板位于左侧跨两行，右侧2×2展示长度2–5的窗口，沿用参考图15.5×6.5英寸横版和统一11 pt文字。图内不增加脚注，纵轴0–100%。导出PNG为300 dpi，PDF保留可编辑文字，CSV为六列。

逐残基严格RMSD<1.5 Å；连续窗口严格整体RMSD<2.5 Å。两类指标均统计天然界面残基并集，跨靶点等权平均。整肽几何失败保留原100槽位并贡献零覆盖。采样点10、20、30、50、75、100采用分析seed42–46的五次嵌套无放回重采样，各曲线共享抽样身份；阴影为五次标准差。3mer没有4/5残基窗口曲线，4mer没有5残基窗口曲线。

## Inputs and updates

来源路径集中定义在`final_analysis/plot_benchmark_comparisons.py::sources()`，全部读取同级`<condition>_filtered/`目录：

- RFD与BoltzGen：`20261116_bbscreening`、`20261117_bbscreening_cyclic`的`benchmark_model_5mer_filtered/`条件。
- RFD4 5mer k1/k8/k16：`20261123_rfd4_hyperparams/<dataset>_5mer_bb_ca_tsr_k<k>_filtered/`。k16为相对软链接，实体位于`20261122_bbscreening_rfd4_hotspot_changed_<dataset>/benchmark_rfd4_5mer_filtered/`；未筛选k16实体为同级`benchmark_rfd4_5mer/`。
- RFD4 3、4、6、7、8mer：`20261122_bbscreening_rfd4_hotspot_changed_<dataset>/benchmark_rfd4_<L>mer_filtered/`的完整合并结果。

每个条件读取一个完整入口；按热点选取新结果与继承结果的步骤由公共合并分析完成。METHOD与RUNS保持现有hyperparams归属，绘图代码继续通过上述FINAL链接读取k16。

RFD、BoltzGen使用当前5 Å且受体SASA>0的热点残基集合。本轮原子选择修订专属于RFD4，未定义新的RFD/BoltzGen替换池。

Merlin任务完成后，先将对应实验定义和完整运行结果迁入method_development与runs；普通运行按现有公共`geometric_filter.py`和`export_final.py --run RUN --filtered --destination FINAL/DATE/CONDITION_filtered`更新来源final；历史混合来源缓存沿用`merge_hotspot_analysis.py`的合并导出函数；最后执行上面唯一绘图命令。该命令只分析和绘图，不启动模型或远程任务。来源final的新增完整靶点会自动进入相应共同队列。

配对/过滤测试与既有比较绘图测试覆盖跨长度窗口、合并来源选择、几何元数据、缺失预算以及六曲线面板。图件的PDF文字、碰撞、渲染后对齐和视觉检查记录保存在run，各子目录不向final导出检查中间文件。

历史几何复算范围、完成记录及恢复工具集中保存在[归档说明](../../../runs/rfdscreening/20261124_rfd_rfd4_boltzgen/_work/geometry_refresh/original_method_README.md)。当前公共复算入口为[refresh_expanded.py](../20261116_bbscreening/final_analysis/refresh_expanded.py)。
