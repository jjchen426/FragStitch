# 环肽参考RFD4 k16：seed42与142合并覆盖率

合并两个已完成的线性5mer生成池，使用相同的24个环肽参考靶点、588个新热点和238个天然界面残基。每热点包含seed42与seed142各100个样本，合计200槽位、117,600个生成结果。原始结构及逐靶点结果直接读取原目录，本目录只保存汇总。

两个来源均已应用相同的完整片段主链几何filter。seed42通过52,536/58,800，seed142通过52,785/58,800，合计通过105,321/117,600。失败样本仍占据原始生成槽位并贡献零覆盖，不补采。

## 图与数据

- [coverage.png](coverage.png) / [coverage.pdf](coverage.pdf)：左侧逐残基覆盖，右侧2–5残基连续窗口覆盖。四个窗口面板纵轴从40%开始，逐残基面板从0%开始。
- [coverage.csv](coverage.csv)：图中均值和标准差，六列，可直接导入GraphPad。
- [endpoints.csv](endpoints.csv)：两个独立100样本池及合并200样本池的完整预算结果，五列。

横轴从0开始，数据点与刻度为每热点生成数10, 20, 30, 50, 75, 100, 125, 150, 175, 200，首个数据点为10，200右侧保留空白，0处不绘制数据点。图形沿用长度比较图的横版布局、统一字体和5mer方形标记。每次从合并的200槽位中均匀无放回抽样，分析seed42–46给出五次嵌套重采样；100样本点来自合并池抽样，不等同于原seed42池。200样本包含两池全部结构，五次结果相同。曲线为靶点等权平均后五次均值，阴影为五次样本标准差。

逐残基使用受体对齐后的N/CA/C/O RMSD严格<1.5 Å；连续窗口使用整窗口骨架RMSD严格<2.5 Å。每个窗口须由同一生成片段命中，再对其覆盖的天然界面残基取并集。相同天然位置跨热点、样本、seed和重叠窗口均只计一次，分母为各靶点完整天然界面残基数。

天然窗口沿原分析保存的N→C顺序及连接关系计算；环肽只沿已记录的连接跨越末端，生成片段保持线性。

| Length | Seed42_100_pct | Seed142_100_pct | Combined_200_pct | Gain_vs_seed42_pp |
| --- | ---: | ---: | ---: | ---: |
| 1 | 65.031 | 67.248 | 71.271 | +6.240 |
| 2 | 80.466 | 83.254 | 84.887 | +4.421 |
| 3 | 76.740 | 75.944 | 79.518 | +2.778 |
| 4 | 66.335 | 70.235 | 72.681 | +6.347 |
| 5 | 48.383 | 55.216 | 57.567 | +9.183 |

Length=1为逐残基，其余为连续窗口长度；各值是界面残基覆盖率。

## 来源与复现

- [seed42](../20261122_cyclic_5mer_bb_ca_tsr_k16_filtered)与[seed142](../20261124_cyclic_5mer_bb_ca_tsr_k16_seed142_filtered)：原过滤后完整结果。
- [分析证据](../../../../../../runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered)：来源清单、五次重采样和图件检查。
- [分析脚本](../../../../../../method_development/rfdscreening/bbscreening_benchmark/scripts/final_analysis/plot_combined_seed_coverage.py)：直接合并已有RMSD数组，不重新拟合、推理或复制结构。

```bash
PYTHONPATH=/home/junjiechen/.agents/skills/nature-figure/scripts \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/final_analysis/plot_combined_seed_coverage.py --reference cyclic
```
