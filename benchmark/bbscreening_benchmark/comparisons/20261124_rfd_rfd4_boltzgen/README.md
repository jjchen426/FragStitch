# 20261124_rfd_rfd4_boltzgen

`config.yaml`明确保存本组比较的现有来源、分组和结果位置；`run.sh`调用公共分析，直接读取完整筛选缓存并生成正式图表。比较条件、预算、五次重采样和评价阈值沿用既有实现。

[完整证据](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen) · [最终图表](../../../../../final/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen)

## 未筛选逐残基覆盖率

`plot_unfiltered.py`复用本目录配置中的模型及来源，读取对应去掉`_filtered`后缀的完整缓存。线性肽使用67例，环肽使用24例；每热点100个原始样本，生成seed42。逐残基N/CA/C/O RMSD严格小于1.5 Å，采用10/20/30/50/75/100样本及分析seed42–46的五次嵌套无放回重采样，报告靶点等权均值与重采样样本标准差。不可评价样本保留预算并计零覆盖。

RFD、RFD4_k16、BoltzGen分别沿用后续比较的蓝色圆点、金棕色三角形和绿色方块。程序先在运行的`unfiltered/figures/`准备图表，再更新final中的`linear_unfiltered`与`cyclic_unfiltered`，各提供PNG、PDF及18行绘图CSV。完整重采样与来源记录保存在运行的`unfiltered/`。

```bash
/home/junjiechen/miniforge3/envs/chembio/bin/python -B plot_unfiltered.py
```
