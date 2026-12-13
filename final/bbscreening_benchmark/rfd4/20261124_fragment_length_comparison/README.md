# 几何过滤后的片段生成比较

比较类型：RFD4 fragment length。配置：`/home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison/config.yaml`。完整来源、排除名单、重采样明细与图件检查保存在`/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison`。

| Dataset | Targets | Hotspots |
| --- | ---: | ---: |
| linear | 67 | 1329 |
| cyclic | 24 | 588 |

每张图使用所有曲线共同完成的靶点，逐靶点等权平均。几何筛选检查完整主链内部几何及 `0.70 × VDW` 受体碰撞（RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 对比完整晶体参考受体的全部非水重原子）。几何失败与无法读取的样本保留在原预算槽位内，贡献零覆盖。逐残基阈值严格<1.5 Å，连续窗口整体主链RMSD阈值严格<2.5 Å。

每热点10、20、30、50、75、100条样本分别进行seed42–46的五次嵌套无放回重采样，报告均值与样本标准差。100条处覆盖完整池。生成长度不足的窗口不填造零值。

各数据集分别导出PNG、PDF和CSV；CSV列为Model、Length、Samples、RMSD_A、Mean_pct、SD_pct，比例单位为%。Length表示评价窗口长度。
