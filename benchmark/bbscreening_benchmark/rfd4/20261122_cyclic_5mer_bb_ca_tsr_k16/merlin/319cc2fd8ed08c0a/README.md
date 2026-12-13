# RFD4热点原子补充实验

2026-11-22按最新安排：5mer与3mer保留原服务器分工；仅将junjiechen上4、6、7、8mer的98个变化热点/长度移至当前Merlin实例。当前5mer进程和原有输入、原生命令路径及结果持续保留。

| Length | Merlin hotspots | junjiechen hotspots |
|---|---:|---:|
| 5mer | 78 | 98 |
| 3mer | 78 | 98 |
| 4mer | 176 | 0 |
| 6mer | 176 | 0 |
| 7mer | 176 | 0 |
| 8mer | 176 | 0 |

本实例共860个热点长度任务，其中新接收392个；每任务100样本、seed42。5/3mer沿用原hotspot_selection.csv及原78热点输入表。4/6/7/8mer使用hotspot_selection_4_6_7_8mer.csv和独立的shared输入表inputs_4_6_7_8mer，完整覆盖176个变化热点。allocation.json的record_owner_scope明确records.owner仅用于5/3mer，length_ownership记录各长度实际分工。

唯一科学条件修改为已确认的热点原子集合。使用benchmark宽松TIP表，Ile为CB/CG1/CG2/CD1，Thr为CB/OG1/CG2，Tyr包含苯环及OH。PRO/Gly保留ALL。两组均≤5 Å时优先TIP（Ala选CB），仅一组合格选该组，均>5 Å选较近组；TIP缺失且现存原子无法验证接触时选BB。

受体裁剪、参考、模型权重a06e2509c7033b010fc43614e9fd840303588502、recycle_strategy、扩散/生成参数及评价口径沿用原配置。Merlin继续从batch100开始，保留现有OOM下降及GPU调度。每热点100副本由一个原生进程中的连续随机流生成；筛选或合并热点会改变其在进程随机流中的位置，不宣称与旧结果逐样本噪声配对。

通用科学脚本未修改。全部24个靶点的受体/参考资产复用当前实例原有shared输入。未变化热点继续复用旧结果，当前所有输出保存在/home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic，分析保存在各长度运行目录内，不写正式final。

run_lengths.sh先等待原5mer成功完成及原监督器259830完成归档并退出，再顺序调用3、4、6、7、8mer配置。替换过程中仅终止旧外层Bash259829，5mer监督器259830、控制器259831与GPU工作进程保留。前序失败/暂停时停止后续序列。后续归档继续采用现有监督器tar.zst打包上传HDFS，避免逐个上传小文件。

运行状态见_work/future_length_queue.json，顺序日志见_work/sequence.log，移交细节见_work/future_length_migration_20261122.json。
