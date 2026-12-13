# RFD4热点原子补充实验

2026-11-22。数据集：linear。按用户最新指令，5mer和3mer保留原服务器分工：本Merlin实例各负责143个热点，junjiechen各负责225个热点。4、6、7、8mer全部368个变化热点合并到本Merlin实例，每个长度为一个统一队列。本实例共1758个热点长度任务，每任务100个样本、seed=42。

唯一科学条件修改为hotspot_selection.csv记录的热点原子集合。使用现有benchmark宽松TIP定义，Ile包含CB/CG1/CG2/CD1，Thr包含CB/OG1/CG2，Tyr包含苯环及OH。PRO/Gly保留ALL。两组均≤5 Å优先TIP（Ala选CB）；仅一组合格选该组；均>5 Å选较近组；TIP缺失且现存原子不能验证接触时选BB。

源配置：/home/tiger/work/rfdscreening_update_20261119/AFscreening/method_development/rfdscreening/20261116_bbscreening/config_rfd4_4mer.yaml。受体裁剪、天然肽参考、模型权重a06e2509c7033b010fc43614e9fd840303588502、recycle_strategy、扩散/生成默认参数、评价方法均沿用。Merlin保留初始batch100及现有OOM下降策略和GPU调度。每热点完整100副本连续生成，未拆分副本、未修改seed偏移。仅执行变化热点，保留原映射的相对顺序；原生按进程设置seed，筛选热点会改变其在随机流中的位置，不宣称与旧结果逐样本噪声配对。

通用脚本未修改。当前输入表采用其既有hotspot_rule/hotspot_atoms字段；TIP和BB的语义以允许原子列表落实。allocation.json及hotspot_selection.csv按长度记录服务器分工。5mer与3mer共享原143热点输入；4、6、7、8mer使用独立的inputs_remaining_lengths输入表。旧输出保留，未变化热点复用既有结果。新结果全部位于/home/tiger/work/rfdscreening_update_20261119/AFscreening/runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear，final目录不自动写入。

每个长度独立配置和输出，run_lengths.sh按顺序调用现有入口。日志位于运行根目录_work/sequence.log。现有Merlin监督器按tar.zst打包上传到hdfs://harunavolc/home/byte_STEM_01/user/chenjunjie.426/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_linear，不逐个上传小文件。

## 2026-11-22：仅迁移4、6、7、8mer

旧顺序Bash已单独终止，当前5mer监督器、控制器与模型进程继续运行。新版run_lengths.sh等待该5mer成功完成并等待原监督器归档进程退出，再依次运行3mer原143热点、4mer368热点、6mer368热点、7mer368热点、8mer368热点。5mer与3mer在junjiechen上的225热点保持原归属。未增加模型副本、未修改seed、数量、裁剪或权重。各未来长度在零输出状态下仅重新准备任务。

恢复入口仍为run_lengths.sh；脚本每轮调用同一个通用入口，按已有状态复用已完成结果。旧Bash、进程身份和本次迁移记录保存在运行根目录_work。当前5mer失败或暂停时，等待脚本退出，未来长度不会提前启动。
