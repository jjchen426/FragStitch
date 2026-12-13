# RFD4热点原子补充实验：环肽参考

2026-11-22。沿用20261117_bbscreening_cyclic的受体、天然参考、裁剪、权重、评价口径和模型参数，仅改变已确认的热点原子选择。原分配给junjiechen的来源子集为14个靶点、98个热点；hotspot_selection.json保留逐热点记录和按长度区分的执行归属。

## 当前执行分工

junjiechen继续完成本来源子集的5mer和3mer，每长度98个热点、9800个样本，共196个热点任务、19600个样本。4、6、7、8mer共392个热点任务、39200个样本已转交Merlin的原RFD4实例。本目录及runs中的这些长度配置、输入与准备记录保留，本机自动序列不会执行这些长度。

全数据集的5mer与3mer每长度仍由Merlin执行78个热点、junjiechen执行98个热点；4、6、7、8mer每长度的176个热点全部由Merlin执行。两端按热点和长度划分，保持互不重复。

## 科学条件

BB/TIP均≤5 Å时优先TIP；Ala的BB/CB均满足时选CB。仅一组满足时选该组；TIP缺失且现存TIP不能验证接触时回退BB；两组均超过5 Å时选择较近组。PRO和Gly保留ALL。Ile包含CB/CG1/CG2/CD1；Thr包含CB/OG1/CG2；Tyr包含CG/CD1/CD2/CE1/CE2/CZ/OH。

每热点保持100个连续样本、seed42，不拆分样本预算。junjiechen保留4090原有按受体长度估算批量及OOM降低批量的实现。输入筛选保留原热点行顺序；筛选和执行分组会改变后续热点在进程随机流中的位置，本补充实验不声称与旧结果逐样本使用相同噪声。

## 执行顺序与保存位置

本机仅按线性5mer、环肽5mer、线性3mer、环肽3mer执行，然后结束。每次使用GPU0–5运行一个配置，GPU6、7保留空闲。2026-11-22 18:08调整外层顺序时保留正在运行的线性5mer调度器及所有模型进程，原有完成及运行中样本连续保留。

完整数据与运行记录保存在runs/rfdscreening/20261122_bbscreening_rfd4_hotspot_changed_cyclic/。每长度使用独立benchmark_rfd4_<长度>mer目录，分析保存在results/analysis/，待审阅目录为results/review/。本轮不写入final，旧运行结果与公共脚本保持原状。
