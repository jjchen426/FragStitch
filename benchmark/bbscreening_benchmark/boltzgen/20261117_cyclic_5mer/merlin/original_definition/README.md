# 环肽参考的短片段骨架benchmark

原热点条件继续作为历史对照保存。当前新热点RFD4 5mer的k1/k8/k16统一见[TSR参数目录](../20261123_rfd4_hyperparams/README.md)，其中[cyclic k16](../20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16/)的完整分析范围为24靶点、588热点、每热点100槽位，共58,800槽位。3、4、6、7、8mer保持展开。目录迁移与完整分析核验已完成。

本实验与线性PepSet使用同一套配置入口、三个模型调用脚本、GPU调度和分析入口。生成对象均为固定长度的线性肽片段；环肽参考提供原始链映射和实际主链连接关系。

自2026-11-24起，RFD4不同长度任务采用常驻展开目录，完整运行入口为[3mer](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_3mer/)、[4mer](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_4mer/)、[6mer](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_6mer/)、[7mer](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_7mer/)、[8mer](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_8mer/)。这些长度用于参数尚未定型阶段的探索，作为历史参考保留；5mer运行和共享输入沿用现有位置。

当前队列为24例、588个代表结构热点，9例裁剪、15例保留完整受体。seed42、固定5肽、每热点100个样本对应每模型58,800次生成；三个模型全部执行时总预算为176,400。本服务器保留准备状态；Merlin 已完成的 RFD4 和 BoltzGen 5mer 结果已恢复，见本文末的恢复说明。

RFD续跑结果已并入[5mer主运行](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/README.md)，统一使用[config_rfd_5mer.yaml](config_rfd_5mer.yaml)。当前完成21/24个靶点、532/588个热点，共53,200个样本；剩余2C9T 2,700个、4OU3 300个、7N0W 2,600个，队列保持暂停。

生成、暂停续跑及运行内分析见[公共运行指南](../20261116_bbscreening/benchmark_model/README.md)，精简导出与绘图见[手动分析指南](../20261116_bbscreening/final_analysis/README.md)。科学条件见[PLAN.md](PLAN.md)。

## 配置和启动

人工配置为本目录的[config.yaml](config.yaml)。下面展示本配置的日常运行参数：

```yaml
benchmark:
  reference_type: cyclic
  model: rfd4
  seed: 42
  peptide_length: 5
  samples_per_hotspot: 100
  gpu_count: 8
  pdb_list: pdb_paths.txt
  inputs_dir: ../../../runs/rfdscreening/shared/20261117_bbscreening_cyclic/inputs
  output_dir: ../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer
  final_dir: ../../../final/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer
```

完整配置还包含SASA、crop、评价阈值、模型环境和权重。当前环肽队列所需的源数据路径及24例代表选择保留在`dataset`、`selection`中；线性PepSet的历史筛选流程独立读取[dataset_config.yaml](../20261116_bbscreening/dataset_config.yaml)。更换模型使用`model: boltzgen`或`model: rfd`。长度和每热点样本数读取同一配置，可测试2–9肽；天然参考的辅助5mer窗口保持原定义。

从任意目录调用公共入口，只准备所选模型：

```bash
/home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py \
  --config /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic/config.yaml \
  --prepare-only
```

去掉`--prepare-only`会启动所选模型。更换长度、seed或预算时使用新的输出与分析目录，`inputs_dir`可以继续引用同一份参考资产。配置可以复制到其他目录；更新相对路径后，程序仍通过`reference_type: cyclic`选择参考准备，不依赖相邻源码目录。

## 输入与参考

[pdb_paths.txt](pdb_paths.txt)每行列出一份原始同源代表的受体文件，例如`dataset/cyclic_targets/homology/nonredundant/3WNF/3WNF_protein.pdb`。此清单是人工输入，准备过程不会覆盖它。当前清单的24例及顺序与配置`selection.representatives`对应。

`dataset.source_dir`和`dataset.representatives_dir`提供该已整理队列的受体、配对`*_CP.pdb`、环化注释及原链映射。准备过程从这些原始文件重建参考，因此不依赖旧运行目录。其中`source_dir/homology/results/members.csv`与`chains.csv`提供代表成员和原链信息，`source_dir/<PDB>/<PDB>.json`提供环化注释；`representatives_dir/<PDB>/`保存`<PDB>_protein.pdb`与`<PDB>_CP.pdb`。迁移时保留这些源资产。

- 代表环肽长度<20 aa，至少80%观测残基具有≤5 Å受体接触。
- 生成热点来自本例代表复合物：保留受体残基距当前天然肽≤5 Å，并满足裁剪前完整受体SASA>0。完整受体的全部链共同参与SASA计算，移除天然肽、非受体链和氢。
- `require_positive_receptor_sasa`控制SASA过滤，当前为`true`；探针半径1.4 Å和每原子100个球面点分别由`sasa_probe_radius_A`、`sasa_sphere_points`控制。`workers`控制准备阶段的并发SASA计算。
- `native_interface_cutoff_A`控制参考界面，当前为5 Å。24例代表仍有238个界面残基，辅助评价仍包含188个天然5mer窗口。
- 5例头尾肽键闭环允许跨末端窗口；二硫键闭环沿主链路径评价，缺失肽键处断开。
- 各保留受体区段使用独立输入链，保持共同坐标系；原链、作者编号、插入码及模型编号由映射连接。

本次热点对齐从原666个候选中移除70个距当前代表肽超过5 Å的位点，再移除8个SASA为0的接触位点，得到588个。代表成员、受体坐标、9例裁剪及参考拓扑保持。

## 代码与输出归属

公共代码统一位于[benchmark_model](../20261116_bbscreening/benchmark_model/)：

| Shared file | Responsibility |
| --- | --- |
| `run_benchmark.py` | 读取当前配置，选择参考准备，生成模型任务 |
| `scheduler.py` | GPU调度、OOM调整、暂停续跑和CPU分析 |
| `receptor_inputs.py` | 两类参考共用的完整受体SASA、保留区间和裁剪检查 |
| `prepare_cyclic.py` | 代表结构热点、参考拓扑和编号映射 |
| `1_run_rfd4.py`、`2_run_bg.py`、`3_run_rfd.py` | 两类参考共用的模型输入和调用 |
| `reference.py` | 参考残基、连接关系与连续片段枚举 |
| `analysis.py` | 根据参考映射及连接关系计算同一套RMSD和覆盖指标 |

本目录保留配置、源结构清单、计划、使用说明和数据集回归测试。原重复模型准备、分析入口和动态转发模块已移除。

共享输入位于`runs/rfdscreening/shared/20261117_bbscreening_cyclic/inputs/`，保存热点及编号映射、天然窗口和每例受体/参考PDB、CIF、JSON、NPZ。共享表不绑定某次运行，所有模型与肽长通过任务记录引用它们。

[运行目录](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/)保存生效设置、阶段状态、模型输入和任务记录；原始输出进入`results/<model>/<target>/raw/`。[分析目录](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/results/)保存准备表、逐样本结果、覆盖汇总和图。

## 已确认的裁剪条件

24例的原有5 Å受体接触全部保留。3WNF保留3段共138 aa，5GRD保留181 aa的A链，7BB7在原205–206断链处保留区段关系。

两类参考统一使用`crop.retained_regions`填写源链及含氨基酸身份的起止标记，两端均保留；例如3WNF为`[A, I33, D83]`、`[B, S154, A188]`和`[B, E254, I305]`。程序核对作者编号、插入码和氨基酸身份。空保留列表表示完整受体。`crop.allowed_spatial_exceptions`按`链:作者编号[插入码]`登记例外，当前为4Z0D的`A:189`和4OU3的`A:792`。

| PDB | Finding | Status |
| --- | --- | --- |
| 4Z0D | 删除K189，距环肽7.719 Å | 已允许 |
| 5JZU | 保留A87–429，共343 aa | Q102保留，删除区满足8 Å条件 |
| 4OU3 | 保留A122–462，共341 aa；删除Q792，距环肽7.403 Å | 按确认范围保留空间例外 |
| 5TU6 | 保留A44–296，共253 aa | 序列缓冲5 aa |

准备过程统一检查接触残基保留、8 Å空间缓冲和切口侧5 aa序列缓冲；逐残基空间例外仅豁免所列位点，其他不满足的条件会终止准备。

## 检查

本目录测试使用公共实现，核对真实裁剪、多链映射、三个模型的热点、原生contig及环肽参考自召回：

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/home/junjiechen/miniforge3/envs/chembio/bin/python -B -m unittest discover \
  -s /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261117_bbscreening_cyclic \
  -p 'test_*.py'
```

多区段输入的原生解析检查位于公共目录`20261116_bbscreening/tests/validate_segment_inputs.py`，在对应模型的已有环境中传入`rfd4`或`boltzgen`以及运行目录即可；它读取生效肽长，只解析条件，不加载模型权重。

当前检查重点为24例代表、588个共同热点、9例裁剪、238个界面残基及188个参考窗口，并覆盖多链SASA、实际过滤开关、统一裁剪检查、不同长度/预算和原生模型输入。测试与准备使用已有环境和临时目录；本轮不启动模型推理。

2026-11-19验证通过126项公共测试和6项环肽测试；RFD4的24份原生输入、31项链接触条件以及BoltzGen的24份原生输入解析通过。三模型共1,764个热点任务与新清单一致，24例参考结构、数组及72份模型受体映射与调整前一致。逐靶点变化见[热点调整表](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/results/preparation/hotspot_changes.csv)。

## 2026-11-20：Merlin 5mer结果恢复

RFD4 和 BoltzGen 各 24 个靶点、588 个热点的完整 5mer 结果已从 Merlin 恢复到本实验的 `runs/.../results/{rfd4,boltzgen}` 和 `final/.../{rfd4,boltzgen}`。各有 58,800 个输出，RFD4 全部有效，BoltzGen 58,799 个有效。执行任务、完成摘要及日志归入对应运行的 `_work/<model>/`，分析表位于 `results/analysis/<model>/`；生效条件与来源记录的位置见[运行说明](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/README.md)。恢复中仅本地化样本结构路径及 139 份 RFD4 分组输出的数据查找路径，科学参数、结构与指标保持。数据位置和完整性说明见[结果说明](../../../runs/rfdscreening/20261117_bbscreening_cyclic/benchmark_model_5mer/results/recovery_readme.md)。
