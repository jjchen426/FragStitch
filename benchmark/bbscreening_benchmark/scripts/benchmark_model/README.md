# BBscreening runtime

给出天然蛋白–多肽复合物的PDB/CIF路径清单和一份YAML配置，入口会依次完成热点准备、模型输入生成、GPU调度、骨架生成和CPU分析。支持RFD4、BoltzGen及初代RFdiffusion，生成长度由`peptide_length`指定。

本指南描述实际运行操作；目录职责见[PLAN.md](../../PLAN.md)，各实验的完整队列、科学条件与裁剪边界见所属实验的`config.yaml`和README，手动导出、绘图及历史比较见[final_analysis/](../final_analysis/README.md)。

## Quick start

本目录包含配置读取、热点准备、三模型调用、调度、运行内自动分析及可手动调用的精简导出代码，可单独复制使用。 Jun 和 Merlin 共用这份维护源；实验目录只维护配置、输入清单、说明及薄启动脚本。原始Merlin源码与配置保存在所属实验的`merlin/`，实际运行状态保存在RUNS。运行时准备自己的配置、结构清单及原始结构，并在配置中填写已有模型环境和权重路径。生成、调度和过滤可以复制本目录独立运行。主链阈值与角度定义在 `backbone_geometry.py`，结构输入与标准残基定义在 `structure_io.py`，mmCIF 导出定义在 `mmcif.py`。通用记录读写由 `table_io.py` 维护。仓库内 Python 包通过相对链接复用这些文件。各模型与日期实验见[实验导航](../../README.md)。标准实验的`run.sh`依次执行benchmark、几何筛选及final导出；旧热点归档实验统一调用共享模块 [scripts/old_hotspot/](../old_hotspot/)。

完整实验从所属目录的`run.sh`启动，脚本包含筛选和final导出。单独运行公共benchmark时，`--config`必须显式提供；旧热点归档实验通过各自 `run.sh` 传入本实验 `config.yaml` 调用 `scripts/old_hotspot/run_benchmark.py`：

```bash
python -u -B /path/to/benchmark_model/run_benchmark.py --config /path/to/config.yaml
```

相同命令用于首次运行和续跑。同一`output_dir`已有入口进程运行时，进程锁阻止重复启动。入口直接调用本目录的准备与模型模块；所选模型由配置决定。

## Inputs

线性参考的工作目录包含配置和结构清单；清单指向可读取的原始结构：

```text
my_benchmark/
├── config.yaml
└── pdb_paths.txt
```

`pdb_paths.txt`每行一个结构路径，支持未压缩的`.pdb`、`.cif`和`.mmcif`，例如：

```text
/data/native/target_a.pdb
/data/native/target_b.cif
```

空行和以`#`开头的行会跳过。相对结构路径按清单所在目录解析；配置中的`pdb_list`、`output_dir`、`inputs_dir`、`final_dir`按配置文件所在目录解析。模型安装目录、入口脚本、解释器和权重也支持相对配置文件的路径及 `~`；`python`、`python3` 等不含目录的解释器名称沿用 PATH 查找。

当前线性benchmark的结构约定：

- 每个文件包含天然肽链`L`和一条受体蛋白链，读取第一个结构模型。
- 天然肽提供界面位置及骨架参考；待比较残基需要N/CA/C/O坐标，受体侧链缺失允许保留。
- 文件名去掉扩展名并转为小写，作为`complex_id`。不同输入的文件名主体须唯一；crop配置也使用这个标识。
- 清单就是本次生成队列。入口按清单生成热点，数据集的AF3标签或历史筛选步骤由独立研究脚本维护。

## Configuration

日常使用可复制当前完整条件的[config.yaml](../../rfd4/20261122_linear_5mer_bb_ca_tsr_k16/config.yaml)，调整`benchmark`中的字段。每份配置描述一次独立运行；历史数据集筛选参数保存在上级实验的[dataset_config.yaml](../../shared/dataset_definitions/20261116_linear/dataset_config.yaml)。复制配置到其他目录时，同时更新相对路径。新数据集使用新的`inputs_dir`，并按实际结构填写或清空`crop`。

| Field | Meaning |
| --- | --- |
| `reference_type` | `linear`（默认）或`cyclic`；选择参考准备方式，生成入口相同 |
| `model` | 必填；选择`rfd4`、`boltzgen`或`rfd`，每个运行根目录对应一个模型 |
| `seed` | 传入本次模型调用的初始种子 |
| `peptide_length` | 一个正整数，指定本次固定生成长度 |
| `samples_per_hotspot` | 每个热点的总骨架样本数 |
| `gpu_count` | 使用GPU编号`0`至`gpu_count-1` |
| `pdb_list` | PDB/CIF路径清单 |
| `output_dir` | 本次任务的运行目录，自动创建 |
| `inputs_dir` | 共享受体及参考映射目录，自动准备并重复利用 |
| `final_dir` | 保留的分析位置及历史布局字段；标准配置指向RUN的分析位置，final导出通过`--destination`指定目标 |
| `require_positive_receptor_sasa` | 开启时，生成热点还需满足完整受体SASA>0；现有完整benchmark配置均开启 |
| `sasa_probe_radius_A` / `sasa_sphere_points` | SASA探针半径 / 每原子的球面采样点数 |
| `native_interface_cutoff_A` | 天然参考界面及辅助窗口的距离阈值 |
| `workers` / `cpu_threads` | 输入准备进程数 / 每个运行进程的CPU线程数；环肽SASA同样使用`workers` |
| `disk_reserve_GiB` | 低于此剩余空间时停止派发新生成任务 |

下面的独立RFD4示例只列出所选模型参数块，可在当前机器使用。保存为自己的`config.yaml`，同时提供同目录的`pdb_paths.txt`即可；模型路径使用当前已安装版本。

```yaml
benchmark:
  reference_type: linear
  model: rfd4
  seed: 42
  peptide_length: 3
  samples_per_hotspot: 100
  gpu_count: 8
  pdb_list: pdb_paths.txt
  inputs_dir: shared/inputs
  output_dir: run/rfd4_3mer
  final_dir: run/rfd4_3mer/results/analysis
  hotspot_distance_max_A: 5.0
  require_positive_receptor_sasa: true
  sasa_probe_radius_A: 1.4
  sasa_sphere_points: 100
  native_interface_cutoff_A: 5.0
  crop: {}
  cpu_threads: 4
  workers: 4
  analysis_python: /home/junjiechen/miniforge3/envs/chembio/bin/python
  disk_reserve_GiB: 50
  prefixes: [10, 25, 50, 100]
  recall_thresholds_A: [2.5, 2.0, 1.5, 1.0]
  rfd4:
    root: /home/junjiechen/install/RFdiffusion4-proteina
    script: /home/junjiechen/install/RFdiffusion4-proteina/run.sh
    checkpoint_bundle: /home/junjiechen/install/RFdiffusion4-proteina/.cache/huggingface/hub/models--nvidia--RFD4-Proteina/snapshots/a06e2509c7033b010fc43614e9fd840303588502
    recycle_strategy: medium/front_loaded
    compile_lengths: auto
    batch_size: 100
```

切换BoltzGen或RFD1时，将`model`改为`boltzgen`或`rfd`，并从示例配置保留对应的`boltzgen`或`rfd`参数块。BoltzGen使用已有`bg`环境及`~/model_weights/boltzgen`下的指定权重；RFD1使用已有`SE3nv`环境。每份配置显式指定一个`model`。原5mer三模型配置保存在历史记录中，当前三模型分别由所属实验目录启动。

同一数据集、热点与crop条件下，不同模型和肽长可以引用同一`inputs_dir`。RFD4多区段输入需要的注释CIF包含本次肽长，由模型准备脚本写入本次运行目录。

`peptide_length`贯穿模型输入、显存批量估算和结果长度检查。每个长度使用独立配置及独立`output_dir`、`final_dir`。多个长度按普通bash命令顺序运行即可，例如先创建3mer与5mer两份配置，再执行：

```bash
python -u -B /path/to/benchmark_model/run_benchmark.py --config /path/to/config_3mer.yaml &&
python -u -B /path/to/benchmark_model/run_benchmark.py --config /path/to/config_5mer.yaml
```

上述命令直接使用同一个入口，长度保存在各自配置的整数值中。

### Cyclic references

环肽benchmark使用同一入口和生成脚本，在配置中指定`reference_type: cyclic`。已有24例的[完整配置与输入说明](../../rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16/README.md)保留源受体、配对天然肽、原始链映射和环化注释。生成对象仍为线性短片段，长度与样本数读取同一组参数；分析根据参考文件中的链映射和实际主链连接关系处理跨末端窗口。环肽准备还读取`dataset.source_dir/homology/results/members.csv`和`chains.csv`、`dataset.source_dir/<PDB>/<PDB>.json`环化注释，以及`dataset.representatives_dir/<PDB>/`中的`<PDB>_protein.pdb`和`<PDB>_CP.pdb`。迁移环肽工作目录时须保留这些数据，并调整`dataset`路径。

### Hotspots and crop

两类benchmark采用同一热点定义：保留范围内的受体残基距本例天然参考肽最小重原子距离≤`hotspot_distance_max_A`，并在`require_positive_receptor_sasa: true`时满足SASA>0。当前阈值为5 Å。SASA在裁剪前计算：保留完整受体的所有链并共同测量，移除天然肽、其他非受体链和氢；当前探针半径为1.4 Å，每原子100个球面点。`sasa_probe_radius_A`和`sasa_sphere_points`直接控制计算。

热点原子定义集中在`benchmark_common.py`的`BENCHMARK_TIP_ATOMS`和`choose_hotspot_atoms`，线性与环肽准备入口统一调用。Gly/Pro保留ALL；Ala比较CB与主链，其余残基比较TIP与主链。TIP/CB距离≤5 Å时优先采用侧链组，否则采用满足接触的主链；侧链缺失且现存原子不能验证接触时回退主链，完整两组均超出阈值时选择较近组。Tyr采用`CG,CD1,CD2,CE1,CE2,CZ,OH`，Thr采用`CB,OG1,CG2`，Ile采用`CB,CG1,CG2,CD1`。缺失原子仍记录在`missing_hotspot_atoms`中。

`crop: {}`或某例空的`retained_regions`保留完整受体。两份配置统一写保留区间及逐残基空间例外，例如：

```yaml
crop:
  spatial_buffer_A: 8.0
  min_sequence_buffer: 5
  retained_regions:
    2vzg:
      - [B, R247, L279]
      - [B, D353, E372]
    6b27:
      - [A, A294, P351]
  allowed_spatial_exceptions:
    6b27: ['A:374', 'A:397', 'A:398']
```

每段依次填写源链、起始残基和结束残基，两端均保留；残基标记包含氨基酸单字母、作者编号及可选插入码，程序核对残基身份。裁剪必须保留接触半径内的受体残基；其余删除残基需满足8 Å空间缓冲，已确认的例外按`链:作者编号[插入码]`逐个列出。切口侧接触残基需有至少5 aa序列缓冲。两类参考共用这些检查，未满足的条件会终止准备。

本次统一核对后，线性67例的裁剪掩码及逐残基SASA与原记录完全一致，1,329个热点保持。当前RFD4 3mer继续使用seed42和每热点100个样本。环肽24例改为代表结构自己的热点，当前为588个，详见对应说明。

## Preparation and launch

在已有`chembio`环境中，从任意目录运行：

```bash
python -u -B /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/run_benchmark.py \
  --config /path/to/my_benchmark/config.yaml
```

程序自动完成以下步骤：

1. 读取当前配置，准备或引用共享受体、热点表、编号映射和天然窗口。
2. 生成所选模型的原生输入、任务记录及执行清单。
3. 按受体保留长度加生成肽长排序，向空闲GPU派发任务。
4. 每个生成任务结束后释放GPU，并将结果交给CPU分析队列。
5. 更新逐残基覆盖、窗口指标、模型汇总及运行状态。

如需先检查热点和模型输入，使用可选的准备模式：

```bash
python -u -B /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/run_benchmark.py \
  --config /path/to/my_benchmark/config.yaml --prepare-only
```

准备模式会写输入和任务文件，也会为RFD4多区段受体生成注释CIF；它不启动骨架生成。查看`inputs_dir/hotspots_mapping.csv`和`output_dir/_work/<model>/tasks.csv`后，用原启动命令继续。

长期任务可放入tmux：

```bash
tmux new-session -s bbscreening
python -u -B /path/to/benchmark_model/run_benchmark.py --config /path/to/config.yaml
```

按`Ctrl-b`、再按`d`可退出查看界面，任务继续运行；`tmux attach -t bbscreening`重新进入。会话名按任务选择。

### Sampling and scheduling

`100`个样本是每热点总预算，`batch_size`是一次推理的批量上限。入口查询所选 GPU 的总显存，并将检测结果及初始批量策略保存到 `settings.yaml` 的 `runtime_gpu_memory`。RFD4 和 BoltzGen 共用以下选择规则：

| Selected GPU capacity | Initial batch |
| --- | --- |
| 每张所选卡均 ≥40 GB（40,000,000,000 字节） | 从最高 100 选择模型支持且整除样本预算的批量；RFD4 同时遵守显式 batch 上限 |
| 任一卡 <40 GB，或任一卡容量无法确定 | 沿用 Jun 原有的体系长度估算 |

混合显存 GPU 取所选卡中的最小值；当前空闲显存不参与上述分支判断。已有 OOM 降批机制继续生效。已有生成结果的运行保留已保存的任务批量和降批记录，后续准备的新运行才使用新检测结果。

RFD4 和 BoltzGen 每张 GPU 同时运行一个生成任务，batch 表示该任务内部的批量。初代 RFD 每个热点进程串行生成；只有 RFD 阶段在显式启用 `gpu_packing.enabled` 后，按显存与进程观测允许多个完整热点任务共用一张卡。其他模型不启用 packing。较大靶点可拆为互不重叠的固定热点组，由多张 GPU 执行；同一热点完整归属一个组。已保存组成员在续跑时保持。

RFD4每个蛋白或固定组的原生调用传入配置seed；BoltzGen每个执行组初始化相同seed；组编号不增加种子偏移，也不额外按热点或batch重设随机流。RFD1每热点以配置seed初始化一次，串行生成全部样本。文件编号与分析中的逻辑样本编号分别保存。改变批量会改变实际随机流分配，运行记录保留使用过的批量。

## Progress and resume

从配置的`output_dir`读取：

| File | Contents |
| --- | --- |
| `run.yaml` | 调度器PID、当前阶段、完成数、待执行数、活动GPU任务和磁盘空间 |
| `_work/taskexecution.csv` | 每个执行组的生成、分析、返回码和完成状态 |
| `_work/resources.csv` | GPU显存、利用率和磁盘监测 |
| `_work/<model>/tasks.csv` | 模型执行清单及实际日志路径 |
| `_work/<model>/<target>/model.log` | 未分组蛋白任务日志 |
| `_work/<model>/<target>/groupNN.log` | 固定热点组日志 |
| `_work/rfd/<target>/<hotspot>.log` | 初代RFdiffusion单热点日志 |

`run.yaml`中的执行组数与蛋白数不同：一个大蛋白可以包含多个组。`stage: complete`表示所选模型阶段完成；结构无效原因及有效样本数在分析表中单独记录。

**等待当前任务结束后暂停：** 从`run.yaml`读取`launcher_pid`，只向这个调度器PID发送TERM。例如PID为12345时：

```bash
kill -TERM 12345
```

调度器停止新派发，等待当前模型进程及其CPU分析结束，写入`stage: paused`后退出，退出码为130。暂停时以`run.yaml`为准。无需创建停止标记文件，也无需删除`launcher.lock`；向整个tmux会话或模型进程发送中断可能中止正在生成的任务。

**恢复：** 已完成执行组跳过；生成成功且仅缺分析的执行组只补分析。已中断或失败的未完成执行组，先将本次尝试归档到 `output_dir/archive/<model>/<task_id>/attempt-NNNN/`，再从原 seed 开始完整重跑该组。每热点预算保持配置值（当前为 100）；固定组成员、顺序、受体条件和输出位置保持。归档单位是整个执行组，组内先完成的热点也随这次未完成尝试保存并重新生成。归档样本不再参与当前结果的文件扫描或统计。

归档保留原始样本及伴随文件、日志、尝试记录、Hydra 记录和任务定义快照。只清理该组在运行分析表中的旧行，其他热点和执行组保留。共享汇总与 compact 缓存会保存后失效，等待原分析重新汇总；不触发 final 写入。归档中断时，下次启动先完成文件移动，再进入任务准备；即使当前输出已全部归档，也继续复用原任务和分组定义。已记录启动或生成尝试、但尚未写出首个样本的组同样保留原定义和科学参数。

RFD4 OOM 会在归档后降低 batch，并从头重跑整组，最低降至 1。其他生成错误或预算不足，每次启动最多自动重跑一次；再次失败保留归档并报告失败，避免永久错误无限循环。RFD4 重跑使用执行组 ID 作为 `run_name_`，仅隔离原生完成标记，不改变显式输出路径、seed、预算或科学条件。若检测到原生成进程仍在运行，控制器报告 `existing_generation_running`，不归档也不重复启动。RFD4、BoltzGen 每卡仍只运行一个生成任务，单卡多任务仅用于显式启用 packing 的 RFD。

### Configuration changes

每次启动重新读取人工配置；运行中的进程使用启动时参数。修改配置后，先收尾暂停，再用相同入口启动。

| Change | Action |
| --- | --- |
| GPU数、CPU线程、磁盘保留量 | 重启后使用新配置，保留完成记录与分组 |
| 降低RFD4批量上限 | 应用于后续任务；已因OOM降低的批量继续保留 |
| 仅完成准备、尚无启动或生成尝试记录时修改seed、长度或预算 | 再次启动会按当前配置重建待执行任务 |
| 已启动、已有结果或归档后修改seed、长度、预算或模型科学参数 | 指定新的`output_dir`及分析目录 |
| 更改输入名单、crop或热点准备条件 | 使用新的`inputs_dir`；已有结果时也使用新的运行目录 |

输入准备、模型任务准备和归属验证全部成功后，入口才写入`settings.yaml`；准备失败时保留此前的设置记录。分析读取这份生效记录，每次启动仍以人工配置为准。共享目录的`preparation.yaml`用于核对准备条件，原始结构和清单在共享复用期间应保持一致。

RFD4的`rfd4.bb_ca_tsr_k`可单独覆盖骨架坐标的TSR参数；省略时沿用模型默认值16。设置为1时提高骨架采样温度，潜变量TSR及其他采样参数保持默认值。此参数属于模型科学条件，比较不同值时使用独立输出目录。

## Outputs and metrics

完成运行后的原生RFD元数据可保存为`.trb.gz`，BoltzGen结构可保存为`.cif.gz`。当前扫描、槽位识别和已有输出检查支持这些后缀；RFD4沿用原生`.cif.zst`。原生生成结束后，使用[result_storage.py](result_storage.py)按显式运行目录压缩并同步使用方；该工具逐文件校验解压字节，在引用更新完成后移除普通副本，进度输出到终端。引用范围应包含对应RUN、FINAL及下游使用方。

程序自动生成共享输入和运行内记录；这些目录按需创建：

```text
inputs_dir/
├── hotspots_mapping.csv
├── residue_mapping.csv
├── native_windows.csv
├── preparation.yaml
├── preparation reports: crop_summary.csv, preparation_summary.yaml (linear)
├── preparation reports: crop_near_residues.csv, summary.yaml (cyclic)
└── <target>.pdb / <target>.cif

output_dir/
├── settings.yaml
├── run.yaml
├── archive/<model>/<task_id>/attempt-NNNN/
│   ├── journal.yaml
│   ├── files/                  # Abandoned attempt artifacts
│   ├── snapshots/              # Original task and input definitions
│   └── analysis_before/        # Analysis evidence before removing owner rows
├── _work/
│   ├── taskexecution.csv
│   ├── resources.csv
│   ├── launcher.lock
│   └── <model>/<target>/
│       └── native inputs, *.task.yaml, logs and attempts
└── results/
    ├── <target>/
    ├── analysis/<target>/
    │   └── complete_rmsd.npz, existing CSV/CSV.gz details
    └── analysis_filtered/<target>/
        └── complete_rmsd.npz
```

首次准备将裁剪摘要和准备报告保存在 `inputs_dir`；线性为 `crop_summary.csv`、`preparation_summary.yaml`，环肽为 `crop_near_residues.csv`、`summary.yaml` 及既有选择表。共享输入被其他运行引用时直接复用。准备阶段也不创建或写入 `final_dir`，历史准备记录保持原位。原生结果保留模型的原目录结构，固定组可能位于`<target>/shards/`，实际结构路径由任务记录保存。旧全长及种子条件归所属模型的独立日期实验。

Merlin等外部机器迁入的结构、分析表和执行记录分别归入同一运行的`results/`、`results/analysis/`和`_work/<model>/`，输入按`inputs_dir`共享复用。运行根目录的`README.md`说明来源、已完成范围、对应本机配置及复现命令；迁入时更新实际文件引用，合并热点和样本索引，不建立`imported_from_merlin`目录，也不迁入远端进程锁。

配置显式填写`inputs_dir`、`output_dir`和`final_dir`。常规运行在 analysis 和汇总完成后结束，完整分析表写入 `results/analysis/`。精简导出、compact RMSD 重算和最终绘图见同级[手动分析指南](../final_analysis/README.md)，标准实验`run.sh`在分析完成后导出对应final；单独调用公共入口时可用显式导出命令。

天然肽界面由`native_interface_cutoff_A`控制，当前为5 Å；线性参考使用严格小于距离阈值，环肽参考沿用小于等于距离阈值的边界约定。同一界面位置被多个热点命中时覆盖只计一次，运行分析明细另保留命中样本数与贡献热点数。

`complete_budget`表示计划输出预算已齐备且生成返回成功，`valid_count`另行统计可评价样本。连续长度大于生成肽长的指标无可用片段；例如3mer关注连续1–3残基覆盖，辅助5mer窗口记为不适用。本流程不运行AF3。

## Run analysis

正常运行会自动分析。模型任务收尾暂停或完成后，如需重算某个靶点，直接使用已有任务记录：

`runs/.../results/analysis/<target>/`保存分析证据，文件分工如下：

| File | Unit | Meaning |
| --- | --- | --- |
| `samples.csv` | 热点 × 样本 | 输出路径、有效状态、序列、受体拟合误差和最佳5mer匹配 |
| `sample_residue_rmsd.csv.gz` | 热点 × 样本 × 天然残基 | `best_run1_max_rmsd_A`为单残基最小RMSD；run2–5为旧的连续逐残基达标指标 |
| `sample_window_rmsd.csv.gz` | 热点 × 样本 × 天然5mer窗口 | 同一生成片段内正向5mer匹配的整体骨架RMSD；生成长度不足5时无值 |
| `hotspot_residue_coverage.csv` | 热点 × 天然残基 × 采样前缀 × 阈值 | 单热点的覆盖与命中次数，含旧连续支持长度 |
| `hotspot_window_recall.csv` | 热点 × 天然5mer窗口 × 采样前缀 × 阈值 | 单热点的5mer窗口召回与命中次数 |
| `residue_coverage.csv` | 天然残基 × 采样前缀 × 阈值 | 跨热点合并的覆盖、最小误差和命中次数，含旧连续支持长度 |
| `window_recall.csv` | 天然5mer窗口 × 采样前缀 × 阈值 | 跨热点合并的5mer窗口召回 |
| `coverage.csv`、`recall.csv` | 靶点汇总 | 旧分析的覆盖率、5mer召回率及预算统计；模型根目录同名表进一步汇总靶点 |

旧run2–5指标先取匹配片段内最大的单残基RMSD。手动导出的整窗口RMSD定义见[精简指标](../final_analysis/README.md#export-and-metrics)。

```bash
python -B /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/analysis.py \
  --analyze /path/to/run/_work/rfd4/target_a/*.task.yaml
```

可将路径改为某个热点的`A10.task.yaml`，或用`_work/rfd4/*/*.task.yaml`选择全部热点。失败生成的重分析应传入实际`--model-returncode`。此入口更新分析结果；调度进度仍由调度器维护。

## Modules

| File | Responsibility |
| --- | --- |
| `run_benchmark.py` | 单一配置入口、共享准备、已有结果检查 |
| `scheduler.py` | GPU调度、固定组、归档后完整重跑、OOM降批、暂停续跑及CPU分析队列 |
| `group_archive.py` | 在 output_dir/archive 保存未完成执行组，并恢复中断的归档操作 |
| `gpu_memory.py` | 所选 GPU 总显存检测及 40 GB 分支依据 |
| `gpu_packing.py` | RFD 可选单卡多任务的显存预约与进程观测 |
| `receptor_inputs.py` | 两类参考共用的完整受体SASA、保留区间和裁剪检查 |
| `gen_hot.py` | 线性参考热点、天然窗口和编号映射 |
| `prepare_cyclic.py` | 代表环肽的热点、参考拓扑和编号映射 |
| `1_run_rfd4.py` | RFD4原生输入、注释CIF与模型调用 |
| `2_run_bg.py` | BoltzGen原生输入与模型调用 |
| `3_run_rfd.py` | 初代RFdiffusion原生命令与热点进程 |
| `analysis.py` | 骨架RMSD、覆盖和汇总 |
| `reference.py` | 参考连接关系与连续片段枚举 |
| `benchmark_common.py` | 共用文件读写、结构几何与任务记录 |
| `export_final.py` | 手动精简导出与重算入口 |
| `compact_rmsd.py` | 导出重算所需的整窗口RMSD计算 |
| `backbone_geometry.py` / `geometric_filter.py` | 主链键长、肽键几何、链内碰撞与完整受体 `0.70` VDW 碰撞过滤 |
| `structure_io.py` / `mmcif.py` / `table_io.py` / `result_storage.py` | 结构 I/O（PDB/CIF/gz/zst）、mmCIF 补型、CSV 读写与压缩存储 |
| `prepare_bundle.py` / `select_dataset.py` / `supplement_dataset.py` | 统一去冗余 `bundle` 队列准备及数据集筛选/补充脚本 |
| `../tests/` | 实验级CPU回归检查，与正式运行分开 |

运行目录中的模型输入、任务和原始结果由本目录代码生成，共享资产按`inputs_dir`引用，模型启动使用任务中保存的命令。已生成结果的任务继续保留原有输入、热点归属和实际调用参数。模型环境需提供RFD4、BoltzGen或RFdiffusion对应的安装、权重及资源；控制器和分析环境需包含NumPy、SciPy、Biopython、Gemmi、PyYAML及Zstandard。

数据集选择和补充脚本位于本目录的[select_dataset.py](select_dataset.py)及[supplement_dataset.py](supplement_dataset.py)；冗余分析、裁剪配对和序列恢复脚本位于[final_analysis](../final_analysis/README.md)。回归测试位于同级`tests/`，独立于模型入口执行。

## Model inputs

RFD4和BoltzGen每蛋白一份多热点YAML。受体保留长度加生成肽长度≥300且有多个热点时，使用最多`gpu_count`个互不重叠的固定热点组；每组只加载一次模型，每个热点完整归属于一个组。初代RFdiffusion每热点启动一个进程，在该进程内串行生成全部样本。

RFD4每个热点的`num_replicates`等于总样本预算，原生数据集按热点连续排列。BoltzGen沿用原生批次迭代，每热点的`diffusion_samples × multiplicity`等于同一预算。两者沿用各自原生迭代顺序，每次模型调用传入配置中的seed；组号不会改变seed，调度器不增加热点或batch级重设。

三模型均按实际输入长度升序进入队列，同一大靶点的不同热点组可分配到多张卡。初始批量按上述 40 GB 规则选择并整除总预算；OOM 后沿用模型原有降批机制，保留已有输出和日志。RFD4、BoltzGen 每卡一个生成任务；RFD 的可选 packing 根据运行观测安排完整热点任务。常规调度每 30 秒记录 GPU 及磁盘状态，packing 使用其配置的监测间隔；可用空间低于配置的 50 GiB 保留量时暂停派发。

生成完成后进入单独CPU分析队列，GPU继续领取下一项任务。续跑跳过已完成生成；仅缺分析的任务直接进入CPU队列。向调度器发送停止信号后停止派发，运行中的任务完成并分析后进入暂停。

RFD1在热点进程开始时初始化一次seed，串行生成使用连续随机流。输出编号从该seed开始，仅作为文件编号；分析映射为0..N−1。中断热点沿用已有完整重放策略；完整热点直接跳过。

## Residue mapping

共享输入位于`runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs`。标准化受体保留完整序列的A1..N编号，模型按`retained_ranges`选择已确定的contig。`internal_residue`对应完整受体位置，`retained_residue`对应裁剪后的位置；`residue_mapping.csv`保留原作者编号、插入码和保留标记。共享表不绑定某个模型运行，模型准备阶段将当前`run_root`写入各热点任务。

当前67例共有1,329个热点：受体残基与天然肽的最小重原子距离≤5 Å，完整受体单独SASA>0。SASA计算使用1.4 Å探针、每原子100个球面点，计算前移除天然肽、其他链和氢。缺失侧链按已有原子计算；当前与旧热点条件分别读取各自准备表，原子选择沿用其声明规则。27例裁剪、40例保留全长；裁剪边界见[PLAN第10.2节](../../rfd4/archive/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16/merlin/original_definition/PLAN.md#102-受体裁剪规则与逐例修订)。

RFD1使用同链多个contig区段，BoltzGen使用`include.chain.res_index`。RFD4的2vzg、5e33分别保留2段和7段，由脚本自动生成`receptor_gap_input.cif`以保留原编号间隔。注释CIF含当前`peptide_length`的肽占位段，因此保存在该运行的模型输入目录。连续区段使用原生contig。

每份RFD4输入保存`receptor_output_mapping.csv`，RMSD计算通过原位置与实际输出链号、残基号对应。受体不连续区段无需补建；跨区段错误成键检查保留。种子、模型权重和recycle策略原值传入原生接口。

## Analysis details

`_work/<model>/<target>/`平铺模型输入、热点任务和日志；新准备不生成shell脚本。原始结构保存在`results/<target>/`，固定组放在其`shards/`中；RFD1按热点放在`results/<target>/<hotspot>/`。原始输出格式沿用模型。完整分析表写入`results/analysis/`，任务状态和失败日志保留在`_work/`；迁入运行保留各自已记录的路径语义。公共benchmark入口完成analysis；实验`run.sh`继续执行筛选和对应final导出。

每个热点任务含源结构、参考映射、原始输出路径和样本索引规则。输入准备与调度前保留热点集合/任务归属一致性检查，防止旧8 Å额外任务混入当前5 Å条件。RFD4关闭原生metrics时仍保留缺失样本划分，跳过已有结构的重复原生评估，随后执行本实验的RMSD分析。

受体按保存映射取N/CA/C/O拟合，天然肽与生成肽在该坐标系内按N→C方向逐残基比较，不单独拟合肽。主指标为天然界面残基覆盖率：每残基四原子RMSD<2.5 Å，同时报告<2、<1.5、<1 Å；界面分母固定为天然肽与完整受体距离<5 Å的位置。覆盖率对同一天然位置取并集，另记录命中样本数和贡献热点数。

连续支持长度保留1–5。短生成肽只贡献其能支持的连续长度。辅助天然5mer窗口指标在生成长度2–4时留空；长度6–10时扫描生成肽内所有正向5mer子窗口，每样本对每个天然窗口最多计一次。分析采样前缀不超过总预算，并始终包含总预算终点。科学定义与阈值保持原设置。

旧全长对照归`rfd4/archive/20261116_linear_5mer_full_length/`，保留原定义说明。单元与真实小输入检查集中在上级`tests/`，不会由模型运行入口执行。

## Geometry filtering and export

`geometric_filter.py`接受RUN根目录及可选`--model`参数；模型可从单模型有效配置读取，从对应`_work/<model>/`任务定义读取原始结构及受体映射。运行目录须保留`settings.yaml`、热点表、任务定义及其引用的天然参考。代码不依赖本目录之外的拼接模块，生成长度和每热点预算沿用本次运行配置。

生成主链的筛选阈值由 `backbone_geometry.py` 的 `THRESHOLDS` 维护。筛选检查整条生成线性肽的 N/CA/C/O 完整性、残基内键长、原生肽键几何、自身主链（含 `≥ 1–4`）碰撞，以及**生成肽主链对受体重原子的 `0.70` VDW 碰撞（`receptor_vdw_fraction = 0.70`：RFD4 与 BoltzGen 对比同一扩散产物自带受体的全部非水重原子；初代 RFD 仅输出受体主链 4 原子，对比完整晶体参考受体的全部非水重原子）**；顺式几何不限制必须含 Pro，UNK 主链完整时参与检查。此前未含受体碰撞的旧口径归档于 `final/rfdscreening/bbscreening_benchmark/legacy_pre070/`。

以环肽参考5mer运行中的RFD4为例：

```bash
python -u -B /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/geometric_filter.py \
  /home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16 \
  --model rfd4 --workers 8

python -u -B /home/junjiechen/work/AFscreening/method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/export_final.py \
  --run /home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16 \
  --filtered \
  --destination /home/junjiechen/work/AFscreening/final/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16_filtered
```

筛选RFD或BoltzGen时，指定所属模型的RUN根目录和对应模型名；第二条命令导出该运行的筛选缓存。`--filtered`选择运行内的`results/analysis_filtered`来源；`--destination`完整指定输出目录，筛选导出使用`FINAL/<model>/<日期_测试名>_filtered`，直接在该目录写入模型结果。只使用CPU和已有分析环境。筛选本身不写final；省略导出命令的`--destination`时写入运行内`results/review/filtered`。阈值修改后重新执行筛选，导出会拒绝沿用不同阈值的旧筛选缓存。

原始生成结构、原配置与执行记录继续保存在runs。重新执行时保留seed、生成长度、样本预算、contig/受体裁剪、热点集合及原子条件、模型权重与其他科学参数；允许按当前机器调整路径和batch。批量调整按实际配置记录，随机数在批次中的分配可随之变化；逐文件字节一致用于迁移保留核对。 未筛选final位于同级`FINAL/<model>/<日期_测试名>/`。普通`export_final.py --run ...`保留现有重算与导出流程，本次调整输出路径的解释。历史混合来源缓存继续通过[merge_hotspot_analysis.py](../final_analysis/merge_hotspot_analysis.py)的导出函数交付。

数据布局为：

```text
RUN/results/analysis_filtered/<target>/complete_rmsd.npz
FINAL/<model>/<日期_测试名>_filtered/
  coverage.csv
  window_coverage.csv
  recall.csv
  filter_summary.csv
  <target>/
    residue_min_rmsd.csv
    window_min_rmsd.csv
    complete_rmsd.npz
    filter.csv
```

逐残基覆盖率以1.5 Å为主要阈值，同时报告1.0、2.0 Å。连续窗口以整个窗口RMSD<2.5 Å为主要阈值，同时报告2.0、1.5、1.0 Å。`window_coverage.csv`统计合格窗口覆盖的天然界面残基并集；`recall.csv`保留按窗口数量计算的召回率。筛选失败的样本占用原预算，RMSD为inf，不补采。

`filter.csv`固定六列：`Hotspot, Sample, Status, Metric, Value, Allowed`。每个已生成样本都会出现：通过样本为一行；不通过样本按每项违规记录一行，指标中的位置为生成肽的1起始位置，`Value`保留实测数值。`Sample`是零起始样本槽位，RFD的`design_42`在seed42运行中对应Sample=0；原始文件路径保存在NPZ的`generated_path`。无法解析或对齐的样本以`invalid`记录错误。

`filter_summary.csv`按靶点和热点汇报`Generated, Passed, Geometry_failed, Invalid`，后面三项相加等于已生成样本数。同一样本可能违反多个条件，请用汇总表计数。尚未生成的槽位不计入Generated；未完成预算的靶点仍导出已有样本的filter.csv，但不纳入覆盖率汇总。整条生成片段被筛掉时，其局部子段也不再贡献覆盖。

## RFD4 batch 历史继承

调度器在每个新生成组启动前，读取同受体已成功结束的 `generation_attempts.yaml`。优先采用相同有效输入长度（含 compile padding）的成功 batch；没有同长度记录时，选择最近长度，同距离优先较长输入，并采用该长度下更小的成功 batch。起始 batch 不超过当前配置上限，且始终整除每热点样本预算。更长输入仍保留现有 OOM 降批、未完成组归档和整组重跑机制。

同一运行的组自动共享历史。跨长度运行可在 `rfd4` 中设置一条 `batch_history_glob`，匹配历史输出根目录，例如 `../runs/rfd4_*mer`；相对路径以配置文件目录解析。跨运行仅复用相同受体文件/长度/分段、模型配置和已记录 GPU 显存容量的历史；不采用失败、OOM 或尚未结束的尝试。无需建立额外缓存，实际起始 batch 与来源记录在新尝试的 `batch_inheritance` 中。RFD4 的历史不会用于 BoltzGen 或 RFD。

该改动仅影响启动后的新调度器；已运行的 Python 调度器保持当前代码，后续阶段自然启动时加载更新。seed、每热点样本数、热点归属和模型科学参数保持不变。
