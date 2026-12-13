# BBscreening benchmark目录调整方案

更新日期：2026-11-25。状态：目录迁移、代码适配与核验已完成。

本方案记录本轮讨论确认的目录组织。用户已授权执行目录迁移、代码与配置适配及相应验证；实施使用已有科学结果。

## Summary

- 三个根目录统一使用`rfdscreening/bbscreening_benchmark/<model>/<日期_测试名>/`，模型为`rfd`、`rfd4`和`boltzgen`。
- 每个实验的`config.yaml`与`run.sh`放在同一目录；YAML表达该实验完整测试集的运行条件，bash脚本调用对应实现并在完成所需分析后导出到对应final。当前热点条件调用公共benchmark；`old_hotspot`调用实验内的独立复现代码。
- 原始Merlin配置、源码、续跑、refresh与执行记录统一放在实验内的`merlin/`。当前标准配置直接描述完整实验，历史执行操作由Merlin记录保存。
- 公共实现按原有分组归入`scripts/benchmark_model/`与`scripts/final_analysis/`；薄启动脚本留在实验目录。旧热点复现实现单独放在对应METHOD实验的`reproduction/`，与Merlin原始记录分别保存。
- 旧RFD4热点条件使用`old_hotspot_bb_ca_tsr_k16`后缀；当前条件统一使用`bb_ca_tsr_k16`等参数名称，撤去`hotspot_changed`标记。
- 原始结果去掉重复模型名和`raw`包装层；RFD4保留`inference_samples/<sample>/`原生结构。分析按`analysis{,_filtered}/<target>/`组织，靶点目录内保留`complete_rmsd.npz`及已有明细，实验级汇总放在相应分析阶段根目录。
- 历史继承来源的导航链接移入`_work/sources/`，NPZ引用迁移后的真实结构实体；运行路径按字段用途更新，下游已保存的科学来源身份保持。
- 相同PDB清单放入`shared/`，保留输入顺序。原始实验日期、科学身份、参数、样本及现有结果保持对应。

## Index

- [Scope](#scope)：范围与三处目录职责。
- [Naming](#naming)：日期、热点与测试名称。
- [Definitions](#definitions)：配置、启动脚本、公共代码和Merlin记录。
- [Old-hotspot reproduction](#old-hotspot-reproduction)：旧热点选择规则与实验内复现代码。
- [Shared inputs](#shared-inputs)：PDB清单与运行输入。
- [Runs](#runs)：原始输出、分析缓存与历史数据。
- [Final](#final)：最终结果与比较图。
- [Migration map](#migration-map)：现有目录归属。
- [Implementation](#implementation)：路径与代码适配范围。
- [Path fields](#path-fields)：当前可读路径、历史文本与科学身份的处理。
- [Downstream caches](#downstream-caches)：fragment_stitch已保存来源与缓存。
- [Documentation updates](#documentation-updates)：实施完成时同步的仓库文档。
- [Execution and verification](#execution-and-verification)：后续实施与核验。
- [Completion](#completion)：2026-11-25实施结果与验证记录。

## Scope

仓库根目录为`/home/junjiechen/work/AFscreening`。下文以`METHOD`、`RUNS`、`FINAL`分别表示：

| Root | Destination | Content |
| --- | --- | --- |
| METHOD | `method_development/rfdscreening/bbscreening_benchmark/` | 标准实验配置、启动脚本、公共源码、旧热点专属复现代码、说明与Merlin原始运行记录 |
| RUNS | `runs/rfdscreening/bbscreening_benchmark/` | 完整科学输入、原始输出、分析缓存、生效参数、实际执行状态与工作材料 |
| FINAL | `final/rfdscreening/bbscreening_benchmark/` | 已交付的结果表、NPZ、正式图件与结果说明 |

本次整理涵盖线性与环肽参考benchmark、RFD4热点与参数实验、相关诊断和比较分析。`target/`、`20261023_rfd4_surface/`和`fragment_stitch/`维持各自归属，更新它们实际使用的benchmark引用。

原始实验和比较保持科学身份。目录迁移使用已有结果；新增标准完整配置用于后续独立复现。已有运行的`settings`、`run`和样本记录继续保存实际执行事实。

## Naming

模型目录内直接放置日期测试目录，避免再增加日期、数据集、benchmark、hyperparams等包装层。`linear`和`cyclic`表示参考数据集；生成片段的拓扑由配置与实验说明明确记录。

日期沿用原实验标识。后续启动、补跑、归档及目录归并日期记录在执行历史中。k8的原标识为`20261123`，2026-11-24的启动时间保留在Merlin记录中；k16热点修订实验沿用`20261122`。

下表花括号表示并列条目，所有生成测试条目均为目录，并保存同目录的`config.yaml`与`run.sh`。

| Model | Test | Scope |
| --- | --- | --- |
| rfd | `20261116_linear_5mer` | 完整线性参考测试集 |
| rfd | `20261117_cyclic_5mer` | 完整环肽参考测试集 |
| rfd | `20261125_cyclic_{3,4}mer` | 已有两份长度配置分别对应的完整测试集 |
| boltzgen | `20261116_linear_5mer` | 完整线性参考测试集 |
| boltzgen | `20261117_cyclic_5mer` | 完整环肽参考测试集 |
| rfd4 | `20261116_linear_{3,4,5,6,7,8}mer_old_hotspot_bb_ca_tsr_k16` | 原线性热点条件 |
| rfd4 | `20261117_cyclic_{3,4,5,6,7,8}mer_old_hotspot_bb_ca_tsr_k16` | 原环肽参考热点条件 |
| rfd4 | `20261122_linear_{3,4,5,6,7,8}mer_bb_ca_tsr_k16` | 当前热点规则的完整线性测试集 |
| rfd4 | `20261122_cyclic_{3,4,5,6,7,8}mer_bb_ca_tsr_k16` | 当前热点规则的完整环肽参考测试集 |
| rfd4 | `20261123_{linear,cyclic}_5mer_bb_ca_tsr_k1` | 两套完整参数测试 |
| rfd4 | `20261123_{linear,cyclic}_5mer_bb_ca_tsr_k8` | 两套完整参数测试，保留11月23日原标识 |
| rfd4 | `20261124_cyclic_5mer_bb_ca_tsr_k4` | 已有环肽参考参数测试 |
| rfd4 | `20261124_cyclic_5mer_bb_ca_tsr_k16_seed142` | 环肽参考独立seed测试 |
| rfd4 | `20261125_linear_5mer_bb_ca_tsr_k16_seed142` | 线性参考独立seed测试 |
| rfd4 | `20261123_test_cyclic_5mer_bb_ca_tsr_k1` | 原5靶点、109热点试验 |
| rfd4 | `20261124_k1_step_diagnostic` | 原单热点四条件诊断 |
| rfd4 | `20261124_sampling_validation` | 原5热点、12条件验证 |
| rfd4 | `20261124_tsr_geometry_quality` | 已有原始片段几何分析 |

本轮热点原子规则更新作用于RFD4，RFD与BoltzGen沿用各自残基层面的热点定义。历史8 Å、全长受体、seed-by-design及seed-shift等条件继续记录各自变量和原实验日期。历史归档日期只作为执行记录，不能替代原实验日期。

当前条件名称统一撤去`hotspot_changed`。旧条件显式使用`old_hotspot`，说明与配置保留旧热点规则及输入来源，并通过实验内代码复现。现行公共`run_benchmark.py`采用当前热点准备实现，无法直接复现旧热点选择。标准配置中的k值继续明确为`bb_ca_tsr_k`，与模型其他参数区分。

## Definitions

```text
METHOD/
├── PLAN.md
├── README.md
├── shared/
│   ├── linear_original_pdb_paths.txt
│   ├── linear_imported_pdb_paths.txt
│   ├── cyclic_original_pdb_paths.txt
│   ├── cyclic_imported_pdb_paths.txt
│   └── dataset_definitions/
├── scripts/
│   ├── benchmark_model/
│   │   ├── run_benchmark.py
│   │   ├── benchmark_common.py
│   │   ├── 1_run_rfd4.py
│   │   ├── 2_run_bg.py
│   │   ├── 3_run_rfd.py
│   │   ├── scheduler.py
│   │   └── 既有输入准备、运行、分析、缓存、筛选及导出模块
│   ├── final_analysis/
│   │   └── 既有汇总、几何诊断、来源分析及绘图模块
│   └── tests/
│       └── 既有公共测试
├── rfd/
│   └── <日期_测试名>/
├── boltzgen/
│   └── <日期_测试名>/
├── rfd4/
│   └── <日期_测试名>/
└── comparisons/
    └── <日期_比较名>/
```

`dataset_definitions/`用于现有数据集定义和说明的成组材料，单文件直接以含日期与用途的名称保存。当前流程的专用Python代码按职责进入上述两个公共实现目录，同名模块按用途命名；相关测试沿既有功能归组。旧热点复现代码归对应实验的`reproduction/`，实验目录保留薄bash启动脚本。

每个实验的组织为：

```text
<日期_测试名>/
├── README.md
├── config.yaml
├── run.sh
└── merlin/
    └── <原实例或运行标识>/
        └── 原始配置、源码、启动文本、续跑、refresh及执行记录
```

### Standard configuration

`config.yaml`表达该实验对应的完整测试集和标准参数。完整线性benchmark采用67靶点、1,329热点；完整环肽参考benchmark采用24靶点、588热点。每热点样本量、长度、seed、输入顺序、模型参数、评价条件及输出位置按该实验定义显式保存。pilot、单热点诊断和参数矩阵保持其各自完整声明范围。

当前热点的标准k16配置直接描述完整测试集。历史上368/176个修订热点的子集配置、继承来源和分机执行过程归入历史记录；标准生成入口按完整条件运行。当前根配置中撤去remaining、refresh等历史调度配置，原文件保存在`merlin/`内相应运行标识下。

历史运行的有效参数和状态保持实际含义。既有混合来源结果、已完成样本和数值缓存继续保存；标准配置的整理不会重写历史样本的执行来源。

### Old-hotspot reproduction

每个`old_hotspot`实验的README说明旧热点选择方式、完整输入队列、原子表、代码来源及复现命令。其`config.yaml`仍描述该旧条件的完整测试集，`run.sh`调用同实验目录内的独立复现实现。

```text
METHOD/rfd4/<日期>_<dataset>_<L>mer_old_hotspot_bb_ca_tsr_k16/
├── README.md
├── config.yaml
├── run.sh
├── reproduction/
│   ├── run_benchmark.py
│   ├── gen_hot.py
│   ├── benchmark_common.py
│   ├── prepare_cyclic.py
│   ├── 1_run_rfd4.py
│   └── 该旧实验复现所需的输入准备、模型调用及运行依赖
└── merlin/
    └── 原始配置、源码、执行及归档记录
```

旧热点选择分为残基纳入与原子指定两步：

1. 在该条件保留的受体残基中，使用残基重原子到天然肽重原子的最小距离及受体单独SASA筛选。当前归入old_hotspot的共同benchmark范围沿用距离≤5 Å、SASA>0、1.4 Å探针和100个球面采样点；裁剪及原生编号映射沿原配置。历史8 Å/全长条件继续按其独立配置记录。
2. 入选残基按氨基酸类型固定指定原子：Gly、Pro为`ALL`，Ala为`CB`，其他氨基酸为当时的固定TIP原子组。旧代码记录缺失TIP原子，保留所指定的组身份；缺失TIP原子的位点按上述残基纳入条件保留，完整声明原子组交给当时的模型输入准备流程。

旧TIP原子表如下，顺序沿当时实现保留：

| Residue | Old atoms |
| --- | --- |
| Gly / Pro | `ALL` |
| Ala | `CB` |
| Trp | `CG,CD1,CD2,NE1,CE2,CE3,CZ2,CZ3,CH2` |
| His | `CG,ND1,CD2,CE1,NE2` |
| Tyr | `CZ,OH` |
| Phe | `CG,CD1,CD2,CE1,CE2,CZ` |
| Asn | `CB,CG,OD1,ND2` |
| Asp | `CB,CG,OD1,OD2` |
| Gln | `CG,CD,OE1,NE2` |
| Glu | `CG,CD,OE1,OE2` |
| Cys | `CB,SG` |
| Ser | `CB,OG` |
| Thr | `CB,OG1` |
| Leu | `CB,CG,CD1,CD2` |
| Val | `CG1,CG2` |
| Ile | `CB,CG2` |
| Met | `SD,CE` |
| Lys | `CE,NZ` |
| Arg | `CD,NE,CZ,NH1,NH2` |

现行公共实现根据侧链组与主链组到天然肽的距离选择TIP/CB或BB，并使用扩展后的Ile、Thr、Tyr原子表。这些变化会改变模型收到的热点条件，因此old_hotspot的输入准备和模型条件构建由实验内复现代码负责。共享当前`run_benchmark.py`保持当前规则，旧规则实现随所属实验保存。

复现代码取自与该旧实验匹配的已保留源码，包含实际需要的依赖与验证逻辑；按新布局适配路径和输出。局部入口及导入应明确使用该实验的旧热点实现，避免读取共享当前原子表或当前选组函数。`merlin/`保存原始历史文本，`reproduction/`保存用于实际复现的可调用代码；README记录两者对应关系。分析、筛选和final导出在科学口径一致时复用公共模块。

12个old_hotspot条件继续各自保存`reproduction/`。已抽查的部分Merlin源码文件相同，逐实验仍按其实际来源确认依赖和版本；共享分析按上述边界复用。此次整理维持已确认的实验内代码归属。

本次规则核对来源保留于共享旧热点复现模块 [scripts/old_hotspot/](scripts/old_hotspot/) 及 [当前选组实现](scripts/benchmark_model/benchmark_common.py)（原 12 套重复 `reproduction/` 与 Merlin 源码快照已于 2026-12-08 归并清理）。

### Launcher and export

`run.sh`从自身位置读取`config.yaml`；当前热点实验调用公共实现，old_hotspot实验调用同目录`reproduction/run_benchmark.py`。完成benchmark、该实验所需的分析与筛选后，再调用现有导出代码写入对应FINAL。不同参数实验遵循共同的配置和运行规范。

脚本保持现有失败即退出行为。当前使用`exec`转交benchmark的启动脚本改为顺序调用，使末尾导出命令能够执行。解释器和外部模型位置沿用已有环境配置。

已有JSON人工配置在整理时转换为YAML，并同步适配对应公共入口的配置参数。标准运行配置与实际生效记录各自保留一份。分析实验的bash入口执行其声明的分析流程。

本轮已按上述职责迁移定义和适配入口，目录与引用核验正在进行。已有科学结果直接迁移；后续独立标准测试由同目录`run.sh`完成计算和导出。

### Merlin records

原始Merlin记录的固定入口名称为`merlin`，与当前`config.yaml`、`run.sh`同级。有多个实例、原运行或refresh时，在`merlin/`内部沿原标识区分，避免覆盖同名配置和状态。

归入其中的内容包括原始配置、源码、启动脚本、生效参数、任务及执行状态、续跑和refresh记录、归档回执。原记录保留当时的路径与版本信息，当前标准入口使用新的可解析路径。

结构、NPZ、逐样本大表、完整残基映射和科学缓存继续归所属RUNS，通过记录中的来源说明关联。现有`_work/migration/`含原始记录与科学数据两类材料，按实际内容分别归位。跨实验共用的同一原始记录保留一个实体，在各自`merlin/`说明中引用。

本地独立执行记录继续保存在RUNS，按实际来源记录。仅存在历史证据的条件保留历史身份及其运行材料。

## Shared inputs

人工配置通过相对路径引用共享PDB清单。清单去重保留文件内容、目标成员和原顺序；输入PDB路径不同的同规模队列先分别保存。

| Lists | Verified relation | Treatment |
| --- | --- | --- |
| 线性k1、线性seed142 | 清单文本完全相同 | 共用`linear_imported_pdb_paths.txt` |
| 原环肽队列、环肽k4 | 清单文本完全相同 | 共用`cyclic_original_pdb_paths.txt` |
| 原线性队列、迁入线性k1 | 均67例，路径根不同 | 原始与迁入清单分别保存 |
| 原环肽队列、迁入环肽k1 | 均24例，路径根不同 | 原始与迁入清单分别保存 |
| 环肽refresh清单 | 19例历史子集 | 保存在对应Merlin执行记录中 |
| 环肽pilot清单 | 5例独立科学队列 | 保留独立清单；仅在确有共享时归入shared |

上述比较只确认清单文本关系。需要进一步归并路径不同的清单时，核对其实际结构、成员和顺序后再确定共享归属。

完整受体、参考结构、准备输入和数据集筛选证据位于RUNS/shared。原七套共享输入按实际版本保留；当前名称撤去`hotspot_changed`，原名称及子集含义在来源说明中记录。新标准配置引用完整当前热点输入，历史子集输入继续作为运行证据。

原线性数据集的selection、supplement、redundancy及共同表格集中到对应shared数据集，避免按模型重复保存。共享路径搬迁时同步更新实际链接与读取方。

## Runs

RUNS按与METHOD对应的模型、日期测试名保存完整科学数据。跨模型比较放在`comparisons/`；模型专属参数、长度、seed比较放在所属模型目录。

RFD4运行示例：

```text
RUNS/rfd4/20261122_linear_3mer_bb_ca_tsr_k16/
├── README.md
├── settings.yaml
├── run.yaml
├── results/
│   ├── 1czy/
│   │   └── inference_samples/
│   │       └── <sample>/
│   │           └── <sample>_generated.cif.zst
│   ├── analysis/
│   │   ├── 已有实验级汇总文件
│   │   └── 1czy/
│   │       ├── complete_rmsd.npz
│   │       └── 已有靶点级CSV或CSV.gz明细
│   └── analysis_filtered/
│       └── 1czy/
│           └── complete_rmsd.npz
└── _work/
    ├── rfd4/
    │   └── 当前任务分组、清单及工作材料
    ├── sources/
    │   └── 1czy -> <旧热点运行/results/1czy的相对链接>
    └── 日志及归档记录
```

### Native outputs

将`results/<model>/<target>/raw/`调整为`results/<target>/`，去掉重复模型名和`raw`包装层。RFD4的`inference_samples/<sample>/`由原生模型使用，继续保留其内部文件和采样身份。

RFD与BoltzGen同样去掉重复模型名和`raw`包装层，保留各自必要的原生分组：RFD热点目录用于区分`design_*`输出，BoltzGen已有原生分片保持。科学样本文件名、压缩格式和内容保持。

### Source references and scanning

已有历史混合池的`results/<model>/<target>/source`导航链接移入所属运行的`_work/sources/<target>`，链接目标为迁移后old_hotspot运行的`results/<target>`。`results/<target>`只保存本运行实际生成的结构，导航链接位于其扫描树之外。

compact NPZ中的继承样本`generated_path`及相关读取字段，沿现有格式约定指向迁移后的old_hotspot真实实体；`_work/sources/`用于来源导航。各项引用保留原热点、样本及选择关系，继承结构保持一份实体。这些安排服务于已完成历史数据的读取，标准完整配置仍直接生成该实验完整队列。

`compact_rmsd.sample_paths()`已经支持不含`raw`的路径：它取`generated_glob`第一个通配符之前的固定路径作为扫描根。迁移保留该逻辑及样本正则过滤：

| Task | Generated output | Scan root |
| --- | --- | --- |
| RFD4未分片 | `results/<target>/inference_samples/<sample>/...` | `results/<target>/inference_samples/` |
| RFD4分片 | `results/<target>/shards/<group>/inference_samples/<sample>/...` | 分组任务的`**`表达式对应`results/<target>/` |

分片目录、原生样本名称和任务所有权保持；各任务按其实际表达式扫描。核对范围包括未分片与分片样本的发现、样本编号及重复检查。

当前chembio环境中的`Path.rglob`递归跳过目录软链接；调度和归档中的`glob.glob(..., recursive=True)`会沿目录软链接递归。迁移通过上述来源链接位置分离处理这两类扫描行为，保留现有表达式和任务归属检查。

### Work records and filter interface

保留`_work/<model>/<target>`、`_work/<model>/tasks.csv`及现有`archive/<model>/<owner>`记录组织。结果层和工作记录层分别按其用途组织，当前任务与归档读取逻辑继续复用。

`geometric_filter`入口改为接收RUN根目录。模型身份由实验配置显式提供，或从保存的单模型设置读取；处理原多模型执行记录时显式指定本次模型。模型、靶点和热点成员继续与任务记录核对。

输出归属检查从`RUN/results/<model>`适配为`RUN/results`，保持任务模型及输入成员校验。`_work/<model>/*/*.task.yaml`读取继续沿用。现有历史跨来源分析按已经选定的任务与缓存处理，当前完整标准运行使用本实验生成的结果。

### Analysis data

分析统一按“分析阶段 → 靶点”组织。撤去重复模型层，保留靶点层及固定文件名：

| Current relative path | Destination relative path |
| --- | --- |
| `results/analysis/<model>/<target>/complete_rmsd.npz` | `results/analysis/<target>/complete_rmsd.npz` |
| `results/analysis/<model>/<target>/<已有明细文件>` | `results/analysis/<target>/<原文件名>` |
| `results/analysis/<model>/<实验级汇总文件>` | `results/analysis/<原文件名>` |
| `results/analysis_filtered/<model>/<target>/complete_rmsd.npz` | `results/analysis_filtered/<target>/complete_rmsd.npz` |

示例中的正确靶点ID为`1czy`，目标路径为`analysis/1czy/complete_rmsd.npz`。全部科学标识沿用原大小写和内容。同一靶点的缓存与已有明细放在一起，靶点当前仅有一份NPZ时也保留该目录；两个分析阶段采用相同的靶点组织方式。

完整线性参考集对应67个靶点目录，环肽参考集对应24个。早期RFD线性分析每个靶点已有NPZ与9份CSV/CSV.gz明细，继续成组保留；已有实验级汇总放在对应`analysis/`或`analysis_filtered/`根目录。

当前`geometric_filter.py`为每个靶点写出一份`complete_rmsd.npz`。该文件包含RMSD、筛选记录、样本状态、窗口/残基最小值、结构来源路径和元数据；原始结构坐标保存在CIF/PDB中。`analysis_filtered/`按现有产物保存，`filter.csv`、窗口/残基明细和实验级覆盖率等可读表格继续由`export_final.py`导出到final。

旧联合运行先按模型明确归属，再整体迁移各靶点的缓存与明细，保留已有分析数值、失败样本、原始预算槽位和来源关系。读取方使用已有metadata中的`model`、`complex_id`，更新依赖父目录推断身份或运行根目录的代码。

### Historical results

完整标准配置与历史实际运行各自保存职责：原`settings`、`run`、分组、batch、seed和样本来源保留执行事实，历史原配置归入Merlin记录。已有k16完整结果继续保留历史新增与继承来源；source导航链接归入`_work/sources/`，缓存中的实际读取路径按新实体位置更新。

历史full_length/8 Å、RFD seed-by-design、BoltzGen seed-shift、暂停侧链约束实验的现存材料保持其独立条件。仅有输入或部署记录的任务按已有材料归位，完成范围由记录说明。

旧联合状态、跨长度控制记录和历史final快照保留一次，放在相应历史运行记录或RUNS的所属`_work/`中；各模型结果分别归位。

## Final

FINAL采用`<model>/<日期_测试名>/`；筛选结果继续使用同级`<日期_测试名>_filtered/`。目录内直接放置结果文件，撤去重复模型层及通用包装层。

```text
FINAL/rfd4/<日期_测试名>_filtered/
├── README.md
├── coverage.csv
├── recall.csv
├── window_coverage.csv
├── filter_summary.csv
├── 1czy/
│   ├── complete_rmsd.npz
│   ├── residue_min_rmsd.csv
│   ├── window_min_rmsd.csv
│   └── filter.csv
└── figures/
```

各文件按实验实际产物保留。final以实验级汇总和图件作为阅读入口，靶点目录继续保存NPZ与配套可读表格，供现有绘图和结果包使用。现有run/final NPZ硬链接在迁移后保持对应，跨文件系统时沿用已有复制方式；数值与来源关系保持完整。

两个k8未筛选目录当前仅含README，其说明并入对应实验结果索引，保留未筛选缓存的实际留存情况。迁移承接已有final结果；后续运行由标准`run.sh`按其完整流程导出新结果。

三模型比较归入`FINAL/comparisons/20261124_rfd_rfd4_boltzgen/`。RFD4专属TSR、长度、seed比较及seed42+142合并分析归所属`rfd4/`。比较目录可直接使用`linear.csv/.png/.pdf`与`cyclic.csv/.png/.pdf`，减少单文件目录；合并seed分析继续保存其独立汇总并引用两个生成来源。

## Migration map

下表现有路径相对`method_development/rfdscreening/`；同名RUNS/FINAL按实际内容对应迁移。

| Existing group | Destination and handling |
| --- | --- |
| `20261116_bbscreening/benchmark_model/` | `METHOD/scripts/benchmark_model/` |
| `20261116_bbscreening/final_analysis/` | `METHOD/scripts/final_analysis/` |
| 原数据集、冗余、序列和结构分析Python脚本 | 按生成准备或分析职责归入上述公共代码分组 |
| 当前流程的专用Python运行、诊断和分析脚本 | 归公共代码分组；实验内保留调用它们的`run.sh`与`config.yaml` |
| old_hotspot条件的匹配复现源码 | `METHOD/rfd4/<old_hotspot测试>/reproduction/`，由该实验`run.sh`调用；原始历史记录保留在`merlin/` |
| 原benchmark公共测试 | `METHOD/scripts/tests/`；功能内已有测试保留合理分组 |
| `20261116_bbscreening`三模型5mer | 拆为各模型`20261116_linear_5mer`；RFD4名称补全`old_hotspot_bb_ca_tsr_k16` |
| `20261117_bbscreening_cyclic`三模型5mer | 拆为各模型`20261117_cyclic_5mer`；RFD4名称补全`old_hotspot_bb_ca_tsr_k16` |
| 原线性、环肽RFD4其他长度 | 所属模型下的带日期、长度及`old_hotspot_bb_ca_tsr_k16`测试 |
| `20261122_bbscreening_rfd4_hotspot_changed_{linear,cyclic}` | `rfd4/20261122_<dataset>_<L>mer_bb_ca_tsr_k16/`，覆盖3–8mer |
| `20261123_rfd4_hyperparams`中的k16 | 归回上述11月22日相同条件，每份实体迁移一次 |
| 同组k1、k8、seed142、pilot及诊断 | 按Naming表对应日期与科学身份直接归入rfd4 |
| `20261124_bbscreening_rfd4_tsr_k4_cyclic` | `rfd4/20261124_cyclic_5mer_bb_ca_tsr_k4/` |
| `20261125_bbscreening_rfd_cyclic_lengths` | `rfd/20261125_cyclic_3mer/`与`rfd/20261125_cyclic_4mer/`；共同执行记录保留一次 |
| `20261124_rfd4_tsr_geometry_quality` | `rfd4/20261124_tsr_geometry_quality/` |
| `20261124_backbone_filtered_coverage` | `comparisons/20261124_backbone_filtered_coverage/` |
| `20261124_rfd_rfd4_boltzgen` | 三模型比较归comparisons，模型专属比较归rfd4；原完整比较说明更新为相应导航 |
| 各处原Merlin定义、源码与执行记录 | `METHOD/<model>/<test>/merlin/`，按实际来源归并 |
| 原共享输入及数据集证据 | `RUNS/shared/`，定义与共享PDB清单在`METHOD/shared/` |

## Implementation

后续修改以既有实现为基础，范围如下：

| Area | Required change |
| --- | --- |
| 标准配置 | 拆出模型专属完整配置；统一YAML；更新共享清单、完整输入与RUNS/FINAL位置 |
| 同目录启动脚本 | 当前条件调用公共实现，old_hotspot调用实验内复现实现；顺序导出final，保留既定计算参数与失败传播 |
| 旧热点复现代码与说明 | 在所属METHOD实验中保存匹配的旧实现及必要依赖，记录固定TIP规则并适配路径；当前公共热点实现维持现有职责 |
| `benchmark_common.protein_root`及三个模型runner | 去掉结果路径中的模型与raw包装，更新传给模型的输出路径和扫描表达式 |
| `export_final.py`、`geometric_filter.py` | 适配`analysis{,_filtered}/<target>/complete_rmsd.npz`读写；筛选入口接收RUN与明确模型身份，保持成员及输出归属校验；final导出采用外层模型归属 |
| `merge_hotspot_analysis.py`、`refresh_expanded.py` | 适配历史结果迁移与缓存读取，保持原数值和来源；历史合并属于已有结果维护 |
| `compact_rmsd.py`、调度与`group_archive.py` | 保留固定前缀扫描和任务表达式，适配结果、缓存及归档引用；历史source链接置于输出扫描树之外 |
| 分析与绘图 | 更新来源映射和读取路径；run按分析阶段与靶点读取缓存及已有明细，final按实验与靶点读取导出文件 |
| 脚本导入、根路径定位及测试资源 | 适配新的公共代码位置和实验深度 |
| `fragment_stitch`等下游 | 更新源码引用和已持久化的有效路径、清单及输入快照；CSV靶点组撤去模型层后同步适配RUN根目录解析，保留文件名、source_id、固定起点和数值缓存 |
| `scripts/merlin_archive.py` | 更新所捕获的公共源码位置，继续使用仓库级唯一实现 |
| 仓库布局文档、README及项目导航 | 按Documentation updates清单指向新实体位置，保留历史记录的日期、状态和来源 |

迁移靶点目录时保留NPZ与已有明细文件名及数值内容；跨运行根目录迁移时同步适配实际读取的结构、任务及输入路径。历史Merlin文本保留当时执行事实。现有来源链接和硬链接按新实体位置维护，撤去已由统一实体替代的重复导航入口。

### Path fields

按原实体到新实体的映射更新当前实际读取字段。映射同时覆盖实验根目录变化、原始结果的模型/raw层撤去及分析缓存与明细组的模型层撤去，并明确各类字段的用途。

| Record | Fields or content | Treatment |
| --- | --- | --- |
| 当前操作用`.task.yaml`、`hotspot_groups.yaml` | `command`中的`out_dir`、`inference.output_prefix`、输入/工作路径，`generated_glob`、任务路径与summary引用 | 更新实际命令参数和定位字段，保持分组、热点及样本含义 |
| 当前任务的`results_dir` | 经核对后的分析输出或旧格式结果位置 | 按其真实用途映射，分别处理原始输出与分析输出 |
| compact NPZ | `generated_path`、`metadata_json.task_paths`、`task_rows`及`merge_sources`内实际使用的结构、输入和来源缓存路径 | 更新定位字段；数值、顺序、样本状态与科学身份保持；字符串数组保留完整新路径长度 |
| 当前生效配置、来源表和输入快照 | 用于加载数据的路径、解析后的输入与文件记录 | 与迁移后的实际文件同步，参数和科学条件保持对应 |
| `merlin/`原始文本、历史日志与原始命令 | 当时机器路径、实际命令及执行事实 | 原样保留，在说明中关联当前位置 |
| 科学身份与纯数值数据 | `source_id`、固定起点身份/索引、残基与样本编号、坐标、连接和RMSD等 | 保留已有值；实际文件访问使用对应定位字段 |

同一旧路径字符串可能出现在当前定位字段、历史证据和科学身份中；更新按上述字段语义处理。外部模型权重与环境位置按既有配置保留。run/final共享NPZ在路径元数据适配后继续关联同一有效缓存，保持科学数值一致。

### Downstream caches

`fragment_stitch`的适配同时覆盖源码和已经保存的输入。当前已核对到91份父队列配置及57例3mer补充研究；实施时沿实际案例配置和来源引用覆盖相关后续缓存副本。这两个数量描述不同范围，保持父子引用关系。

CSV来源读取中有三处依赖旧目录深度：`prepare_cohort.py::pool_samples()`、`study_cohort.py::resolve_source_inventory()`和`trials/20261125_3mer_supplement/prepare.py`。当前通过CSV路径的`parents[4]`定位RUN根；新路径`RUN/results/analysis/<target>/samples.csv`对应`parents[3]`。迁移时统一适配这些读取方对RUN根目录的解析，同步更新已保存的CSV/JSON来源定位字段；任务和summary仍从`_work/<model>/<target>/`读取。

| Artifact | Operational fields |
| --- | --- |
| `sources.csv`、`source_inventory.csv` | 当前解析的`source`、`evidence`、结构`path` |
| `fragments.txt` | 按原顺序保存的结构路径 |
| `_work/prepared_library.json` | `input_paths`、`fragments[].path`、`records[].path` |
| `supplemental_provenance.json` | 当前summary的`source`及`native_config` |
| `source_mappings.json` | `source`、实际使用的父映射引用，以及`task_row`内`run_root`、受体与残基映射路径 |
| 案例及父级配置、settings | `source_cache`、`source_inventory`、`metadata_sources`及实际benchmark/shared引用 |
| `preparation.json`与`_work/input_resolution/` | 当前输入/任务/样本快照、文件记录及实际解析结果 |

`source_id`中包含旧结构路径文字，但该字段已作为来源身份使用。迁移保留其值以及对应固定起点的`source_ids`、索引和顺序，更新`path`等用于文件访问的字段。`original_source`保留原解析来源含义；涉及历史与当前来源比较时，按本次实体映射对照。当前已解析到summary的来源继续使用实际summary，保留原CSV的解析历史。

`prepared_fragments.npz`的坐标和连接数组、`per_sample_rmsd.npz`的数值内容保持。其文件入口发生移动时更新引用。当前准备输入快照随实际路径及文件记录同步，避免单纯目录变化触发有效文库的重建；历史原始记录继续保留。

后续普通核验覆盖：`fragments.txt`与`prepared_library.json.input_paths`一致且结构可读；父文库与补充文库的定位更新一致；来源身份、起点索引、坐标、连接及热点/样本成员保持。目录迁移复用已有准备缓存。

### Documentation updates

实施完成后更新以下当前入口。计划阶段只记录目标，历史文档保留原实施事实。

| Document | Update |
| --- | --- |
| `doc/methods/data_layout.md` | 更新BBscreening结果树、METHOD/RUNS/FINAL映射，以及run按分析阶段/靶点保存数据、final提供可读汇总和靶点导出的职责；保留其他RFD研究的独立布局 |
| `src/rfdscreening/README.md` | 更新benchmark运行说明链接和模型归属，指向新的公共入口与实验定义 |
| `doc/project/RFDscreening/rfdscreening.md` | 更新当前导航和结果入口，保留各日期实验的事实与科学数值 |
| 根目录`AGENTS.md` | 增加BBscreening按需阅读入口，明确旧热点使用所属实验的`run.sh`和`reproduction/` |
| 各实验README与结果索引 | 更新标准配置、共享清单、运行、final、Merlin及独立复现入口 |
| `doc/project/RFDscreening/archive/directory_migration_plan.md` | 保留2026-11-24迁移记录及后续方案/完成记录链接（2026-12-08 归档至 `archive/`） |

已有有效的上层链接继续保留。仓库根README当前指向`src/rfdscreening/README.md`的链接可沿用。

## Execution and verification

本轮按已获授权的以下步骤实施，完成范围与核验结果在收尾时记录：

1. 根据本方案及当前工作区确定文件归属，保留已有未提交修改；核实实际执行任务与写入状态。
2. 集中当前公共源码和相关测试，整理每个实验的完整`config.yaml`、同目录`run.sh`与`merlin/`记录；为old_hotspot实验分别保存匹配的`reproduction/`代码和旧热点规则说明。
3. 归并相同PDB清单，明确当前完整输入与旧热点输入，更新配置相对引用。
4. 按模型、原日期与科学条件迁移已有RUNS/FINAL实体；去掉原始结果的模型/raw包装，分析目录撤去模型层，按靶点整体迁移NPZ与已有明细，实验级汇总归入相应分析阶段根目录。
5. 按Path fields同步更新当前定位字段和下游已保存清单、缓存入口及输入快照；source导航链接移入`_work/sources/`，维护实际来源链接和硬链接。
6. 核对各实验的靶点、热点、样本身份、预算和完成范围，确认既有缓存数值及结构内容保持；历史条件、失败样本、下游source_id和固定起点保持。
7. 运行受影响的配置、路径、缓存、筛选、归档和导出已有测试，覆盖未分片与分片扫描、来源隔离、按靶点组织的缓存与明细、CSV来源到RUN根目录的解析，以及下游持久化输入的实际读取。旧热点复现核对当年原子组与生成条件，覆盖Gly/Pro、Ala、Ile/Thr/Tyr及缺失TIP原子情况，确认调用实验内的匹配实现。
8. 按Documentation updates更新当前文档与导航，检查结果链接并记录实际完成范围。

2026-11-24的既有核验记录包含14,766个去重任务路径、1,150,200个不同结构路径及2,300,400次`generated_path`引用，范围为当时24组k16合并缓存。这些是历史核验口径；本次迁移按当前实际文件与引用统计范围。依据见[既有完整性记录](../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/_work/directory_migration/runs_integrity_audit.json)。

目录迁移使用已有科学数据。GPU生成、完整benchmark重跑及评价定义变更按其任务授权单独安排；本次整理不会为验证目录位置重复已完成的模型推理。

本方案沿用现有Git、配置、运行记录和普通测试，不新增hash清单、冻结contract、baseline或额外门禁。

历史参考：[2026-11-24目录迁移记录](../../../doc/project/RFDscreening/archive/directory_migration_plan.md)、[仓库数据布局](../../../doc/methods/data_layout.md)。本文件保存 2026-11-25 布局实施历史；2026-12-08 永久结构收束（含旧热点归并至 `scripts/old_hotspot/` 与全量 `0.70` 重筛）见 [RFDscreening 唯一实验总索引](../INDEX.md)。

## Completion

2026-11-25已按本方案迁移METHOD、RUNS与FINAL，原日期包装目录已撤去。公共代码、实验定义、旧热点复现、共享输入、原始输出、分析缓存和结果入口均已归位。工作区原有未提交修改随所属文件保留。

| Area | Completed scope |
| --- | --- |
| 实验定义 | 48套可解析YAML与同目录`run.sh`：38套生成条件、4套诊断/分析、4组比较和2套seed合并分析；原始实验日期保留 |
| 旧热点复现 | 12套实验内`reproduction/`，采用已保存的旧固定TIP规则；原始Merlin源码、配置和续跑记录保留在`merlin/` |
| 现有运行 | 36个已有生成运行分别归所属模型；联合运行的原始状态保留一次，各模型保存对应的有效参数与状态；仅有配置或部署记录的条件保持原完成范围 |
| 分析与交付 | 3,058份当前RUN缓存与3,058份对应FINAL缓存保持硬链接；NPZ数值数组沿用原数据，路径元数据按实际文件归属更新 |
| 结构与任务引用 | 核对6,458,300个样本槽位/路径引用，涉及2,504,800个不同生成文件和25,048个不同任务文件，均可读取；模型、靶点、数组形状、状态及失败槽位检查通过 |
| 迁移文件与导航 | 清点记录中的346,477份数据及定位文件在新位置均存在；迁移链接及当前实验/结果README链接无断链 |
| 下游拼接 | 148份已准备文库的309,700个不同结构路径及来源引用可读取；57组父/补充文库数值前缀、114份固定起点记录保持；1,491份下游NPZ保持原内容 |
| 下游快照 | 91份输入快照与1,917份当前任务定义同步；保留来源身份、成员和顺序，并修正已有来源表中指向缺失旧CSV的定位字段 |
| 代码验证 | 257项公共运行测试、11项final分析测试、12项采样评价测试、3项归档测试和34项下游测试通过；48个启动脚本语法检查、标准配置路径检查及12套旧热点规则检查通过 |

两套原运行目录中的热点清单与shared版本不同，分别保存在`shared/20261122_rfd4_{linear,cyclic}/execution_inputs/`与`inputs/`。标准配置引用完整测试集；各版历史清单保留原成员与顺序。两套seed合并图表直接归入对应日期的`seed42_142_filtered`结果目录；k8仅含README的未筛选final入口已并入模型索引，未筛选缓存继续保存在RUNS。

RFD缓存中225份历史补跑任务的引用指向实际保存的`comparisons/20261116_linear_benchmark_history/_work/migration/`记录，原始命令继续作为历史证据保存。当前执行与重算使用所属实验的标准配置和当前`_work/<model>/`任务定义。

本次实施完成目录、路径和代码适配，使用已有科学结果；未重跑模型推理、完整benchmark或拼接搜索。原始结构、数值结果、样本预算、科学来源身份及固定起点保持。

2026-11-27已清理RUNS顶层`_work/directory_migration/`的一次性脚本、清单和核验副本；2026-11-25的完成范围与核验结论保留在本节。2026-12-08 永久目录收束与现行入口见 [RFDscreening 唯一实验总索引](../INDEX.md)。
