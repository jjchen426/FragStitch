# Final analysis and export

本目录集中维护最终结果绘图及共用几何分析代码，并集中说明精简导出、整窗口RMSD和绘图口径。[公共运行目录](../benchmark_model/README.md)保存生成、调度、运行内自动分析，以及手动导出所需的 `export_final.py`、`compact_rmsd.py`，可单独迁移。本目录的历史绘图脚本复用相邻 `benchmark_model/` 的分析函数，迁移完整绘图工具时保留两个同级目录。使用已有分析环境及其 NumPy、Matplotlib 等依赖。

| File | Responsibility |
| --- | --- |
| [plot_final_coverage.py](plot_final_coverage.py) | NPZ采样覆盖图及修改热点后的完整队列合并 |
| [plot_rfd_tsr_comparison.py](plot_rfd_tsr_comparison.py) | 共同完成队列上的RFD与RFD4 backbone-CA TSR k16/k1三条件比较 |
| [plot_combined_seed_coverage.py](plot_combined_seed_coverage.py) | 合并k16 seed42/142已过滤结果，每热点200槽位；`--config`读取两个来源与结果位置，兼容`--reference linear`或`--reference cyclic` |
| [plot_sampling_curve.py](plot_sampling_curve.py) | 历史连续逐残基指标的随机重采样图 |
| [geometry_quality.py](geometry_quality.py) | 5mer原始主链测量、样本来源及逐靶点指标 |
| [analyze_backbone_filtered_coverage.py](analyze_backbone_filtered_coverage.py) | 固定历史队列的几何筛选覆盖分析，由实验入口传入配置 |
| [refresh_expanded.py](refresh_expanded.py) | 显式指定运行及同条件补跑的几何筛选复算 |
| [plot_benchmark_comparisons.py](plot_benchmark_comparisons.py) | 模型、TSR k、生成长度及seed比较，读取配置声明的完整条件入口 |
| [merge_hotspot_analysis.py](merge_hotspot_analysis.py) | 按修改热点清单合并已有逐样本缓存及来源，独立导出完整分析结果 |

以下相对脚本路径以公共`scripts/`目录为工作目录。

## Export and metrics

[export_final.py](../benchmark_model/export_final.py)提供手动重算和导出入口，[compact_rmsd.py](../benchmark_model/compact_rmsd.py)从原始结构计算各长度整窗口RMSD。精简交付目录包含：

```text
final/rfdscreening/bbscreening_benchmark/<model>/<日期_测试名>{,_filtered}/
├── README.md
├── coverage.csv
├── recall.csv
├── figures/
│   ├── backbone_coverage.png / .pdf / .csv
│   └── window_coverage.png / .pdf / .csv
└── <target>/
    ├── residue_min_rmsd.csv
    ├── window_min_rmsd.csv
    ├── complete_rmsd.npz
    └── filter.csv            # Filtered results
```

配置显式填写`inputs_dir`、`output_dir`和`final_dir`。原始输出、日志和完整分析表随`output_dir`保存。精简导出按运行条件独立保存；模型目录包含覆盖率、召回率两张汇总CSV，每个靶点固定保留两张最小RMSD表和一个完整NPZ。

公共benchmark入口完成运行内analysis；标准实验`run.sh`随后执行筛选和final导出。手动分析可以直接使用以下导出命令。命令中的`--recompute` 读取已完成靶点的结构并生成运行内缓存；`--destination` 指定交付目录。`--filtered`只选择筛选缓存来源，显式目标完整写为`FINAL/<model>/<日期_测试名>_filtered`；靶点目录直接位于该目标下。未筛选结果保留在同级`CONDITION`目录。

```bash
python benchmark_model/export_final.py --run /path/to/run --recompute --workers 4
python benchmark_model/export_final.py --run /path/to/run --destination /path/to/final/condition
python benchmark_model/export_final.py --run /path/to/run --filtered \
  --destination /path/to/final/condition_filtered
# Same-condition supplemental runs are explicit and retain base hotspot membership.
python benchmark_model/export_final.py --run /path/to/run --recompute \
  --supplement-run /path/to/supplement --workers 4 --destination /path/to/final/condition
```

| Table | Columns |
| --- | --- |
| `<target>/residue_min_rmsd.csv` | Position, Residue, Interface, Min_RMSD_A |
| `<target>/window_min_rmsd.csv` | Length, Start, End, Interface_residues, Min_RMSD_A |
| `<model>/coverage.csv` | Target, Interface_residues, Coverage_1p0A_pct, Coverage_1p5A_pct, Coverage_2p0A_pct |
| `<model>/recall.csv` | Target, Length, Recall_1p0A_pct, Recall_1p5A_pct, Recall_2p0A_pct, Recall_2p5A_pct |

精简表使用配置中每热点样本预算的完整终点结果，当前实验为100个样本。仅纳入全部计划热点均完成预算、样本文件齐全的靶点；不可评价样本保留预算及错误记录。覆盖默认阈值为1.5 Å，补充1和2 Å。窗口召回默认阈值为2.5 Å，补充2、1.5和1 Å，均为严格小于。

连续窗口按天然主链N→C连接枚举，长度从2到生成长度（支持2–9）；在已对齐受体坐标系中，对窗口全部N/CA/C/O原子计算整段RMSD，再跨生成起点、样本及热点取最小值。环肽沿明确保存的主链连接跨末端。逐残基覆盖分母为天然界面残基；每种长度的窗口召回分母为至少包含一个界面残基的窗口。窗口表同时保留非界面窗口，Start/End使用天然肽1起始位置。

`complete_rmsd.npz`保存全部样本状态、原始路径、序列、受体拟合RMSD、各天然窗口RMSD、最优生成起点、残基身份、主链拓扑和运行参数。文件可使用`numpy.load(path, allow_pickle=False)`读取；原始结构保留在来源运行。经用户授权，`plot_final_coverage.py`从完整NPZ重算采样曲线，并在模型的`figures/`目录保存两张图及各自的简表；重采样明细和检查记录放在运行目录。既有前缀表和连续逐残基支持分析仍留在运行证据目录，文件说明见[运行分析](../benchmark_model/README.md#run-analysis)。

GraphPad读取：`coverage.csv`用Target作行标题、所选阈值列作Y值；`recall.csv`先筛选Length再读取阈值列。逐位置绘图使用Position和Min_RMSD_A，窗口绘图先筛选Length再使用Start和Min_RMSD_A。百分比已为0–100，无需再乘100；同一靶点跨方法比较时按Target对齐。

旧run2–5指标先取匹配片段内最大的单残基RMSD。当前连续窗口指标对窗口全部`4×Length`个N/CA/C/O原子统一计算RMSD，沿N→C匹配并取最小值；新指标由`compact_rmsd.py`从原始结构独立计算。两者在文件中分别保留原含义。

## Analysis and plots

原始生成结构、原配置与执行记录继续保存在runs。重新执行时保留seed、生成长度、样本预算、contig/受体裁剪、热点集合及原子条件、模型权重与其他科学参数；允许按当前机器调整路径和batch。批量调整按实际配置记录，随机数在批次中的分配可随之变化；逐文件字节一致用于迁移保留核对。

历史结果合并由`merge_hotspot_analysis.py`完成，原生成配置与任务范围保持。当前k16的修订子集缓存保存在所属run的`_work/migration/revised_hotspot_analysis/`，完整结果位于`results/analysis/`及`results/analysis_filtered/`。可使用以下命令重建一组分析：

```bash
python -B final_analysis/merge_hotspot_analysis.py \
  --original /path/to/original_run/results/analysis_filtered \
  --revised /path/to/revised_subset/analysis_filtered \
  --revised-mapping /path/to/shared/inputs/hotspots_mapping.csv \
  --destination /path/to/current_run/results/analysis_filtered \
  --export /path/to/final/condition_filtered
```

上述示例重建筛选结果。重建未筛选结果时，将两处来源及运行目标的`analysis_filtered`改为`analysis`，并将`--export`指定为`/path/to/final/condition`。历史混合来源缓存继续使用该合并导出函数；普通运行的`export_final.py --run ...`保留既有科学计算流程。每个热点保留100槽位；修订热点采用新数据，其余采用原数据。完整来源见NPZ的`merge_sources`，原task继续独立保存。普通新benchmark仍使用原`run_benchmark.py --config ...`入口，无需历史继承配置。

当前交付的采样覆盖图由精简NPZ生成，适用于RFD4、BoltzGen和RFdiffusion。以下命令会写入所选final条件目录，执行前须取得用户授权：

```bash
python -B final_analysis/plot_final_coverage.py \
  --input /path/to/final/condition_filtered \
  --work-dir /path/to/runs/experiment/figure_analysis/condition
```

脚本读取所选条件下全部已导出的模型，核对生成seed=42、每热点100个样本。采样点为10/20/30/50/75/100；分析seed为42–46，每次为各热点独立生成无放回排列，各采样点取同一排列的前n个。全部阈值和长度共用抽样结果。每次先计算靶点等权平均，再计算五次的均值及样本标准差（ddof=1）；阴影表示±1标准差，100样本处为零。不可评价样本保留在100个抽样位置中并计零覆盖。

当前热点条件先输出完整合并缓存，再直接传入`--input`。历史修订子集复现可增加`--baseline /path/to/original/final/condition`。相同靶点、相同热点的新100个样本替换原100个样本，其他热点和靶点保留。20261122两组分别得到线性67例/1,329热点（替换368热点）和环肽24例/588热点（替换176热点）的完整队列。这段历史绘图流程直接共享读取原始NPZ。当前`plot_benchmark_comparisons.py`读取完整合并后的CSV与逐靶点NPZ。k16完整实体按原实验日期归入`rfd4/20261122_<dataset>_<L>mer_bb_ca_tsr_k16{,_filtered}/`；METHOD、RUNS与FINAL采用相同实验身份。绘图配置直接引用对应final实体；`--export`直接指定该实验交付目录。

各条件的`figures/`固定保存以下六个文件：

| Plot | Files | CSV columns |
| --- | --- | --- |
| Backbone coverage | `backbone_coverage.png`、`.pdf`、`.csv` | Samples, RMSD_A, Mean_pct, SD_pct |
| Window coverage | `window_coverage.png`、`.pdf`、`.csv` | Length, Samples, RMSD_A, Mean_pct, SD_pct |

两图均报告严格RMSD<2.5/2/1.5/1 Å，纵轴展示0–100%。逐残基图统计符合单残基骨架RMSD阈值的天然界面位置并集。窗口图按2–5残基分面，生成长度不足时仅显示支持的长度；每个窗口以全部N/CA/C/O原子的整体RMSD判定，再统计达标窗口所覆盖的天然界面位置并集，分母始终为该靶点全部天然界面残基。`recall.csv`则按窗口个数计算召回率，两者分母不同。GraphPad按RMSD_A筛选，窗口图再按Length筛选，使用Samples作X、Mean_pct作Y、SD_pct作误差。

`--work-dir`保存各模型的五次重采样明细、队列及替换来源记录；可直接从已导出的NPZ绘图，无需解压结构归档或启动生成模型。绘图使用NumPy和Matplotlib；若环境提供`audit_panel_alignment`，导出前同时执行排版检查。当前交付另通过PDF文字、碰撞及图像预览检查。旧`plot_sampling_curve.py`及下方历史记录沿用旧连续逐残基指标。

### RFD与RFD4三条件比较

`plot_rfd_tsr_comparison.py`读取完整NPZ，在共同完成的靶点上比较三条件：`RFD`（蓝色）、`RFD4_bb_ca_tsr_k16`（金色）和`RFD4_bb_ca_tsr_k1`（绿色）。`--rfd4`指定k1；`--rfd4-k16`指定原完整k16模型目录；`--rfd4-k16-updates`指定仅含修正热点的k16模型目录。k16按热点用修正结果替换原结果，保留未改热点，每热点维持100个样本。脚本核对热点、受体裁剪、天然参考及样本预算，复用`plot_final_coverage.py`的覆盖与重采样计算；三条件按相同靶点和热点顺序取得相同抽样编号，生成seed为42，分析采用seed42–46的五次嵌套无放回重采样。

每张图包含逐残基（RMSD < 1.5 Å）和连续2–5残基（整体RMSD < 2.5 Å）五个面板。15.5×6.5英寸横版布局将逐残基面板放在左侧跨两行，右侧按2×2排列四个连续窗口；全图文字统一为11 pt。

```bash
python -B final_analysis/plot_rfd_tsr_comparison.py \
  --rfd /path/to/rfd/condition \
  --rfd4 /path/to/tsr/condition \
  --rfd4-k16 /path/to/original/condition \
  --rfd4-k16-updates /path/to/revised_subset/condition \
  --output-dir /path/to/tsr/condition/figures \
  --work-dir /path/to/runs/experiment/figure_analysis/rfd_comparison
```

图及六列CSV沿用文件名`rfd_vs_rfd4_tsr_k1`；CSV含90行，列为Model、Length、Samples、RMSD_A、Mean_pct、SD_pct，Model使用上述完整曲线标签。共同靶点、排除名单和逐次重采样保存在`--work-dir`。线性队列为58个靶点、1,114个热点、527个天然界面残基，其中k16替换306个热点；环肽队列为21个靶点、516个热点、206个天然界面残基，其中k16替换152个热点。每条件每热点100个样本，原始全队列曲线保持独立。上述数字及原始命令保存在[线性历史说明](../../rfd4/20261123_linear_5mer_bb_ca_tsr_k1/merlin/original_definition/README.md#rfd与rfd4三条件比较)和[环肽历史说明](../../rfd4/20261123_cyclic_5mer_bb_ca_tsr_k1/merlin/original_definition/README.md#rfd与rfd4三条件比较)。当前完整队列比较使用下面列出的独立配置。

### Configured comparisons

当前比较直接使用对应实验目录内的`config.yaml`与`run.sh`。配置列出既有输入条件和结果位置，保留原指标及重采样口径。

| Comparison | Definition |
| --- | --- |
| Models | [三模型比较](../../comparisons/20261124_rfd_rfd4_boltzgen/README.md) |
| TSR k | [RFD4参数比较](../../rfd4/20261124_tsr_k_comparison/README.md) |
| Fragment length | [RFD4长度比较](../../rfd4/20261124_fragment_length_comparison/README.md) |
| Seed | [线性seed42/142比较](../../rfd4/20261124_seed_comparison/README.md) |
| Pooled seeds, linear | [线性200槽位合并](../../rfd4/20261125_linear_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md) |
| Pooled seeds, cyclic | [环肽200槽位合并](../../rfd4/20261124_cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md) |

从公共`scripts/`目录运行单组比较：

```bash
python -B final_analysis/plot_benchmark_comparisons.py \
  --config ../rfd4/20261124_tsr_k_comparison/config.yaml
python -B final_analysis/plot_combined_seed_coverage.py \
  --config ../rfd4/20261124_cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered/config.yaml
```

已有sample_num图件归入上述两个合并seed结果，沿用同一来源分析与启动入口。

## Historical comparisons

### Cropped and full-length comparison (2026-11-18)

[plot_rfd4_crop_comparison.py](plot_rfd4_crop_comparison.py)重新读取两组原始结构，以同一组裁剪后保留的受体N/CA/C/O对齐，再计算天然肽逐残基四原子RMSD；多肽不单独拟合。热点限定为共同≤5 Å且SASA>0的位点，每热点保留全部100个生成槽位，跨热点及样本对界面位置取并集。界面分母由天然肽与完整参考受体重原子距离<5 Å定义。

当前27个裁剪靶点中，18例有完整全长对照，为第10.6节17例加6b27；每条件328个热点、32,800个有效骨架，共164个界面位置。1w80和5crw没有全长输出表；4dg3、5e33、5v3r、6g5g没有共同热点的全长输出；4pge、5huw、5njc全长预算未完成，九例均不进入配对均值。[队列清单](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/crop_comparison/rfd4_crop_comparison_cohort.csv)保存全部27例及完整性计数。

| RMSD cutoff (Å) | Full-length (%) | Cropped (%) | Difference (pp) | Improved / Equal / Decreased |
| --- | ---: | ---: | ---: | --- |
| 2.5 | 94.3056 | 93.9087 | -0.3968 | 0 / 17 / 1 |
| 2.0 | 90.7297 | 89.7773 | -0.9524 | 0 / 16 / 2 |
| 1.5 | 78.8314 | 79.2478 | +0.4165 | 3 / 12 / 3 |
| 1.0 | 63.9719 | 64.6044 | +0.6325 | 5 / 9 / 4 |

四个阈值下复合物等权均值变化均小于1个百分点。2.5 Å时唯一降低的3h1z由14/14变为13/14，天然肽L:H15的最佳RMSD由1.3421 Å变为2.8050 Å。上述数字为已有运行池的描述性比较；两组权重、seed42、recycle策略和每热点预算相同，16/18例的实际批量不同，原热点迭代范围也有历史差异。

[散点柱状图PDF](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/crop_comparison/rfd4_crop_comparison.pdf)以每个靶点为一个点，用线连接同一靶点两种条件；柱为18个靶点的等权均值，误差线为靶点间SEM。图内保留坐标、标题与图例；1 Å下有低于50%的点，纵轴从0开始完整展示。PNG、SVG、[逐靶点数据](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/crop_comparison/rfd4_crop_comparison.csv)、汇总和逐残基最佳误差位于同一figures目录。使用既有chembio环境运行上述脚本即可复现，采用4个CPU进程，不启动模型。

两组共65,600份有效结构通过序列、5肽长度、共同受体原子及有限坐标检查；裁剪组72项覆盖计数与原分析完全一致。源代码检查无失败，PDF最小文字10 pt，碰撞检查0失败、0警告；人工预览确认配对连线、误差线与图例可读。PNG为300 dpi预览，PDF/SVG保留矢量及可编辑文字。

### Historical resampling curves

2026-11-18 17:38更新BoltzGen：使用seed42复测后的全部67例、1,329个热点及605个天然肽界面位置，132,900个输出中132,538个有效、362个不可评价；不可评价样本保留预算并计零覆盖。采样点为10、20、30、50、75、100，每个热点进行5次无放回随机重采样，分析seed为42–46，全部采样量使用同一队列。两张图分别为[逐残基覆盖曲线](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sampling_coverage/boltzgen_sampling_coverage.pdf)和[2 Å下连续2–5残基覆盖曲线](../../../../../runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/results/sampling_coverage/boltzgen_sampling_continuous_coverage_2A.pdf)，沿用均值±样本标准差阴影和50%/40%的纵轴起点，无小字注释。当前两模型曲线均为同一67例队列。

BoltzGen每热点100个样本时，逐残基宏平均覆盖在RMSD<2.5、2、1.5、1 Å下分别为85.2769%、80.3451%、72.0506%、62.0415%；2 Å下连续2、3、4、5残基分别为74.6672%、70.9028%、65.3634%、60.8702%。已核对48个均值/标准差汇总行及240个重采样行，100样本处标准差均为0，覆盖计数与当前逐例分析一致。PDF最小文字9 pt；连续片段图碰撞检查通过，逐残基图3处填充边界提示经实际预览确认来自曲线阴影包围盒，图例与实际阴影分离。PNG、SVG、PDF、汇总CSV及`_resamples.csv`均已更新；本次仅使用既有输出重绘，未调整RFD任务。

[plot_sampling_curve.py](plot_sampling_curve.py)对每热点100个已生成骨架进行5次无放回随机抽样，分别取10、20、30、50、75、100个样本。RFD4曲线于2026-11-18更新，纳入全部67例、1,329个共同5 Å热点、132,900个有效样本和605个天然肽界面位置；各采样点使用同一队列。随机种子为42–46，按复合物ID及热点ID排序，每次重复为各热点独立产生100个样本编号的随机排列。同次重复的不同采样量取该排列的前n个，全部RMSD阈值、连续长度和两张图共用抽样结果。各位置跨热点和样本取并集，先计算每次重复的复合物等权宏平均，再计算5次重复的均值及样本标准差（ddof=1）。曲线表示均值，阴影表示±1标准差；n=100时覆盖完整样本池，五次结果相同。

分析根目录的`figures/rfd4_sampling_coverage`保存逐残基覆盖在RMSD<2.5、2、1.5、1 Å下的曲线；`figures/rfd4_sampling_continuous_coverage_2A`保存RMSD<2 Å时最短连续长度2、3、4、5的曲线。连续段按N→C对应，并要求同一生成片段内每个残基的N/CA/C/O误差均达标，再统计该连续段覆盖的天然界面位置。两图各导出PNG、SVG、PDF和CSV，不含小字说明。汇总CSV包含宏/微平均及标准差，计数列为5次重复的均值；同名`_resamples.csv`保存每次重复的种子、准确计数和覆盖结果。第一张纵轴从50%开始，第二张从40%开始，完整显示全部均值及标准差带。

每热点100个样本时，逐残基宏平均覆盖在四个阈值下分别为94.9545%、90.3985%、81.0508%、66.3697%；2 Å下连续2、3、4、5残基的覆盖分别为82.6052%、75.1883%、71.2689%、63.2357%。计算已与现有逐复合物汇总及独立读取的样本证据核对，4项回归测试覆盖置换、嵌套抽样、严格阈值和均值/标准差。两张PDF最小字号9 pt；PNG为300 dpi预览，SVG/PDF保留可编辑文字。两图均为单面板，已逐图检查数据点、图例和坐标范围。自动检查的5处图例/阴影包围盒重叠提示经视觉核查，实际阴影与图例分离；源码随机数提示对应已授权的样本编号置换，全部覆盖数值来自已有误差表。

BoltzGen使用同一脚本及统计口径，运行`python final_analysis/plot_sampling_curve.py --config /path/to/config.yaml --model boltzgen`选择当前完成队列。以下保留2026-11-18种子修订前的历史曲线：纳入66例（除5njc）、1,308个热点、599个界面位置，共130,800个输出，其中130,438个有效、362个不可评价；不可评价样本仍占用抽样预算并计零覆盖。历史逐残基覆盖图（已随旧 seed_shift 清理移除）与历史连续片段覆盖图（已随旧 seed_shift 清理移除）各保留PNG、SVG、PDF、汇总CSV和`_resamples.csv`，共10份文件。完整队列保存于CSV的`complex_ids`，该历史快照的全部曲线使用同一66例。

上述历史BoltzGen快照在每热点100个样本时，逐残基宏平均覆盖在RMSD<2.5、2、1.5、1 Å下分别为85.0538%、80.2998%、71.2139%、61.0531%；2 Å下连续2、3、4、5残基分别为74.2834%、70.4620%、64.8386%、60.2773%。独立计算核对了完成度、有效性和覆盖；新增回归测试验证模型路径、完成队列及不可评价样本的预算，总计5项测试通过。两图沿用50%/40%的纵轴起点，PDF最小字号9 pt；逐残基图的2处阴影包围盒提示经视觉核查，实际图例与阴影分离，连续片段图无重叠提示。该历史BoltzGen图为66例，RFD4图为67例；模型配对比较时取共同队列。
