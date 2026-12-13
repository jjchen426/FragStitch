# Plan 01：3plu 与 2cny 的外圈 8mer 补充

本试验固定比较 H5 原池、H8 同总预算、H8 每热点 100 条三臂，停在检查点一。目标长度分别为 18 aa 和 19 aa。所有新增代码、配置、临时缓存和结果归本目录。

## 固定输入与预算

热点来自 `runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/residue_mapping.csv`。纳入条件为 `retained=True`、`sasa_A2>0`，H5 距离为 `≤5 Å`，外圈为 `5<distance_A≤8 Å`。受体使用同目录的完整 `3plu.cif` 和 `2cny.cif`，链 A 分别为 74/74 和 123/123 个残基。

| Target | Length | H5 | Outer | H8 | Arm A | Arm B | Arm C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3plu | 18 | 11 | 14 | 25 | 1,100 | 1,100 | 2,500 |
| 2cny | 19 | 42 | 36 | 78 | 4,200 | 4,200 | 7,800 |

内圈复用 20261122 原始 8mer，每热点保留原始索引 0–99。外圈新增 1,400＋3,600 条，固定种子 1442–1447，每热点 100 条，batch size 20；种子与历史 42 及 E10 追加样本分开。RFD4 的运行入口、模型快照、热点原子与原生 thinking-medium/60 步/k16 协议沿用 E10/E9，记录在 `settings.json` 和逐分片 `command.json`。

Arm B 对 3plu 每热点取索引 0–43；对 2cny 每热点取 53 条，再用 `np.random.default_rng(42)` 在按残基号排序的 78 个热点中选 66 个追加第 54 条。抽样包含全部原始尝试，几何失败条目继续占用预算。V3 输入按热点 ID 字典序、样本索引数值顺序排列，与历史 H5 来源顺序对齐。

GPU 分片固定使用 2–7；任务 CPU affinity 固定为 24–47，共 24 核。GPU 启动入口将本次 torch、Triton、CUDA、Matplotlib 与临时缓存导向本目录；Linux `/proc/PID/cwd` 路径用于缩短多进程套接字名称。

## CPU 拼接与审计

`run_checkpoint1.py` 调用冻结 V3 `scripts/run.py` 与 `presets/linear_production_v3.json`，逐臂执行 `prepare → stitch → score`。每靶每臂预算 10,000、8 shards、seed 42、sbb_soft、require_full_070=true、design=raw。每次最多同时运行两个八分片任务，所有子进程限制在同一 24 核范围。

全候选调用冻结 `v3_strict_audit`，再按实际保存的候选坐标独立重算主链内部与主链–受体的 0.70 排斥。完全相同的几何坐标只重算一次，审计结果逐逻辑候选映射保存。序列代表按原生 sbb_soft 排序；cap10_self 在 2.5 Å 受体坐标系主链 RMSD 下限每簇 10 条，按既有 backfill 规则补足到最多 100 条。

## 锚核与配对读数

`anchor_audit.py` 使用 Step-0 的完整受体读入、CA 对齐和重原子接触定义。相邻的接触肽残基组成连续段，重原子接触半径为 4.5 Å；锚核自身须通过主链–受体 0.70 排斥。长度至少 2 的连续段为多残基锚核，单残基段单独计数。内外圈按实际接触残基分类；跨圈锚核在总数中只出现一次。完整父片段的排斥状态另列，保留从局部可用段取锚的口径。

独立锚核沿用 Step-0 贪心聚类：CA 质心距离 `<2.5 Å`、N→C 方向余弦 `>0.5`、相应圈层接触集合的 Jaccard `≥0.5`。锚核顺序固定为 hotspot ID、原始样本索引、连续段起止位点。内圈、外圈、H8 联合集分别聚类；总簇数单列。

内圈结果同时按生成来源拆分：原 H5 来源在 Arm B 前缀预算下保留的簇数，与新增外圈来源实际接触内圈产生的簇数分别记录。原池与前缀池的内圈簇数逐一核对 Step-0 结果，补充后的总簇数表达两种来源合并后的净效果。

内外锚核配对保留两种读数：

- 同父配对保留两个不同连续段的原生 N→C 顺序，段间残基与两段合计跨度不超过目标长度，整个原生跨度通过主链–受体 0.70 检查。
- 跨父配对采用方向与可用链长预筛。对任一 N→C 排列，连接向量必须与左段末端及右段起始 CA 切线同向；端点 CA 距离不超过 `4.1 × (L−len_left−len_right+1) Å`，4.1 Å 沿用冻结 V3 的相邻 trans-CA 距离上界。

每个无序原始锚核对只计一次，同一个跨圈锚核不与自身配对。独立簇对按 H8 联合聚类标签去重，要求两个标签不同；同父与跨父分别报告。跨父读数定位方向和长度层面的供体机会，完整接头闭合、两锚互斥及全长成链由 V3 的实际候选产出继续评价。

## 运行入口与产物

现有解释器：`/home/junjiechen/work/NCpep/test/fragPDB/.venv/bin/python`。入口依次为 `generate_outer.py`、`run_checkpoint1.py`、`summarize.py`。绘图由 `plot_checkpoint1.py` 使用现有 RFD4 环境内的 Matplotlib 完成。六臂 prepare 完成后运行 `test_trial.py`，核验实际输入清单的预算与原始前缀，并检查聚类方向、配对长度/同父关系和临时套接字路径。

`prepared/` 保存热点与 RFD4 YAML；`generation/outer_8mer/` 保存全部 `.cif.zst`；`v3_stitch/` 保存三臂配置、池、排名、独立排斥审计和 cap10 选样；`anchor_audit/` 保存逐父片段接触、逐锚核记录和统计。

`startup_path_failure/` 保留首次启动的套接字路径过长日志。该次启动生成 0 条结构；修复仅缩短临时路径，科学参数、种子和采样预算保持一致。试验终态见 `CHECKPOINT1_REPORT.md`、`checkpoint1_summary.json` 和 `checkpoint1_summary.csv`。

历史输入一致性核对包括文件顺序、残基身份与全部主链坐标。旧 neutral 归档的连接标记与冻结 V3 prepare 的距离判定存在少量差异；逐来源确认这些异常接头已被同一冻结几何标准排除，差异数量在 Arm A 汇总中保留。3plu 首次汇总对此使用了过严的逐位标记比较；修正汇总检查后复用已完成的三个科学阶段，日志保留在 `cpu_3plu.log` 与 `arm_a_3plu_postprocess.log`。
