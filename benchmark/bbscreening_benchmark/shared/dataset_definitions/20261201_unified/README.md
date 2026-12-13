# 统一 benchmark 数据表

> **数据集代次说明**：本目录保存 2026-12-01 中间筛选口径（`97` 线性 + `17` 环肽 = `114` 例，对应 `dataset/rfdscreening/{all,filtered}.csv`）；现行 BBscreening 统一去冗余基准已更新为 [20261207_unified_5mer_benchmark.md](../20261207_unified_5mer_benchmark.md)（`unified71`：`50` 线性 + `21` 环肽 = `71` 靶）。

当前表位于 [all.csv](../../../../../../dataset/rfdscreening/all.csv) 和 [filtered.csv](../../../../../../dataset/rfdscreening/filtered.csv)。原始 281 条输入记录包含 170 条 PepSet 与 111 条环肽记录，对应 279 个 PDB 编号；3P72、5DI8 在两个来源中分别保留，以 `record_id` 区分来源和链映射。`peptide_type` 沿用原始来源的 benchmark 类别，PepSet 中含 Cys 的候选在筛选表中保留排除记录。

## 筛选条件

| Criterion | Definition |
| --- | --- |
| Peptide length | 观测肽残基数 ≤20 |
| Experimental method | X-RAY DIFFRACTION |
| Resolution | ≤2.5 Å；恰为 2.5 Å 时通过 |
| Linear peptide Cys | 沿用此前约定，完整肽实体无 Cys |
| Peptide–receptor contact | 一个肽残基至少有一个重原子与完整受体重原子距离严格 <5 Å |
| Cyclic contact fraction | 接触残基数 / 全部观测环肽残基数 ≥0.8 |
| Linear contact fraction | 计算并记录，筛选不设比例门槛 |
| AF3 and internal discontinuities | 保留来源信息，筛选不要求 AF3 通过或内部无断键 |

接触采用裁剪前原始受体的所有受体链，沿用原始链角色与替代原子占有率选择，排除水和氢原子。环肽数据中已声明为结构背景的附加肽链保留原角色。每个输入的接触距离均重新计算，线性和环肽使用相同的严格 <5 Å 条件。本批逐残基最小距离没有恰为 5 Å 的观测值。

## 受体按肽类型分别分组

先将输入分为线性肽和环肽，两类各自建立受体关系图；在各类内部，三种关系按 **OR** 合并：

1. **同一 UniProt。** 已知受体 UniProt 集合相同即匹配，允许截短或坐标缺失；同源拷贝数不重复计入集合，多链受体保留异源组成。未注释 UniProt 的条目继续使用序列或结构关系。
2. **序列一致性 ≥90%。** 使用原始观测序列的全局仿射缺口比对，match=2、mismatch=-1、gap open=-5、gap extend=-0.5。一致性分母为双方都有残基的对应列；本轮按新条件移除旧双向覆盖度门槛，覆盖度作为证据保存。多链受体的每条链均须找到合格对应链，同源拷贝数作为结构背景。
3. **TM-score >0.5。** 沿用项目的双向长度归一化分数较小值，以占有率 >0 的 Cα 坐标运行 TM-align 默认完整搜索，配对方向固定为 `record_id` 升序。多链要求全部链一对一对应，分数取选定对应中每条链两向 TM-score 的最小值；多链整体刚体拟合 RMSD另行记录。不同链数可通过 UniProt 或序列关系归组。结构覆盖度不另设门槛。

同一肽类型内部的直接匹配关系构成图，按连通分量分组；A–B 和 B–C 都满足关系时，A、B、C 归同组。所有成员和连接路径均属于同一肽类型。`group_parent_id` 保存通向组代表的实际关系路径，分组证据及分数对应这一直接父节点。

**每种肽类型内的每个受体组保留分辨率最好的合格复合物。** 先判断各复合物是否通过基本条件，再从组内合格成员中选择分辨率 Å 值最小的样本；分辨率相同时，依次优先观测主链完整比例较高、构建体坐标覆盖度较高、记录 ID 较小者。线性和环肽各自分配代表名额，组号分别采用 `linear_G001`、`cyclic_G001` 等。包含合格成员的组均保留一个代表。

两类内部共有 20,470 个无序输入配对，UniProt/序列阶段形成 208 组；实际完成 10,209 个 TM-align 复合物配对，新增 324 条结构关系，最终形成 117 个线性受体组和 26 个环肽受体组，共 143 组。其余类内配对已由 UniProt/序列连通、链数不同，或由两向归一化 TM-score 的长度上界排除。长度上界来自每个对应残基对 TM-score 的贡献至多为 1，未增加科学筛选条件。多链未通过配对的记录分数对应已评估的链匹配，省略匹配的长度上界均 ≤0.5。

## 结果与读取

| Source type | Input records | Receptor groups | Pass basic criteria | Selected representatives |
| --- | ---: | ---: | ---: | ---: |
| Linear | 170 | 117 | 130 | 97 |
| Cyclic | 111 | 26 | 75 | 17 |
| Total | 281 | 143 | 205 | 114 |

143 个受体组中，114 组包含合格复合物。`filtered.csv` 保留全部 281 行：114 行 `selected=True`，91 行通过基本条件但作为非代表保留，76 行因基本条件排除。最终 benchmark 名单由 **`selected=True`** 提取。114 个入选代表的分辨率均为各自组内合格成员的最佳值。

分辨率上界包含 2.5 Å 后，1SLD、5DVN、5EUK、5FF6、5JZU 进入基本条件合格集合；其中 5JZU 新增为组代表，其余四例归入已有更优分辨率代表的组。相对于原始模型 benchmark（67 例线性肽、24 例环肽），当前线性肽新增 53 例、移出 23 例，环肽新增 4 例、移出 11 例，逐例对应见[原始 benchmark 对照表](../../../../../../dataset/rfdscreening/comparison_to_original_benchmark.csv)。

`all.csv` 保存实验方法、分辨率、肽类型、肽长、接触残基数、接触比例及 `contact_80pct_lt5A`，以及受体 UniProt、来源文件、前轮入选状态和来源备注。`filtered.csv` 完整复制这些列，再添加以下字段：

| Columns | Meaning |
| --- | --- |
| `pass_length`, `pass_xrd`, `pass_resolution`, `pass_cys`, `pass_contact` | 各项条件的通过标记 |
| `passes_hard_filters` | 所有基本条件均通过 |
| `peptide_length_max`, `resolution_le_A`, `contact_distance_lt_A`, `cyclic_contact_fraction_min` | 本轮实际筛选阈值；分辨率包含上界 |
| `sequence_identity_min`, `tm_score_gt` | 分组阈值 |
| `group_id`, `group_size`, `group_eligible_count` | 肽类型内的受体组编号、原始成员数、合格成员数 |
| `representative_id` | 组内分辨率最佳的合格代表；整组无合格成员时为空 |
| `group_parent_id`, `group_parent_basis` | 直接分组证据的父节点和依据 |
| `sequence_identity_to_parent`, `tm_score_to_parent` | 与父节点的直接匹配分数；非适用项为空 |
| `selected`, `selection_status`, `exclusion_reasons` | 最终入选标记、结果类型及未通过的基本条件 |

`source_receptor_path`、`source_peptide_path` 相对 CSV 所在目录解析，`metadata_source` 相对仓库根目录解析。4X2H 沿用原 PepSet 坐标，其与沉积结构的既有来源差异保存在 `provenance_warning`。

## 计算与来源

唯一人工配置为 [config.json](config.json)，入口为 [build_tables.py](build_tables.py)，结构比较为 [compare_receptors.py](compare_receptors.py)。接触和序列使用现有 chembio 环境，TM-align 使用已安装 tmtools 0.3.0 的 chaperone 环境；入口自动衔接两者。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -B method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261201_unified/build_tables.py
```

[完整运行目录](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_separate_le25_dataset/)保存逐残基距离、UniProt/序列关系、结构配对、最终关系图、生效配置和状态。本轮核对受体输入一致后，复用[此前 <2.5 Å 分类去冗余运行](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_separate_dataset/)已计算的受体关系，更新分辨率判定与代表选择；`run.json` 记录关系来源。元数据复用已逐例核对的原始 mmCIF/RCSB 快照，坐标取现有原始结构。[此前联合分组记录](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_unified_dataset/)保留当时的证据和两张 CSV。

长度、分辨率、接触边界、截短 UniProt、传递分组、跨类型关系隔离及分辨率优先的 8 项测试已通过，明确覆盖 2.5 Å 通过、2.5001 Å 排除。此前完成的 90% 序列边界、TM 刚体变换和长度上界规则保持一致。两表公共列、281 条分辨率判定、每组一个代表及组内最佳合格分辨率均独立核对。`all.csv` 与上一版逐字节一致，分组编号保持一致；5 条分辨率边界记录的判定更新，最终新增入选 5JZU。10,209 对 TM-score 复用已核验的关系证据。
