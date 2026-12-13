# 线性肽筛选与统一受体去冗余

> **数据集代次说明**：本目录保存 2026-12-01 中间筛选口径（`97` 线性 + `17` 环肽 = `114` 例，对应 `dataset/rfdscreening/{all,filtered}.csv`）；现行 BBscreening 统一去冗余基准已更新为 [20261207_unified_5mer_benchmark.md](../20261207_unified_5mer_benchmark.md)（`unified71`：`50` 线性 + `21` 环肽 = `71` 靶）。

本页记录分辨率 <4 Å、序列归组的前轮结果。当前分辨率 ≤2.5 Å、按肽类型分别执行 UniProt/序列/TM-score 归组的口径见[统一数据表说明](../20261201_unified/README.md)。

2026-12-01 从完整 170 例 PepSet 二聚体重新筛选，纳入 **130 例，分别属于 130 个受体同源组**。原 67 例全部保留，新增 63 例，包括此前已准备的 36 例补充样本和 27 例因受体内部缺失区段位置未确认而暂缓的样本。

## 筛选方法

线性肽与[本次环肽复核](../20261201_cyclic/README.md)共用受体同源标准及代表选择实现：

1. 在裁剪前观测受体序列上进行全局仿射缺口比对，match=2、mismatch=-1、gap open=-5、gap extend=-0.5。跨蛋白匹配要求一致性 ≥90%、双向覆盖度均 ≥90%；同一 UniProt 的截短形式允许较短序列覆盖度 ≥90%，对应关系单独记录。
2. 每个成员须与代表直接匹配。每轮优先选择与最多尚未归组成员直接匹配的代表，并列时依次比较观测主链完整比例、构建体坐标覆盖度、实验分辨率和 PDB 编号。实现直接复用 [group_homologs.py](../../../../../../dataset/cyclic_targets/homology/group_homologs.py)。
3. 对代表要求实验方法为 X-RAY DIFFRACTION、分辨率严格小于 4 Å、观测肽长 ≤20 aa，以及观测肽和其完整沉积肽实体均不含 Cys。受体允许 Cys。
4. AF3、受体和肽的内部断点及主链几何异常均保留为标签；线性肽不设接触比例门槛。长度以当前输入中实际有坐标的肽残基计数，Cys 检查覆盖完整肽实体。

本轮对 170 例完成全部 14,365 个受体配对，合格同源配对为 0，得到 170 个单成员组。全部观测受体与对应实验实体的序列一致性及观测序列覆盖度均为 100%。最终筛选的 130 例因此也分别属于 130 个组。

## 样本与来源

| Stage | Complexes |
| --- | ---: |
| Original PepSet inputs | 170 |
| Receptor homology representatives | 170 |
| X-ray structures | 147 |
| X-ray and resolution <4 Å | 147 |
| X-ray, resolution and observed length ≤20 aa | 147 |
| All criteria, including Cys-free peptide entity | 130 |

排除项按实验方法优先互斥计数：23 例为 NMR 结构，另 17 例 X 射线结构的肽实体含 Cys。130 例纳入样本的观测肽长为 5–20 aa，实验分辨率为 1.0–2.0001 Å。

| Previous status | Selected complexes |
| --- | ---: |
| Original benchmark | 67 |
| Prepared supplement | 36 |
| Previously pending receptor gaps | 27 |
| Total | 130 |

130 例中，88 例已有历史 AF3 通过记录，42 例未通过；33 例带受体主链缺口、缺原子或几何异常标记。观测肽均通过既有主链连续性检查，所有入选肽的首尾 C–N 距离均大于 2 Å。这些几何统计作为质量描述，未用于筛选。

4X2H 保留历史备注：PepSet 与沉积结构的肽独立 Cα 拟合 RMSD 为 1.772 Å，受体主链拟合 RMSD 为 13.569 Å。当前参考仍采用原 PepSet 坐标，来源差异保留在 `provenance_warning` 列。

## 数据与复现

原始输入来自 `dataset/PepSet_dimer/`。67 例原主集使用既有 RCSB 实体元数据；其余 103 例使用已缓存的原始 mmCIF 及此前逐例确认的肽实体映射，补全旧表中 38 例缺失的实验方法、分辨率和受体身份。每例的结构来源、元数据路径、实体映射、旧名单身份和质量标签均保存在结果中。

人工配置：[config.json](config.json)。执行入口：[filter_dataset.py](filter_dataset.py)。使用已有 chembio 环境，从仓库根目录运行：

```bash
OPENBLAS_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -B method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261201_linear/filter_dataset.py
```

完整结果位于[独立运行目录](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/)：

- [130 例入选名单](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/selected_complexes.csv)：结构路径、全部筛选条件、质量标签、AF3 标签和旧名单身份。
- [可供下游读取的结构路径清单](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/selected_pdb_paths.txt)：每行一个原始完整复合物，路径相对此清单所在目录解析。
- [170 例完整筛选表](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/all_complexes.csv)：包含逐例排除原因。
- [同源组](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/groups.csv)、[成员到代表的对应](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/member_matches.csv)及[满足同源条件的配对表](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/matching_target_pairs.csv)：最后一表为空结果，保留表头。
- [统计与新增 63 例编号](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/summary.json)。

`source_structure` 也相对本次运行目录解析；130 条结构链接均已核对存在。`settings.json` 保存生效条件与同源参数，`run.json` 保存执行状态。6 项筛选与元数据测试、9 项既有归组测试以及独立输出核对均通过。原 67 例生成输入和模型结果继续对应历史实验条件。
