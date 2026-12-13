# 环肽筛选条件复核

> **数据集代次说明**：本目录保存 2026-12-01 中间筛选口径（`97` 线性 + `17` 环肽 = `114` 例，对应 `dataset/rfdscreening/{all,filtered}.csv`）；现行 BBscreening 统一去冗余基准已更新为 [20261207_unified_5mer_benchmark.md](../20261207_unified_5mer_benchmark.md)（`unified71`：`50` 线性 + `21` 环肽 = `71` 靶）。

本页记录分辨率 <4 Å、沿用既定代表的前轮结果。当前分辨率 ≤2.5 Å、按肽类型分别执行 UniProt/序列/TM-score 归组的口径见[统一数据表说明](../20261201_unified/README.md)。

2026-12-01 对现有 38 个同源代表重算，按当前条件纳入 **23 例**。旧 24 例中的 7BB7 因实验方法为电子显微镜、分辨率为 4.4 Å 而排除。

## 方法

使用原始 111 例环肽复合物及其已经确定的 38 个同源代表。受体归组继续采用序列一致性 ≥90%、双向覆盖度均 ≥90%；同一 UniProt 的截短形式允许短链覆盖度 ≥90%，保留原有标注。本轮在已确定的代表上应用新筛选条件，原代表与组编号沿用[同源归组结果](../../../../../../dataset/cyclic_targets/homology/README.md)。

- 实验方法为 X-RAY DIFFRACTION，实验分辨率严格小于 4 Å。
- 观测环肽长度 ≤20 aa。
- 至少 80% 的观测环肽残基，各自至少有一个重原子与完整受体重原子的距离 ≤5 Å。
- 受体使用原始结构中所有标为 receptor 的链及其全部观测氨基酸残基，接触计算在裁剪前进行，包含 SASA 为零的接触。替代构象沿用现有解析器的占有率选择。
- AF3、内部断键和 Cys 均不作为环肽排除条件。Cys 限制适用于另行整理的线性肽。

方法及分辨率来自 2026-11-17 保存的 RCSB 元数据与成员表；7BB7 的电子显微镜方法及 4.4 Å 分辨率另经 RCSB Data API 实时核对，[本次查询结果](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/7BB7_rcsb_verification.json)保存于运行目录。每个环肽残基的接触距离由原始 PDB 坐标重新计算。

## 结果

按上述代表选择顺序累计筛选；计数单位依次为原始复合物和同源组代表。

| Stage | Count |
| --- | ---: |
| Input complexes | 111 |
| Existing homology representatives | 38 |
| Observed peptide length ≤20 aa | 36 |
| Length and contact fraction ≥80% | 24 |
| All criteria, including X-ray and resolution <4 Å | 23 |

7BB7 的观测肽长为 9 aa，8 个残基接触受体（88.89%），长度与接触均合格，排除由实验方法和分辨率两项条件共同导致。同组 7BB6 与 7DW9 也为电子显微镜结构。38 个代表中没有长度恰为 20 aa 的条目，因此本轮 ≤20 aa 与历史 <20 aa 对应相同长度子集。

重新计算的旧 24 例长度及接触残基数与历史准备表逐例一致；旧长度与接触条件也精确复现这 24 个成员。另检查了 20 aa、80% 接触、4 Å 排除边界、非 X 射线方法及缺失分辨率。

## 数据与复现

使用已有 chembio 环境，从仓库根目录执行：

```bash
OPENBLAS_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -B method_development/rfdscreening/bbscreening_benchmark/shared/dataset_definitions/20261201_cyclic/audit.py
```

唯一人工配置为 [config.json](config.json)，实现为 [audit.py](audit.py)。完整结果保存于[独立运行目录](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/)：

- [23 例名单](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/selected_complexes.csv)
- [38 个代表的逐例条件与排除原因](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/representatives.csv)
- [逐残基最小距离](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/peptide_residue_contacts.csv)
- [统计与名单差异](../../../../../../runs/rfdscreening/bbscreening_benchmark/shared/20261201_cyclic_selection/summary.json)

表中结构路径相对 `dataset/cyclic_targets/` 解析。`settings.json` 记录生效条件与来源日期，`run.json` 记录本次执行状态。历史生成输入及其 24 例结果仍对应原实验条件。
