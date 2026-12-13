# 受体裁剪：论文、官方建议与输入语义

核查日期：2026-11-17。范围为 RFD1、RFD2、RFD3、RFD4-Proteina、BoltzGen 和 Boltz/Boltz-2；用于本实验天然短肽周边受体裁剪的方案分析。此次只核对文献、文档和源码，未执行裁剪或模型预测。

## 结论与建议

“保留界面两侧至少 5 aa、保留天然肽周围至少 10 Å 结构”适合作为本项目待验证的候选裁剪约束。其中约 10 Å 有 **RFD1 官方推理输入准备经验建议**；本次核查资料没有提供“5 aa + 10 Å”跨模型、跨靶点的普适验证。RFD1 同时要求保留二级结构、减少链断点；RFD3 强调完整保留表位和会限制设计空间的周边结构。[S1][S2]

建议先选天然结构域边界、柔性连接区及远离界面的末端截短。内部删除一个连续区间可以减少保留片段数，但仍会产生两个新的片段边界；应保留原始残基映射，分别检查断点附近二级结构、暴露核心、远端空间遮挡以及模型实际接收的聚合物连接关系。RFD1 的核心暴露警告和 RFD3 的完整靶点冲突警告直接支持这些检查；具体检查策略属于本项目的方法选择。[S1][S2]

5 aa 是序列距离，10 Å 是空间距离，两者分别约束不同对象。5 aa 不保证断点位于界面空间外；空间半径也不保证保留完整螺旋、β片层或结构域。若采用此方案，应明确：删除区间 `[a,b]` 包含端点；序列缓冲按原始聚合物的序列位置计算；空间邻域按指定原子集合计算。若将 10 Å 定义为天然肽周围所有受体重原子的最小距离，则应保留所有满足距离条件的受体残基。RFD1 原文没有定义这个精确原子级算法；这是本项目对经验建议的操作化定义。[S1]

## 模型行为

| Model | Inference input | Numeric evidence | Internal deletion |
| --- | --- | --- | --- |
| RFD1 | 官方鼓励截短大型靶点，保存二级结构并减少断链；热点限定预期结合区 | 目标位点各侧约 10 Å，属于经验建议 | receptor contig 路径保存缺失区间的 residue-index jump；`/0 ` 表示链间 200 位跳跃。输出 PDB 的连续编号不能替代模型内部映射检查 |
| RFD2 | contig 支持多链、同链多个 crop；PPI 示例配置提供裁剪后索引修正 | 训练 crop_size=256；索引修正中的 3 Å/4 Å 分别是断点检测阈值与缺失长度估计尺度 | `RenumberCroppedInput` 对连续索引但 C–N 距离 >3 Å 的位置增加索引间隙；按 Cα 距离/4 Å 估计，属于启发式修正 |
| RFD3 | 手工裁剪，保留热点、整体表位和会造成完整靶点冲突的结构 | 教程按 PD-L1 结构选择删除 A132–236，未给统一裁剪半径 | 同一 contig 中 `A120-170,A203` 会直接连接 A170 与 A203；需显式 `/0` 或保持实际支持的断链输入 |
| RFD4-Proteina | 支持预先裁剪结构、注释 CIF、contig 子集和条件设置 | 256/384 token 是论文训练裁剪预算；非推理半径 | 保留同链原编号间隙可供键图距离恢复；contig 会连续重编号，不能随意替代该路径 |
| BoltzGen | `include`、`exclude`、`include_proximity` 选择现有结构 | 官方示例半径 28 Å、35 Å；均为示例参数，半径必须显式给出 | 默认提取保留 residue-index gap；`reset_res_index` 会清除该间隙 |
| Boltz/Boltz-2 | 普通结构预测与 affinity 路径分开 | 训练 neighborhood 0–40 是序列邻域大小；Boltz-2 affinity 推理最多 256 token、2048 atom、200 protein token，neighborhood=10 是残基邻域参数 | 从两段序列直接拼接为一个输入蛋白会改变链定义；需要分链或已验证的间隙表示 |

表中依据为 [S1]–[S8]。普通预测的链表示建议是依据输入链与残基索引语义作出的工程判断；此次未执行序列重组试验。

RFD2 的 `RenumberCroppedInput` 修改 `indep.idx`，未重新生成真实缺失残基，也未恢复原始删除区间长度。其 PPI 示例 `aa_ppi.yaml` 启用了该变换，但同一文件引用开发者路径中的实验 checkpoint；因此这里将其作为仓库中存在的推理实现，不认定为论文稳定 PPI 工作流或所有任务的默认设置。保留准确原始编号与链映射仍优于依靠几何估计补回间隙；这些 3 Å、4 Å 数字也不是受体保留半径。[S8]

## RFD4 内部裁剪需要保留的语义

RFD4 补充材料 S2.3.3 说明训练时先在完整键图上计算距离，再裁剪；推理时允许提供内部缺失区间。当前源码的 `fill_res_id_gaps=is_inference` 路径，根据同一 `chain_iid`、同一 `C_IDXGRP` 内的 `res_id` 间隙，在用于计算最短键图路径的副本中恢复缺失间距。实际保留的原子之间的直接键仍独立计算。因此“保留同链编号间隙”与“拆成两个独立分子片段”是不同输入条件。[S3]

对于仍属于同一天然受体的非连续裁剪，候选准备方式是：保留原链身份与原始 `label_seq_id` 间隙、保留真正存在的键、保持适当 IndexGroup，使用注释 CIF/结构 API 路径，并检查解析后的键与路径特征。若只想把两段定义为断开的独立链，则应使用不同输出链 ID，同时保持固定坐标的同一坐标系。这两种表示需要按研究目的选择。[S3]

当前 contig 文档声明每个 `/0` 分隔段生成一个输出链，但源码还要求各输出链 ID 唯一：`A1-40,/0,A81-120` 会触发重复输出链 A 错误。`A1-40,A81-120` 则在同一 run 中重新连续编号，失去原始间隙。若使用分链方案，需要预先给两段不同链 ID；若使用同分子间隙方案，应避免通过这个会连续重编号的 contig 子集步骤。[S4]

由此可判断：任何把内部删除后的两段写成单链、从 1 连续重编号的准备步骤，都会抹掉此处需要保留的间隙信息。只核对裁剪后的原子坐标一致，无法确认模型收到的拓扑一致。[S3][S4]

## BoltzGen 的半径和编号含义

`include_proximity` 从每个残基的 `atom_center` 坐标计算距离；标准氨基酸对应 Cα。它采用严格 `< radius`，再与 `include` 选择相交，随后应用排除条件。因此其 `radius: 10` 与“天然肽—受体任意重原子最小距离 ≤10 Å”有不同选择结果。28 Å 示例围绕受体 A26–31、A381、A408，35 Å 示例围绕 A10–16；两者也不是围绕整个天然肽的统一半径。[S5]

结构提取默认 `res_reindex=False`，tokenizer 将原残基索引传入 `res_idx` 和 `feature_res_idx`。若开启 `reset_res_index`，则将该链重编号为连续整数。对内部删除，应保留默认编号间隙，且检查下游写出与再读入是否维持该信息；若跨模型统一导出为独立链，需分别映射 hotspot、binding 标签及原始残基。[S5]

## 训练裁剪与推理裁剪的边界

RFD4 论文 S2.3.2 的连续/空间裁剪以 token 预算为约束，空间裁剪保留采样 query atom 附近的 token；binder 任务在预算允许时完整保留 binder，剩余预算分给附近受体。论文所述 flow 预训练 256、微调 384、AE 256 均属于训练条件。本地开发文档部分训练配置已使用 384，因此这里保留论文版本与本地配置的区别，不将任何一个数字当作通用推理限制。[S3]

RFD3 本地训练配置也包含 384-token crop、15 Å crop-center cutoff 和 4.5 Å hotspot 接触参数。这三个数各自服务训练预算、采样中心和热点定义；RFD3 推理教程没有把它们规定为受体裁剪半径。[S2][S6]

Boltz 的 `BoltzCropper` 在 token 预算下混合空间与连续裁剪，`min_neighborhood=0,max_neighborhood=40` 控制序列邻域。BoltzGen 默认训练配置 `max_tokens=512` 同样是训练数据配置。Boltz-2 **affinity 推理**是一个例外：源码明确在 `self.affinity` 时调用 `AffinityCropper`，其距离以配体 token 为参照，在 token/atom 预算内选局部上下文。这不为天然短肽受体的结构预测或生成确定通用裁剪半径。[S6][S7]

## 文献身份

| Work | Identity | Evidence used |
| --- | --- | --- |
| RFdiffusion | Watson et al., *De novo design of protein structure and function with RFdiffusion*, Nature, 2023；DOI `10.1038/s41586-023-06415-8` | 原论文身份与模型背景；约 10 Å 建议来自官方 README |
| RFdiffusion2 | Ahern et al., *Atom-level enzyme active site scaffolding using RFdiffusion2*, Nature Methods, 2025；DOI `10.1038/s41592-025-02975-x` | 已缓存正式论文首页；README 仍引用预印本；此处裁剪结论来自具体源码和示例配置 |
| RFdiffusion3 | Butcher et al., *De novo Design of All-atom Biomolecular Interactions with RFdiffusion3*, bioRxiv；DOI `10.1101/2025.09.18.676967` | 官方 citation 与推理文档、训练配置 |
| RFD4-Proteina | Corley et al., *Biomolecular design through latent reasoning with RFD4-Proteina*；当前官方 README 已引用 bioRxiv v1，DOI `10.64898/2026.11.12.766037` | 本地早期官方论文文本 S2.3.2–S2.3.3，加当前官方源码交叉核对 |
| BoltzGen | Stark et al., *BoltzGen: Toward Universal Binder Design*, bioRxiv, 2025；DOI `10.1101/2025.11.20.689494` | 当前官方 citation、公开输入示例与解析源码 |
| Boltz-1 | Wohlwend et al., *Boltz-1: Democratizing Biomolecular Interaction Modeling*, 2024；DOI `10.1101/2024.11.19.624167` | 官方 citation 与训练裁剪实现 |
| Boltz-2 | Passaro et al., *Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction*, 2025；DOI `10.1101/2025.06.14.659707` | 官方 citation 与 affinity 推理实现 |

RFD4 的新 DOI 在本次实时核查官方 README 时确认；本地 2026-10-22 缓存的全文早于 2026-11-12 的 bioRxiv 版本，本文没有声称已经逐字核对新版本全文。

## 来源定位

- **[S1] RFD1**：官方 [README](https://github.com/RosettaCommons/RFdiffusion/blob/main/README.md)，重点 *Truncating your Target Protein* 和 hotspot 小节；2026-11-17 通过官方 raw 地址实时复核。当地副本：[README.md:195](/home/junjiechen/install/RFdiffusion/README.md:195)、[README.md:272](/home/junjiechen/install/RFdiffusion/README.md:272)、[README.md:294](/home/junjiechen/install/RFdiffusion/README.md:294)。receptor 的间隙处理：[contigs.py:279](/home/junjiechen/install/RFdiffusion/rfdiffusion/contigs.py:279)、[contigs.py:335](/home/junjiechen/install/RFdiffusion/rfdiffusion/contigs.py:335)。原论文：[Nature DOI](https://doi.org/10.1038/s41586-023-06415-8)。
- **[S2] RFD3**：官方 [binder tutorial](https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/docs/tutorials/binder_design_tutorial.md) 与 [input.md](https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/docs/input.md)，2026-11-17 实时复核裁剪与直接成键说明。本地：[binder_design_tutorial.md:106](/home/junjiechen/install/foundry/models/rfd3/docs/tutorials/binder_design_tutorial.md:106)、[input.md:191](/home/junjiechen/install/foundry/models/rfd3/docs/input.md:191)、[input.md:204](/home/junjiechen/install/foundry/models/rfd3/docs/input.md:204)、[README.md:193](/home/junjiechen/install/foundry/models/rfd3/README.md:193)。
- **[S3] RFD4 论文与 gap 特征**：当前 [官方 citation](https://github.com/RosettaCommons/RFD4-Proteina#citation)、[bioRxiv v1](https://www.biorxiv.org/content/10.64898/2026.11.12.766037v1)。已缓存早期官方全文：[S2.3.2:2836](/home/junjiechen/install/RFdiffusion4-proteina/research/rfd4_review_20261022/sources/RFD4-Proteina-main.txt:2836)、[S2.3.3:2917](/home/junjiechen/install/RFdiffusion4-proteina/research/rfd4_review_20261022/sources/RFD4-Proteina-main.txt:2917)。[官方 bonds.py](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/src/rfproteina/datapipes/bonds.py) 相关实现于 2026-11-17 实时复核。本地：[bonds.py:229](/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/datapipes/bonds.py:229)、[bonds.py:388](/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/datapipes/bonds.py:388)、[pipeline.py:1274](/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/datapipes/pipeline.py:1274)。
- **[S4] RFD4 contig**：[官方参考](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/reference/yaml-json.md) 与 [官方解析源码](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/src/rfproteina/inference_utils/contig_spec.py)，2026-11-17 实时复核。本地：[yaml-json.md:60](/home/junjiechen/install/RFdiffusion4-proteina/docs/reference/yaml-json.md:60)、[contig_spec.py:191](/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/inference_utils/contig_spec.py:191)、[contig_spec.py:274](/home/junjiechen/install/RFdiffusion4-proteina/src/rfproteina/inference_utils/contig_spec.py:274)。
- **[S5] BoltzGen**：[官方 examples](https://github.com/HannesStark/boltzgen/blob/main/example/README.md)、[官方解析源码](https://github.com/HannesStark/boltzgen/blob/main/src/boltzgen/data/parse/schema.py)，2026-11-17 实时复核半径与保留编号实现。本地：[schema.py:1980](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/data/parse/schema.py:1980)、[schema.py:2349](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/data/parse/schema.py:2349)、[schema.py:2404](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/data/parse/schema.py:2404)、[const.py:587](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/data/const.py:587)、[tokenizer.py:248](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/data/tokenize/tokenizer.py:248)、[28 Å example](/home/junjiechen/install/boltz/boltzgen/example/disulfide_peptide_with_betahairpin_conditioning/proximity_cropped_target.yaml)。
- **[S6] 训练配置**：[RFD3 design_base.yaml:30](/home/junjiechen/install/foundry/models/rfd3/configs/datasets/design_base.yaml:30)、[base_transform_args.yaml:46](/home/junjiechen/install/foundry/models/rfd3/configs/datasets/train/pdb/base_transform_args.yaml:46)、[Boltz crop/boltz.py:128](/home/junjiechen/install/boltz/Boltz/src/boltz/data/crop/boltz.py:128)、[Boltz structure.yaml:30](/home/junjiechen/install/boltz/Boltz/scripts/train/configs/structure.yaml:30)、[BoltzGen train config:154](/home/junjiechen/install/boltz/boltzgen/src/boltzgen/resources/config/train/boltzgen.yaml:154)。
- **[S7] Boltz-2 affinity**：[官方 affinity.py](https://github.com/jwohlwend/boltz/blob/main/src/boltz/data/crop/affinity.py)，默认参数于 2026-11-17 实时复核。本地：[affinity.py:14](/home/junjiechen/install/boltz/Boltz/src/boltz/data/crop/affinity.py:14)、[affinity.py:70](/home/junjiechen/install/boltz/Boltz/src/boltz/data/crop/affinity.py:70)、[inferencev2.py:202](/home/junjiechen/install/boltz/Boltz/src/boltz/data/module/inferencev2.py:202)、[inferencev2.py:238](/home/junjiechen/install/boltz/Boltz/src/boltz/data/module/inferencev2.py:238)、[official citations](https://github.com/jwohlwend/boltz#citation)。

- **[S8] RFD2**：[官方 README](https://github.com/RosettaCommons/RFdiffusion2)、[官方 ppi.py](https://github.com/RosettaCommons/RFdiffusion2/blob/main/rf_diffusion/ppi.py)，`RenumberCroppedInput` 于 2026-11-17 通过官方 raw 端点实时复核。本地：[ppi.py:1165](/home/junjiechen/install/RFdiffusion2/rf_diffusion/ppi.py:1165)、[ppi.py:1234](/home/junjiechen/install/RFdiffusion2/rf_diffusion/ppi.py:1234)、[aa_ppi.yaml:12](/home/junjiechen/install/RFdiffusion2/rf_diffusion/config/inference/aa_ppi.yaml:12)、[aa_ppi.yaml:32](/home/junjiechen/install/RFdiffusion2/rf_diffusion/config/inference/aa_ppi.yaml:32)、[contigs.py:26](/home/junjiechen/install/RFdiffusion2/rf_diffusion/contigs.py:26)、[training pipeline:51](/home/junjiechen/install/RFdiffusion2/rf_diffusion/datahub_pipelines/rf_diffusion.py:51)、[training crop:189](/home/junjiechen/install/RFdiffusion2/rf_diffusion/datahub_pipelines/rf_diffusion.py:189)。

本地版本为 RFD1 `86507b6`、RFD2 `d365cbf`、foundry `faf4299`、RFD4 `2db07bb`、BoltzGen `a3149cf`、Boltz `cb04aec`。本次核查的 RFD2 ppi/示例配置、RFD4 contig/gap 文件与 BoltzGen schema 文件未显示本地未提交修改。实时上游与本地文件行号可能不同，上文分别给出引用入口。

检索工具 `web.run` 多次返回空结果；已通过官方 GitHub raw 端点实时获取核心说明与源码。此次未下载新 PDF、执行模型或对 5 aa/10 Å 做性能验证；最终裁剪条件仍需在本项目的实际输入解析与召回结果上验证。
