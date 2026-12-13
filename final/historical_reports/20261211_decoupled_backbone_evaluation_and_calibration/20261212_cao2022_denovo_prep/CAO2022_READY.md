# Cao 2022（12 蛋白 / 13 位点）De Novo 生成就绪清单与阶段 5 预声明协议

> 所有材料位于本目录：[cao2022_13sites_ready.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/20261212_cao2022_denovo_prep/cao2022_13sites_ready.csv) · [cao2022_139hotspots_exposure_aware.csv](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/20261212_cao2022_denovo_prep/cao2022_139hotspots_exposure_aware.csv) · [cao2022_denovo_manifest.json](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/20261212_cao2022_denovo_prep/cao2022_denovo_manifest.json) · [cao2022_apo_af3_summary.json](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/20261212_cao2022_denovo_prep/apo_af3_check/cao2022_apo_af3_summary.json)

## 1. 已完成核验项目

1. **13/13 连续受体结构与 AF3 MSA 一致性验证通过。** 全部 13 个位点连续编号 `1..N`，最大肽键 `C–N = 1.404 Å ≤ 2.2 Å`，受体 mmCIF、AF3 输入序列与 `unpairedMsa` 首条查询序列逐残基完全一致。
2. **暴露度感知热点原子规则（`τ = 5.0 Å²`）落地，总计 139 个热点。** 规则为 `Gly/Pro → ALL`，其余残基在 `SASA_tip ≥ 5.0 Å²` 时取 `TIP`（Ala 取 `CB`），否则若 `SASA_bb ≥ 5.0 Å²` 时回退 `BB`。139 个热点分布为 **133 `TIP`、2 `CB`、3 `ALL`、1 `BB`（`cd3d_1xiw A20I`：`SASA_tip=0.0`，`SASA_bb=19.45 Å²`）**。
3. **13 位点 Apo-AF3 折叠保真检验捕获关键构象翻转风险并完成晶体模板锁定与环区屏蔽复验。**
   - 标准 MSA + 既有模板下，`9/13` 位点全局 `Cα RMSD < 2.0 Å`；**`h3_ha_4fnk`（H3_HA 单体 HA2 干区）因缺失 HA1 冠部约束在 AF3 中翻转至后融合伸展卷曲螺旋（全局 `52.511 Å` / 热点 `53.989 Å`）**。
   - 引入 **`msa_crys`（保留完整 MSA + 目标晶体结构作单模板）** 后，完整模板下 `13/13` 位点热点区 `Cα RMSD ≤ 1.824 Å`、`11/13` 全局 `Cα RMSD < 2.0 Å`。
   - 按 `AGENTS.md` 规范，仅对晶体实测有观测坐标的残基建立模板映射：`af3_msas_crystal_pinned/` 内含 **2 份完整晶体模板**（`h3_ha_4fnk` `172/172`、`pdgfr_3mjg` `202/202`，均无重建环）与 **2 份屏蔽 `pdbfixer` 重建环区模板**（`cd3d_1xiw` 屏蔽 `A54–61` 映射 `63/71`、`fgfr2_1ev2` 屏蔽 `A46–57` 映射 `102/114`；原始 `af3_msas/` 保持不动）。
   - 屏蔽后 Apo-AF3 复验结果：`cd3d_1xiw` 全局 **`1.718 Å`** / 热点 **`2.198 Å`**（较未屏蔽 `0.737 Å` 回升至 `2.0 Å` 线略上方），`fgfr2_1ev2` 全局 `2.929 Å` / 热点 `1.720 Å`。据此，屏蔽合规口径下 **`12/13` 位点热点 `Cα RMSD < 2.0 Å`、`11/13` 全局 `< 2.0 Å`**。
   - **清单显式接线已完成**：`cao2022_denovo_manifest.json` 与 `cao2022_13sites_ready.csv` 已新增 `template_mode`、`apo_hotspot_gt2A_masked` 与 `af3_msa_recommended_json` 字段，自动将 4 个晶体模板位点（`h3_ha_4fnk`, `pdgfr_3mjg`, `cd3d_1xiw`, `fgfr2_1ev2`）指向 `af3_msas_crystal_pinned/`，其余 9 个位点指向 `af3_msas/`。

## 2. 13 位点总表

| 位点 ID | 蛋白 | 长度 | 热点数 | MSA 深度 | 基础全局 / 热点 Cα RMSD (Å) | 推荐模板全局 / 热点 Cα RMSD (Å) | `template_mode`（`gt2A` 标记） | 热点规则构成 |
|---|---|---:|---:|---:|---:|---:|---|---|
| `h3_ha_4fnk` | H3_HA | 172 | 10 | 822 | **52.511 / 53.989** | **5.678 / 1.824** | `crystal_pinned_full` | 10 TIP |
| `trka_1www` | TrkA | 101 | 9 | 1,426 | 0.486 / 0.296 | — | `standard_msa` | 8 TIP, 1 ALL |
| `fgfr2_1ev2` | FGFR2 | 114 | 11 | 2,599 | 2.955 / 1.809 | 2.929 / 1.720（屏蔽；未屏蔽 `2.894/1.783`） | `crystal_pinned_loop_masked` | 9 TIP, 1 ALL, 1 CB |
| `egfrn_1mox` | EGFR | 165 | 11 | 5,772 | 1.139 / 0.440 | — | `standard_msa` | 11 TIP |
| `egfrc_4uv7` | EGFR | 171 | 12 | 6,440 | 1.034 / 1.491 | — | `standard_msa` | 12 TIP |
| `pdgfr_3mjg` | PDGFR | 202 | 11 | 2,769 | 2.129 / 1.622 | **1.358 / 1.257** | `crystal_pinned_full` | 10 TIP, 1 CB |
| `ir_4zxb` | IR | 156 | 11 | 6,430 | 0.739 / 0.254 | — | `standard_msa` | 11 TIP |
| `igf1r_5u8r` | IGF1R | 151 | 12 | 5,525 | 1.409 / 0.437 | — | `standard_msa` | 12 TIP |
| `tie2_2gy7` | TIE2 | 188 | 10 | 377 | 1.350 / 1.045 | — | `standard_msa` | 9 TIP, 1 ALL |
| `il7ra_3di3` | IL-7Ra | 193 | 11 | 610 | 0.842 / 0.779 | — | `standard_msa` | 11 TIP |
| `cd3d_1xiw` | CD3d | 71 | 10 | 169 | 2.080 / 2.278 | **1.718 / 2.198**（屏蔽；未屏蔽 `1.405/0.737`） | `crystal_pinned_loop_masked`（`apo_hotspot_gt2A`） | 9 TIP, 1 BB |
| `tgfb_3kfd` | TGFb | 112 | 11 | 6,839 | 1.078 / 1.211 | — | `standard_msa` | 11 TIP |
| `virb8_4o3v` | VirB8 | 142 | 10 | 79 | 1.221 / 0.313 | — | `standard_msa` | 10 TIP |

## 3. RFD4 生成配置就绪状态

- `rfd4_specs/8mer/`：全部 13 位点 8-mer 片段库 YAML（逐热点单点条件，`C_SEQ_PROB_CYS: '0.0'` 已按 `res_name == 'PEP'` 锁定，共 139 热点 × 100 轨迹 = 13,900 条）。
- `rfd4_specs/direct_template/`：全部 13 位点等预算 Direct 对照模板 YAML（按暴露度选取 3 个疏水核心热点，`C_SEQ_PROB_CYS: '0.0'` 按 `res_name == 'PEP'` 锁定，模板默认 `PEP:12-12`，启动时按选定目标长度替换）。

## 4. 阶段 5（Cao 2022 13 位点外部盲测）揭盲前预声明评测与计分协议

以下规则依据阶段 1–4B 全 14 靶验证结果在外部结果产出前正式锁定（同步记录于 `cao2022_denovo_manifest.json["stage5_preregistered_protocol"]`，详见 [STAGE4_REPORT.md](file:///home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/experiments/20261211_decoupled_backbone_evaluation_and_calibration/20261212_stage4b_production_ranking_and_designers/STAGE4_REPORT.md)）：

1. **公平对齐与固定分母**：Stitch 与 Direct 共用同一受体输入、同一 139 声明热点评价表位、同一 `Geom_OK ∧ Interface_OK` 准入与 `A+guard` 闭合，每目标长度分配相同计划评估槽数；空槽保留在固定生产分母内（单列条件命中率供诊断）。
2. **Stitch 引擎与搜索预算**：锁定 `B1`（`typed_dp_prior="min_direct_v1"`, `root_trimming="off"`, `overlap_rmsd_A=0.40 Å`, `trans_seam_screen=True`）+ `v2_rigid_body` + `A+guard`；每 `(位点, 目标长度)` 在 `100H` 片段库上运行 **5 独立种子 × 10K 评估合池去重**（与阶段 4B 共识 `cluster_size` 严格一致）。
3. **零参数对称选样**：双臂统一过滤 `is_core == True`（`W_fragpdb_p999`）且 `ss_class ∈ {H, E}`，按无监督 `cluster_size` 降序（`cluster_id` 确定性破平）取每 `(位点, 长度)` Top-K。
4. **离散长度格、主比较分母与序列设计器**：
   - **默认建议长度格（已写入 `cao2022_denovo_manifest.json`，开跑前由用户最终确认）**：联合对比主分层取 **`L = 8, 10, 12, 14`**，每 `(位点, 长度)` 双臂各规划 **3 个评估槽**（固定主分母 = `13 位点 × 4 长度 × 3 槽 = 156 槽/臂`，计划内未填满的空槽记 0）；**`L15–L18`**（默认参考格 `L = 16`）仅归入 **Direct 专项参考轨**，不计入 Stitch 联合对比分母。
   - **序列设计器**：主设计器唯一锁定 **`Hybrid 5+5`（前 5 条 `LigandMPNN` + 前 5 条 `RFD4-IF` `tsr_k=2.0`，等 10 序列 AF3 预算，全链路禁用 Cys）**；同等级单设计器备选 **`RFD4-IF (10)`** 仅允许启动前全局切换，严禁逐位点事后择优。
5. **三大主终点、空参照池计分与模板敏感性分列**：
   - 主终点：① 固定分母严保真 **`Hit_60`** 成功槽数；② 交付 `≥ 1` 个**双态严格新颖 `Hit_60`** 的独立位点数（`/13`）；③ 受体对齐坐标系下确定性去重的重折叠终态簇数（`hit_clusters_af3_2p5A`、`hit_clusters_60_af3_2p5A`、`dual_novel_hit_clusters_60_af3_2p5A`，分别报 `1-rep` 与 `all-models`）。
   - **Direct 全有效参照池为空时的计分口径**：双态新颖性判定参照为 **Direct 全有效池**（与 Direct Top-3 是否填满分开处理）。若某 `(位点, 长度)` 的 Direct 全有效池为空，该格最近邻距离记为 `NA`；Stitch 在该格的严保真命中仍计入 `Hit_60` 并单列 `direct_empty_supply_only_hit60` 供样贡献，而 `dual_state_novel_Hit_60` 仅计有非空 Direct 参照池可核验的阳性；该位点保留在 `/13` 中，其余长度的有效阳性正常计入。
   - 模板与 Apo 敏感性分列：在主报告中并列 **全部 13 位点**、**12 位点（剔除屏蔽 Apo 热点 RMSD `2.198 Å` 的 `cd3d_1xiw`）** 与 **9 位点（仅 `standard_msa`，剔除全部 4 个晶体模板位点）** 三组汇总，透明披露模板依赖。
