# RFDscreening 共享只读资产说明（`shared/`）

本文件是 `rfdscreening/shared/` 的**唯一权威说明**（合并原 `README.md` 与 `fragments_README.md`）。`method_development/rfdscreening/shared/{af3,fragments}` 通过相对软链接指向实体目录 `runs/rfdscreening/shared/{af3,fragments}`（`runs/` 整树由 Git 忽略）。各资产的实时数量一律以对应机生清单为准，本页维护目录契约、入库规范与刷新脚本。

---

## 一、共享资产目录总览（`runs/rfdscreening/shared/`）

| 路径 | 职责与组织结构 | 实时清单 / 权威入口 |
|---|---|---|
| `shared/af3/` | 主共享 AF3 线性肽预测池，按 `<pdb>/lin_<sequence>/` 保存 15 模型完整目录（`.complete`、`seed-42..44_sample-0..4`、`*_ranking_scores.csv`、`*_contact_probs_uint8.npz`；新写入目录同处保存 `input.json`）。 | 目录实体（含历史归并及后续直接写入条目） |
| `shared/_work_af3/prepared_inputs/` | 历史 `shared/af3/` 条目的输入证明 JSON（`<pdb>/lin_<sequence>.json`）；全部 `mmcifPath / unpairedMsaPath / pairedMsaPath` 统一使用相对路径 `../../../af3_inputs/assets/...`（0 条绝对路径），极少数早期旧预测保留无原始 JSON 溯源状态。 | 目录实体 |
| `shared/af3_inputs/assets/` | 去重受体模板与 MSA 资产（每靶 `template_0.cif` + `unpairedMsa.a3m` + 共用 `empty_pairedMsa.a3m`）。 | `runs/rfdscreening/shared/af3_inputs/assets_manifest.json` |
| `shared/af3_sources/` | 8 个历史来源隔离的 V2/V3 AF3 预测池，避免同键异协议互相覆盖；随池 `prepared_inputs/` 同样全部改为相对路径指向 `af3_inputs/assets/`（只读原位留存）。 | `runs/rfdscreening/shared/af3_sources/README.md` |
| `shared/fragments/` | 统一上游片段只读库（零冗余相对软链接视图），按受体干净度与互不相交圈层组织。 | `runs/rfdscreening/shared/fragments/manifest.csv` · `registry_summary.json` |
| `shared/fragpdb/full_fragpdb_mode_a_dedup020/` | FragPDB 供体检索索引（线性主线暂缓使用，留存归档与后续环肽应用）。 | 目录实体 |

---

## 二、共享 AF3 直接写入与消费规范

1. **新实验直接写入规范**：
   - **同目录安全直写**：新 AF3 计算直接写入 `runs/rfdscreening/shared/af3/<pdb>/lin_<seq>/`，同目录保存相对路径版 `input.json`（指向 `shared/af3_inputs/assets/`）。写入过程按预测键加目录级 `fcntl.flock` 锁，以原子文件替换写入各模型与摘要，校验完整后最后发布 `.complete`，确保并发安全并保留已有 `input.json`。
   - **实验侧 5 列索引清单**：各实验在其运行目录保存 5 列 CSV `af3_index.csv`（`pdb,sequence,prediction_dir,input_json,status`；状态取 `computed` / `reused` / `pending` / `failed` / `input_unverified`）记录所用共享条目与复用状态，取消实验暂存搬运、`af3_shared_promotion.json` 与反向软链接。
2. **V3 引擎与历史条目复用**：
   - V3 `AF3Predictor` 配置 `shared_output_root` 后，直接按 `<root>/<pdb>/lin_<seq>/input.json` 校验复用与并发直写；历史分置于 `shared/_work_af3/prepared_inputs/` 的条目通过 `evaluate.cache_entries` 显式绑定输入 JSON 复用，`shared/af3_sources/` 保持原位只读留存。

---

## 三、统一上游片段只读库（`shared/fragments/`）

```text
runs/rfdscreening/shared/fragments/
├── manifest.csv                        # 唯一权威检索表（span5A, natL, crop_status, n_h5/n_outer_5_8/n_h8, 样本数, status, superseded_by）
├── registry_summary.json               # 自动汇总统计与最后刷新时间
└── rfd4_k16_8mer/
    ├── clean/<pdb>/                    # 确定可用干净靶点（每靶唯一目录，含 L5 与 6–19 aa 55 靶）
    │   ├── hotspots.csv                # 每热点一行：hotspot_id, shell(h5 | outer_5_8), distance_A, sasa_A2, hotspot_atoms, n_samples
    │   ├── h5/                         # <= 5.0 Å, SASA > 0（与 outer_5_8 严格互斥，统一暴露 h5/inference_samples/）
    │   ├── outer_5_8/                  # 5.0 < d <= 8.0 Å, SASA > 0 外圈样本（阶段一、恢复后的 3plu/2cny、及补采的 5fml）
    │   └── prepared_h8/                # 既有全量 H8 prepare 打包产物（3plu, 2cny）
    └── crop_affected_H5/<pdb>/         # 18 个历史旧裁切受影响靶点（切面穿模 >1%，严格隔离留存溯源；已被全长替代的 4 靶在 manifest.csv 标注 superseded_by）
        ├── hotspots.csv
        └── h5/
```

- **读取约定**：仅取 `H5` 读 `clean/<pdb>/h5/`；取全量 `H8` 合并 `clean/<pdb>/h5/` 与 `clean/<pdb>/outer_5_8/`；严禁将 `crop_affected_H5/` 混入正式评估。
- **幂等刷新脚本**：`method_development/rfdscreening/shared/build_fragments_registry.py`（已支持同时扫描直接 `inference_samples/` 与 `shards/*/inference_samples/` 两种历史布局，随时可安全重跑刷新 `manifest.csv` 与 `hotspots.csv`）。
- **`3plu / 2cny` 外圈无损恢复脚本**：`method_development/rfdscreening/shared/recover_outer_cifs_from_prepare.py`（从 `20261205_run1/v3_stitch/arm_c_h8_full_100h/{3plu,2cny}/run/prepare/` 以 Kabsch `SE(3)` 残差 `< 10⁻¹³ Å` 无损恢复全重原子复合物 `.cif.zst`）。

---

## 四、历史归并留档（2026-12-02 / 12-03 只读记录）

早期 V1/V2 `fragment_stitch*/trials/` 线性肽 AF3 池于 2026-12-02 初次归并（12 池、15,430 唯一键）并于 2026-12-03 扩充归并（17 池、30,893 唯一键），审计产物原位保留作溯源参考（原输入池与 `_work/consolidation` / `_incompatible` 临时目录已随 V1/V2 源码归档至 Git 标签 `archive/rfdscreening-v1-v2-20261208`）：
- [consolidation_audit.json](consolidation_audit.json)（2026-12-03 归并审计）
- [consolidation_summary.csv](consolidation_summary.csv)（2026-12-03 逐靶统计）
- 历史归并脚本 `consolidate_af3_cache.py` 已在归并完成后退役并移出工作树，完整源码留存于 Git 历史（父仓提交 `c848fd5c`）。
