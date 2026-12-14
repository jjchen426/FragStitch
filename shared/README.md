# FragStitch 跨实验共享资源说明

本目录登记 `FragStitch` 跨实验共享的配置、复现启动器、协议文档与只读数据资产目录结构。全部共享原始数据资产已整树迁入本仓 `runs/shared/`（由根目录 `.gitignore` 整目录忽略）。

## 一、本仓共享只读数据资产（`runs/shared/`）

| 资产类别 | 本仓实体路径（Git 忽略） | 用途与说明 |
| :--- | :--- | :--- |
| 共享 AF3 预测池 | `runs/shared/af3/` | 历史 15 模型 AF3 预测缓存；复用时须经 `AF3Predictor` / `_verify` 完整核验 |
| 去重受体 MSA 与模板资产 | `runs/shared/af3_inputs/assets/` | 每靶连续真实受体序列、`template_0.cif`、`unpairedMsa.a3m` |
| 历史来源隔离 AF3 池 | `runs/shared/af3_sources/` | 8 个早期历史预测池，只读留存 |
| 上游片段只读库 | `runs/shared/fragments/` | `rfd4_k16_8mer/{clean,crop_affected_H5}` 与 `manifest.csv`（严禁混入 `crop_affected_H5`） |
| FragPDB 供体索引 | `runs/shared/fragpdb/full_fragpdb_mode_a_dedup020/` | 桥接供体检索索引，线性主线当前未启用 |

## 二、本目录受 Git 跟踪的工具与说明

- [PROTOCOL.md](PROTOCOL.md)：共享片段池、受体资产与 AF3 缓存核验协议。
- [historical_repro.py](historical_repro.py)：19 项历史片段拼接实验的统一隔离复现启动器（按 40 位 `engine_commit` 从内置 `engine/` 导出精确引擎代码，输出严格写入新 `runs/` 子目录）。
- [build_fragments_registry.py](build_fragments_registry.py) · [recover_outer_cifs_from_prepare.py](recover_outer_cifs_from_prepare.py)：片段只读库构建与外圈片段恢复脚本。
- [consolidation_summary.csv](consolidation_summary.csv) · [consolidation_audit.json](consolidation_audit.json) · `historical_helpers/`：共享 AF3 缓存归并审计记录与历史辅助模块。
- **机器本地配置**：`configs/machine.json`（受 `.gitignore` 忽略，不入库）保存本机 AF3 与 ProteinMPNN 可执行路径和权重目录。
