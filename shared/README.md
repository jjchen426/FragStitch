# FragStitch 跨实验共享资源说明

本目录登记 `FragStitch` 跨实验共享的配置、资产说明与外部出处，不直接复制数百 GiB 历史原始数据，也不引入指向旧仓源码树的隐式 Python 导入。

## 一、历史共享只读资产出处（保留于旧仓 `AFscreening`）

以下既有只读数据资产继续原位保留于 `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/`（详细结构与刷新工具原位于 `AFscreening/method_development/rfdscreening/shared/README.md`，提交 `84a4879`）：

| 资产类别 | 旧仓实体路径（只读引用） | 用途与说明 |
| :--- | :--- | :--- |
| 共享 AF3 预测池 | `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/af3/` | 历史 15 模型 AF3 预测缓存；复用时须经 `AF3Predictor` / `_verify` 完整核验 |
| 去重受体 MSA 与模板资产 | `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/af3_inputs/assets/` | 每靶连续真实受体序列、`template_0.cif`、`unpairedMsa.a3m` |
| 历史来源隔离 AF3 池 | `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/af3_sources/` | 8 个早期历史预测池，只读留存 |
| 上游片段只读库 | `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/fragments/` | `rfd4_k16_8mer/{clean,crop_affected_H5}` 与 `manifest.csv`（严禁混入 `crop_affected_H5`） |
| FragPDB 供体索引 | `/home/junjiechen/work/AFscreening/runs/rfdscreening/shared/fragpdb/full_fragpdb_mode_a_dedup020/` | 桥接供体检索索引，线性主线当前未启用 |

## 二、新仓共享资产管理原则

- 凡新生成的共享配置或小型文本清单提交至 `FragStitch/shared/` 并注明版本来源。
- 大体量只读缓存或运行输出统一置于 `runs/`（Git 忽略）或显式通过实验配置声明外部只读路径，不复制进 Git 跟踪目录。
