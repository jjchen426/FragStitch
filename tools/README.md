# FragStitch 外部软件与公共工具目录

本目录用于存放跨实验复用的固定软件启动脚本、固定用法说明与独立接口自测（按 `tools/<软件>/` 组织，不建日期目录）。

## 一、既有软件边界（避免重复维护）

| 能力 | 当前权威位置与边界 |
| :--- | :--- |
| 片段拼接与内置 AF3 调度 | 由 `engine/` 子模块维护（`engine/src/fragment_stitch_v3/`）；不在此目录复制第二份 AF3 调度器 |
| 天然骨架召回基准公共模块 | 随基准项目整体迁入 `benchmark/bbscreening_benchmark/scripts/benchmark_model/`；不再复制到 `tools/` |
| 成熟旧应用与旧脚本 | `AFscreening/src/afscreening/af3_runner.py`、`AFscreening/scripts/af3/run_af3_slim.py`、`AFscreening/scripts/path_config.py` 等留存旧仓，不直接搬入或隐式回退导入 |

## 二、本机复用环境（不入 Git）

- **拼接引擎与通用基准测试**：`/home/junjiechen/miniforge3/envs/foundry/bin/python`
- **BBscreening 基准与 BioPython 测试**：`/home/junjiechen/miniforge3/envs/chembio/bin/python`
- **统一序列设计（ProteinMPNN）**：`/home/junjiechen/miniforge3/envs/ligandmpnn/bin/python` + `/home/junjiechen/install/LigandMPNN/run-no-pdb.py` + `proteinmpnn_v_48_020.pt`
- **统一结构预测（AlphaFold 3）**：本机既定 AF3 环境与模型目录（通过运行时配置提供，不在仓库内保存机器私有路径或密钥）
