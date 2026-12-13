# 环肽 RFD4 backbone-CA TSR 对照实验

2026-11-23 内容保留 Merlin 执行历史；本机入口及验证结果见下方“2026-11-24：junjiechen 迁移与复算”。

实验编号：`20261123_bbscreening_rfd4_tsr_k1_cyclic`。使用全部 24 个环肽靶点、588 个已修正热点；每个热点以 seed 42 连续生成 100 个 5mer，计划 58,800 个样本。

本实验沿用原始受体主链坐标条件 `[N,CA,C,O]`。相对于采用同一热点修正表的主链条件基线，唯一新增科学参数为 `generation.model.bb_ca.simulation_step_params.tsr_k: 1.0`（原值 16.0）。local_latents 的 tsr_k、两类 tsr_sigma、权重、裁剪、输入顺序与采样预算保持一致。原生配置解析记录保存在运行目录 `_work/native_effective_config.yaml`。

人工配置为 `config_5mer.yaml`，省略原生默认项和无关模型配置；`run_5mer.sh` 调用通用运行脚本及 HDFS 增量归档包装器。Merlin 初始 batch 为 100，并保留已有 OOM 降批与单卡多任务策略。

输入复用 `runs/rfdscreening/shared/20261123_bbscreening_rfd4_sidechain_fixed_cyclic/inputs`，不复制任何旧结果。新结果保存在 `runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1`，分析写入该目录的 `results/analysis`。

此前 `20261123_bbscreening_rfd4_sidechain_fixed_cyclic` 的全重原子受体坐标实验于 2026-11-23 按用户要求暂停。暂停保留完整与部分输出；调度表中由此次 SIGTERM 产生的失败状态表示人为中断。其 CPU 分析与增量归档继续收尾。

## 当前 TSR 实验的刷新续跑

2026-11-23 按用户要求停止当时仍在生成的环肽任务。已保存 124 个完整热点、12,400 个样本；其余 464 个热点当时均为零输出，没有需要删除的部分样本。原运行按只读科学结果保留，父执行组的人为中断状态不用于筛除完整热点。

`config_refresh_5mer.yaml` 与 `run_refresh_5mer.sh` 在独立的 `benchmark_rfd4_5mer_refresh_20261123` 运行目录生成剩余 464 个热点，保持原顺序、seed 42、每热点连续 100 个样本、5mer、受体主链坐标、bb_ca tsr_k=1、初始 batch 100 及已有 OOM 降批与 GPU 调度。原完整热点与新热点互不重叠，合计原始 588 个热点。分组清单见新运行 `_work/refresh_provenance.json`。

## 2026-11-24：junjiechen 迁移与复算

完整范围为 24 个靶点、588 个新规则热点、58,800 个原始样本。数据直接保存于本实验同名 `runs`、`method_development` 和 `final` 目录。

`benchmark_model/` 保存实际 Merlin 版本的 13 个 Python 文件，已逐字节核对一致。本次只适配配置、输入和记录中的路径，并将原有启动脚本改为在 Jun 直接调用相同 benchmark 入口；Merlin 专用 HDFS 启动包装不在 Jun 执行。模型算法、采样参数、原始结构和历史执行状态保持原样。原机器配置与启动文本保存在所属运行的 `_work/migration/`。

原运行保留 124 个完整热点，refresh 运行完成另外 464 个热点，两者无重叠。完整 final 合并两个运行；旧主运行直接续跑会再次生成由 refresh 完成的热点。

本机复现沿用 `config_5mer.yaml` 及其已迁入的新规则 prepared inputs。现有配置与输入准备记录已核对一致。重新生成时，复制人工配置并将 `output_dir`、`final_dir` 指向新的运行目录，再使用共享入口 `method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config <新配置>`；其余条件保持。无需新的复现包装入口。

以下保留迁入时的复算方式，补跑记录现已归入`_work/migration/benchmark_rfd4_5mer_refresh_20261123/`。当前结果读取主目录已有完整缓存：

完整来源记录与缓存位于[runs目录](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/)。主任务与refresh的人工配置继续保存各自原始范围；refresh输入路径指向其归档。重新生成时，将配置中的`output_dir`、`final_dir`改为新的独立目录，再调用共享运行入口。

全部 58,800 个样本的身份、状态、序列、路径、受体拟合、逐残基和原有五残基窗口 RMSD 已核对；数值及严格阈值分类均无不一致，最大绝对差为 1.28e-13 Å。连续 2–5 残基采用整窗口骨架 RMSD，另对每靶点 3 个原始样本独立复核 L1–L5。详情见 `runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/_work/migration/reproduction_validation.json`。

原生配置已在 Jun 成功解析，保持 backbone-CA k=1、latent k=4、seed=42 和每热点 100 个样本。本次未重新进行 GPU 采样。分析实现使用 Jun Git 提交 `1ebbac6262eee493fef7320b0caa47a22f2af28e` 中的现有 exporter；运行环境版本记于 `_work/migration/local_runtime.json`。

## 2026-11-24：统一源码与后续复现入口

Jun 与 Merlin 使用同一共享 pipeline，均在完成原有分析后结束。`run_5mer.sh`（环肽另含 `run_refresh_5mer.sh`）调用共享 pipeline，流程完成生成及原有 `analysis.py` 分析后结束，结果保存在对应运行目录。

`export_final.py`、compact 重算、覆盖曲线绘制及对正式 `final/` 的任何写入，均由用户明确指示后单独执行。本文保留的导出、重算和绘图命令供手动操作参考；生成与续跑入口不自动执行这些步骤。

后续开发与复现统一使用 `method_development/rfdscreening/20261116_bbscreening/benchmark_model/`。本目录维护人工配置、输入清单、说明和启动脚本；`run_5mer.sh` 从自身位置解析项目目录，并转交全部命令行参数。`run_refresh_5mer.sh` 使用同一共享入口及原 refresh 配置。启动脚本默认使用 Jun 的 `/home/junjiechen/miniforge3/envs/chembio/bin/python`；可通过 `BENCHMARK_PYTHON` 显式指定已有解释器。

新建运行按照所选 GPU 中最小的总显存选择 RFD4 初始 batch：每张卡均达到 40 GB（40,000,000,000 字节）时，从配置上限 100 开始；低于此值或查询失败时，沿用按受体长度选择 batch 的策略。既有 OOM 降批继续生效，每热点采样预算和 seed 保持。单卡多任务 packing 仅用于 RFD；RFD4 每卡运行一个生成任务。新策略用于后续任务准备与执行，历史 batch、状态和科学输出保留。

项目内 YAML 路径相对配置文件解析；模型安装、解释器和 checkpoint 路径继续显式配置。已准备的新规则热点输入及其原始记录保持原位。重新生成时，将 `output_dir` 和 `final_dir` 指向新的独立目录，再使用共享入口；当前历史运行保持完整。

迁入时的 Merlin 源码已原样移至 `runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/_work/migration/merlin_benchmark_model/`，保留 13 个 Python 文件。现有 task/group 命令中的源码位置已指向该归档，供历史任务回放；历次 generation attempts 和先前迁移记录继续保存当时的执行事实。上方涉及私有 `benchmark_model/` 的迁入说明记录的是统一前状态。目录移动与引用更新见同目录 `source_unification_20261124.json`。

## 覆盖曲线

从已导出的完整NPZ生成逐残基与整窗口覆盖曲线，沿用四个RMSD阈值、六个采样点和五次随机重采样。该命令写入本实验final下的`rfd4/figures/`（PNG、PDF及4/5列CSV），重采样明细保存在run。指标及图表入口见[final说明](../../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/README.md#覆盖曲线)。

```bash
cd /home/junjiechen/work/AFscreening
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261116_bbscreening/final_analysis/plot_final_coverage.py \
  --input final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1 \
  --work-dir runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/results/figure_analysis/benchmark_rfd4_5mer
```

## RFD与RFD4三条件比较

在21个靶点、516个热点、206个天然界面残基的共同队列上比较`RFD`、`RFD4_bb_ca_tsr_k16`和`RFD4_bb_ca_tsr_k1`，分别使用蓝、金、绿色。k16使用原完整结果，并按热点替换152个已修正热点的结果，其余热点保留，每热点维持100个样本。以上保留当时的三条件比较口径；当前完整k16缓存由公共合并分析生成，公共绘图直接读取单一条件入口。

三条件均以seed42生成每热点100个样本，分析采用seed42–46的五次嵌套无放回配对重采样。L1阈值为1.5 Å，L2–L5整窗口阈值为2.5 Å；15.5×6.5英寸横版图将L1置于左侧，L2–L5在右侧按2×2排列，文字统一为11 pt。队列、覆盖率定义与PNG/PDF/90行六列CSV见[比较结果](../../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k1/README.md#rfd与rfd4三条件比较)。

当前正式三组比较使用公共入口，读取完整合并的条件数据：

```bash
cd /home/junjiechen/work/AFscreening
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261116_bbscreening/final_analysis/plot_benchmark_comparisons.py
```
