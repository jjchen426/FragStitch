# 线性5肽TSR-k1实验

2026-11-23 内容保留 Merlin 执行历史；本机入口及验证结果见下方“2026-11-24：junjiechen 迁移与复算”。

2026-11-23。原修正热点5mer协议下，67个靶点、1,329个热点，每热点连续100个样本，seed42。受体坐标沿用原主链条件；科学变量为bb_ca.tsr_k从16改为1，latent.tsr_k维持4。

沿用修正热点、受体裁剪、C_HOT、C_SEQ、权重、recycle及分析定义；Merlin初始batch100和既有OOM策略保持。人工配置为config_5mer.yaml，入口run_5mer.sh使用阶段HDFS归档。结果及分析仅保存于独立run目录。2026-11-23 19:09:12 CST通过归档包装器启动，包装器PID 454146，科学控制器PID 454147。19:11已核验8个GPU worker的实际Hydra配置及首批生成结构。


2026-11-23 19:46:55 CST，原控制器在当前执行组及分析全部完成后刷新。16个完整执行组、253个热点的25,300个样本保持原文件及修改时间。新控制器PID 473503，归档包装器PID 468337；本次加载兼容原生skip_existing默认值及Hydra前缀的OOM降批逻辑。原配置、输出目录、k1条件及采样预算保持，8个新执行组已实际生成新结构。验证记录位于运行目录`_work/controller_refresh_verified_20261123.json`。

## 2026-11-24：junjiechen 迁移与复算

完整范围为 67 个靶点、1,329 个新规则热点、132,900 个原始样本。数据直接保存于本实验同名 `runs`、`method_development` 和 `final` 目录。

`benchmark_model/` 保存实际 Merlin 版本的 13 个 Python 文件，已逐字节核对一致。本次只适配配置、输入和记录中的路径，并将原有启动脚本改为在 Jun 直接调用相同 benchmark 入口；Merlin 专用 HDFS 启动包装不在 Jun 执行。模型算法、采样参数、原始结构和历史执行状态保持原样。原机器配置与启动文本保存在所属运行的 `_work/migration/`。

本机复现沿用 `config_5mer.yaml` 及其已迁入的新规则 prepared inputs。现有配置与输入准备记录已核对一致。重新生成时，复制人工配置并将 `output_dir`、`final_dir` 指向新的运行目录，再使用共享入口 `method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py --config <新配置>`；其余条件保持。无需新的复现包装入口。

本机重新分析及导出 final：

```bash
cd /home/junjiechen/work/AFscreening
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261116_bbscreening/benchmark_model/export_final.py \
  --recompute --workers 32 \
  --run runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1 \
  --destination final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1
```

全部 132,900 个样本的身份、状态、序列、路径、受体拟合、逐残基和原有五残基窗口 RMSD 已核对；数值及严格阈值分类均无不一致，最大绝对差为 9.01e-13 Å。连续 2–5 残基采用整窗口骨架 RMSD，另对每靶点 3 个原始样本独立复核 L1–L5。详情见 `runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1/_work/migration/reproduction_validation.json`。

原生配置已在 Jun 成功解析，保持 backbone-CA k=1、latent k=4、seed=42 和每热点 100 个样本。本次未重新进行 GPU 采样。分析实现使用 Jun Git 提交 `1ebbac6262eee493fef7320b0caa47a22f2af28e` 中的现有 exporter；运行环境版本记于 `_work/migration/local_runtime.json`。

## 2026-11-24：统一源码与后续复现入口

Jun 与 Merlin 使用同一共享 pipeline，均在完成原有分析后结束。`run_5mer.sh`调用共享 pipeline，流程完成生成及原有 `analysis.py` 分析后结束，结果保存在对应运行目录。

`export_final.py`、compact 重算、覆盖曲线绘制及对正式 `final/` 的任何写入，均由用户明确指示后单独执行。本文保留的导出、重算和绘图命令供手动操作参考；生成与续跑入口不自动执行这些步骤。

后续开发与复现统一使用 `method_development/rfdscreening/20261116_bbscreening/benchmark_model/`。本目录维护人工配置、输入清单、说明和启动脚本；`run_5mer.sh` 从自身位置解析项目目录，并转交全部命令行参数。启动脚本默认使用 Jun 的 `/home/junjiechen/miniforge3/envs/chembio/bin/python`；可通过 `BENCHMARK_PYTHON` 显式指定已有解释器。

新建运行按照所选 GPU 中最小的总显存选择 RFD4 初始 batch：每张卡均达到 40 GB（40,000,000,000 字节）时，从配置上限 100 开始；低于此值或查询失败时，沿用按受体长度选择 batch 的策略。既有 OOM 降批继续生效，每热点采样预算和 seed 保持。单卡多任务 packing 仅用于 RFD；RFD4 每卡运行一个生成任务。新策略用于后续任务准备与执行，历史 batch、状态和科学输出保留。

项目内 YAML 路径相对配置文件解析；模型安装、解释器和 checkpoint 路径继续显式配置。已准备的新规则热点输入及其原始记录保持原位。重新生成时，将 `output_dir` 和 `final_dir` 指向新的独立目录，再使用共享入口；当前历史运行保持完整。

迁入时的 Merlin 源码已原样移至 `runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1/_work/migration/merlin_benchmark_model/`，保留 13 个 Python 文件。现有 task/group 命令中的源码位置已指向该归档，供历史任务回放；历次 generation attempts 和先前迁移记录继续保存当时的执行事实。上方涉及私有 `benchmark_model/` 的迁入说明记录的是统一前状态。目录移动与引用更新见同目录 `source_unification_20261124.json`。

## 覆盖曲线

从已导出的完整NPZ生成逐残基与整窗口覆盖曲线，沿用四个RMSD阈值、六个采样点和五次随机重采样。该命令写入本实验final下的`rfd4/figures/`（PNG、PDF及4/5列CSV），重采样明细保存在run。指标及图表入口见[final说明](../../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1/README.md#覆盖曲线)。

```bash
cd /home/junjiechen/work/AFscreening
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261116_bbscreening/final_analysis/plot_final_coverage.py \
  --input final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1 \
  --work-dir runs/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1/results/figure_analysis/benchmark_rfd4_5mer
```

## RFD与RFD4三条件比较

在58个靶点、1,114个热点、527个天然界面残基的共同队列上比较`RFD`、`RFD4_bb_ca_tsr_k16`和`RFD4_bb_ca_tsr_k1`，分别使用蓝、金、绿色。k16使用原完整结果，并按热点替换306个已修正热点的结果，其余热点保留，每热点维持100个样本。以上保留当时的三条件比较口径；当前完整k16缓存由公共合并分析生成，公共绘图直接读取单一条件入口。

三条件均以seed42生成每热点100个样本，分析采用seed42–46的五次嵌套无放回配对重采样。L1阈值为1.5 Å，L2–L5整窗口阈值为2.5 Å；15.5×6.5英寸横版图将L1置于左侧，L2–L5在右侧按2×2排列，文字统一为11 pt。队列、覆盖率定义与PNG/PDF/90行六列CSV见[比较结果](../../../../final/rfdscreening/20261123_rfd4_hyperparams/linear_5mer_bb_ca_tsr_k1/README.md#rfd与rfd4三条件比较)。

当前正式三组比较使用公共入口，读取完整合并的条件数据：

```bash
cd /home/junjiechen/work/AFscreening
/home/junjiechen/miniforge3/envs/chembio/bin/python -B \
  method_development/rfdscreening/20261116_bbscreening/final_analysis/plot_benchmark_comparisons.py
```
