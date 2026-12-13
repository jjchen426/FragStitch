# 环肽RFD4 k16 5mer：seed142独立重复

2026-11-25已完成24靶点、588热点、58,800个样本及运行内几何筛选；52,785个样本通过、6,015个几何失败，无缺失或读取无效样本。生成于13:03结束。下方保留实际启动与中途续跑记录。

在完整新热点环肽数据集上重复生成：24个靶点、588个热点，每热点100个线性5mer，共58,800个样本。seed为142；受体裁剪、热点残基与原子集合、权重和k16推理参数沿用当前比较条件。完整共享输入与PDB清单直接复用，不复制已有生成结果。

配置见[config.yaml](config.yaml)。骨架Cα的TSR k=16、sigma=3，局部潜变量k=4、sigma=12，60步及medium/front_loaded均采用当前固定版本的原生配置。使用8张本地GPU，保留现有按体系长度选择batch及OOM降批逻辑；每个热点仍生成100个样本。

## 运行

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/run_benchmark.py \
  --config /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142/config.yaml

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/junjiechen/miniforge3/envs/chembio/bin/python -u -B \
  /home/junjiechen/work/AFscreening/method_development/rfdscreening/20261116_bbscreening/benchmark_model/geometric_filter.py \
  /home/junjiechen/work/AFscreening/runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142/results/rfd4 \
  --workers 8
```

第二条命令在生成及运行内分析成功结束后执行，筛选结果写入run的`results/analysis_filtered`。2026-11-25已按要求导出[seed142过滤后final](../../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142_filtered/README.md)，包含24靶点结果及100样本覆盖曲线。

[seed142未过滤final](../../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142/README.md)已补齐24靶点、588热点、58,800个可评价骨架的逐靶点RMSD、汇总表及两张覆盖曲线。该目录由`export_final.py --recompute`读取原始结构生成，完整未过滤缓存保存在run的`results/analysis/rfd4/`，复现命令见对应final说明。

[seed42+142合并final](../../../../final/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed42_142_filtered/README.md)直接读取两套已有过滤后缓存，每热点200槽位；合并117,600个样本，其中105,321个通过几何filter。逐残基RMSD<1.5 Å的靶点等权覆盖率为71.271%，5残基窗口RMSD<2.5 Å覆盖率为57.567%。合并目录只保存图、汇总CSV与README，来源结果保持独立；复现命令及五次重采样口径见该结果说明。

[运行目录](../../../../runs/rfdscreening/20261123_rfd4_hyperparams/cyclic_5mer_bb_ca_tsr_k16_seed142/)保存原始生成结构、实际配置、状态和分析。调度及生成日志在`_work/`下。

本地tmux会话：`20261124_rfd4_cyclic_k16_seed142`。启动后先执行生成与运行内分析，成功退出后自动衔接上面的几何筛选命令。

通用热点定义已集中到`benchmark_common.py`；线性1,329个热点与从原PDB重新准备的环肽588个热点均与当前选择一致。本运行的既有588份任务输入已验证采用同一新规则，保留现有输出；调度器完成当前任务后，由同一tmux会话中的`resume_after_hotspot_update`窗口自动续跑。共享输入不覆盖，后续新数据集直接通过通用准备入口生成热点。
