# RFD4 TSR k=8：cyclic

Jun 本次迁入范围的原始文件已完成传输和核验。全部 24 个靶点、588 个热点可用，本机记录为 complete。

24 个靶点、588 个热点已全部完成。每热点 100 个样本，seed=42，5mer，bb_ca.tsr_k=8，latent.tsr_k=4。

源快照时间：2026-11-24T16:10:39.743656+08:00。原始结构及已有分析保存在同名 runs 目录，本次不执行生成、重算或 final 导出。

人工配置为 config_5mer.yaml，项目内路径相对该配置解析。输入复用已迁入的新规则共享输入及其原始 PDB 清单。run_5mer.sh 使用 Jun 当前共享 pipeline；原 Merlin 源码与命令另保留在本运行 _work/migration/ 中，用于历史追溯。历史源码不会覆盖项目共享源码。

完整原始配置、状态、执行记录、分析与源码保存在 _work/migration/merlin_original；本机操作路径经过适配，Merlin 历史日志与生成尝试保持原文。本机没有活动控制器或 GPU 任务。直接运行启动脚本属于执行任务，本次迁入不启动它。

逐项迁移校验见本运行 _work/migration/metadata_integration.json；原始文件传输核验由迁移控制器另行记录。最终结果与绘图按用户后续指示单独执行。
