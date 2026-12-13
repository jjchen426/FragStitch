# RFD4 k=4 cyclic 实验

本实验以已完成的 k=8 为逐组对照，仅将原生模型参数 bb_ca.tsr_k 改为4。
保持热点和输入顺序、分组、每组实际成功batch、seed42、每热点100样本、5mer、权重和其他模型及分析参数。
本轮固定实际batch；OOM记录为失败，其他组继续运行，控制器完成收尾并归档，避免自动降批引入第二个变量。

使用 run_prepared.py --config config_5mer.yaml，由共享 scripts/merlin_archive.py run 包装启动。
该入口调用原有scheduler和analysis；跳过会重建分组及初始batch的准备步骤。
运行到analysis；正式final导出仍由用户单独控制。
settings.yaml、原生有效配置及 _work/control_execution.json 保存复现记录。
归档在worker独立执行，覆盖启动、阶段/靶点转换、每小时及终态，并验证HDFS上传。
