# Plan 02 D1：纯 CPU 按缺口组装试验

本目录独立保存原型、单元测试、受控 8 靶输入索引和检查点一结果。核心源码、FragPDB 原库及历史运行保持只读。

`anchors.py` 将实际重原子接触切为连续锚核，保留原父片段、序列、全重原子、化学键图、立体中心身份、可选两端与原生中间连接段。输入池严格沿用 E0 `neutral_sources` 的全部 20261122 8mer 成员；原始侧链通过已冻结的刚体源姿势进入 E0 受体坐标系。

`fragpdb_bridge.py` 直接调用原生 `donor_views`、`fit_donor_batch`、`probability_model_loader` 和 `score_windows`。全部分区只读，检索索引只存在内存；供体侧链从原库登记的源结构读取。`joint_probability` 评分只覆盖两侧保留端点与净插入位置，1/2/3 aa 各对应 1/2/3 个三肽评分窗口。

`gap_router.py` 按单段、原端重叠、可选端裁切后的 0 aa 直连／1–3 aa 桥接依次路由，支持两至三个有序源片段块。同父多核作为一个原生连接块保留，核心原子的身份和坐标逐原子固定。每个候选同时通过 V3 同口径骨架审计与实际重原子审计。D1 保持核心坐标固定，局部坐标优化关闭。

`config.json` 保存本轮唯一手工配置。每靶采用种子 42、4,000 个二块与 6,000 个三块近邻组提案上限、128 次短桥查询、每次严格端点筛选后的 128 个几何优先供体评分预算及每组最多 8 个结果。所有同序列构象保留到评分阶段。完整库参与几何检索，候选数按此固定计算预算解释；未检索部分明确记入预算延后分母。每靶设 1,200 秒与 10,000 个候选上限。

Tier ④ 导出每个检查过且满足几何条件的锚核组。其条件输入固定最短合法锚核块及块内原生连接段，列出满足总长的正整数缺口分配；直线 C–N 通道及不同块之间必须通过严格受体／重原子无穿透检查。弯曲通道由后续 D2 另行讨论。

| File | Purpose |
| --- | --- |
| `CHECKPOINT1_REPORT.md` | 中文检查点一分析 |
| `checkpoint1_summary.csv/json` | 完整 8 靶分母与每路由贡献 |
| `tier4_gap_requests.jsonl` | D2 条件补全请求与完整锚核原子 |
| `tier4_gap_requests_summary.json` | 缺口分布与机会数 |
| `self_reinsertion_results.json` | 10 个独立真实来源的 30 项阳控 |
| `results/<target>/anchors.jsonl.gz` | 模块一化学抽象与接触记录 |
| `results/<target>/candidates.csv` | 候选与结构相对路径 |
| `results/<target>/backbones.npz` | 双精度骨架与序列代表索引 |
| `results/<target>/bridge_queries.json` | 实际查询、几何短名单及拒绝原因 |

复现使用既有解释器，全程设置 `CUDA_VISIBLE_DEVICES=""`、数值库单线程和 `PYTHONDONTWRITEBYTECODE=1`。先执行 `prepare_inputs.py`，再执行 `python -B -m unittest discover -s tests -v`，最后执行 `run_checkpoint1.py`。所有命令在本目录运行；解释器为 `/home/junjiechen/work/NCpep/test/fragPDB/.venv/bin/python`。

CPU 并行度：建索引最多 16 个进程；靶点计算最多 8 个进程，逐进程数值计算单线程。原供体阳控使用当前库第 0 分区的 27,852 条中央记录，验证适配、固定端点、评分和化学闭合；8 靶组装查询使用完整重建库。阶段结束等待检查点一决策。
