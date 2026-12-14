# FragStitch

`FragStitch` 是线性与环状多肽片段拼接方法研发与天然骨架召回基准（`bbscreening_benchmark`）的独立开发仓库。成熟应用与旧全表面扫描（`src/rfdscreening_full_surface/`、`surface/`）保留在同级旧仓 `/home/junjiechen/work/AFscreening`（已对迁出前提交打附注标签 `archive/rfdscreening-pre-fragstitch-cutover-20261214`）。

## 目录结构

```text
FragStitch/
├── AGENTS.md                        协作规则、运行规范与 final/ 收尾要求
├── README.md                        仓库说明、依赖与常用入口
├── INDEX.md                         当前主线、基准与检索导航
├── doc/                             演进决策链、历史结论总表与统一评价口径
├── .gitignore                       整目录忽略 /runs/，保留 final/ 交付物跟踪
├── .gitmodules                      引擎子模块配置（engine）
├── engine/                          核心片段拼接引擎（独立 Git 子模块）
│   └── src/fragment_stitch_v3/
├── benchmark/                       共用评价代码与完整迁入的 bbscreening_benchmark/
│   └── bbscreening_benchmark/
├── experiments/<YYYY-MM>/<E>/       一题一目录（README.md、call.sh、按需 settings.json）
├── tools/<软件>/                     通用软件固定启动脚本、用法说明与自测
├── shared/                          跨实验共享说明与必要资产
├── runs/                            全部运行记录与产物（Git 完全忽略）
│   ├── <YYYY-MM>/<E>/<R>/           新实验运行目录
│   └── bbscreening_benchmark/       历史基准运行整树兼容目录
└── final/                           受 Git 管理的正式成果（可脱离 runs/ 独立阅读）
    ├── bbscreening_benchmark/       迁入的历史基准正式成果
    └── <成果主题>/                   后续获准归档的实验成果
```

## 获取与初始化

```bash
git clone --recursive <FragStitch-repo-url> FragStitch
# 若已克隆父仓，初始化引擎子模块：
git -C FragStitch submodule update --init --recursive
```

本仓初建时不绑定父仓远端；`engine/` 子模块指向既有上游 `git@github.com:jjchen426/fragment_stitch.git`。

## 环境与常用入口

- **Python 环境**：复用本机既有的 `foundry` 环境（`/home/junjiechen/miniforge3/envs/foundry/bin/python`，用于 `engine/` 与 `benchmark/tests/`）、`chembio` 环境（`/home/junjiechen/miniforge3/envs/chembio/bin/python`，用于 `benchmark/bbscreening_benchmark/`），以及 `ligandmpnn` / `alphafold3` 专用环境，不在仓库内保存虚拟环境或机器私有配置。
- **引擎离线单测**：
  ```bash
  PYTHONPATH=engine/src /home/junjiechen/miniforge3/envs/foundry/bin/python -m unittest discover -s engine/tests -p "test_*.py"
  ```
- **拼接共用审计单测**：
  ```bash
  PYTHONPATH=engine/src:benchmark /home/junjiechen/miniforge3/envs/foundry/bin/python -m unittest discover -s benchmark/tests -p "test_*.py"
  ```
- **基准公共单测**：
  ```bash
  /home/junjiechen/miniforge3/envs/chembio/bin/python -m unittest discover -s benchmark/bbscreening_benchmark/scripts/tests -p "test_*.py"
  ```
- **实验检索与日常导航**：见 [INDEX.md](INDEX.md)。
