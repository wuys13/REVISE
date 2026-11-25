# REVISE 2.0 接手与验收

部署工作树的源提交、当前改动和文件 SHA-256 见根目录的 `.deployment-source.json`。本项目负责参考准备、重建及样本交付。下游分析使用独立的 REVISE_Analysis_Agent，交付入口为 `sample.yaml + raw.h5ad + SVC.h5ad`。

## 在 Orca 启动

在 amanda-rak 打开 `/home/orca/projects/revise-2.0`。在该项目的 Orca 终端执行：

```bash
cd /home/orca/projects/revise-2.0
source .venv/bin/activate
"$HOME/.local/bin/claude"
```

### 本地重建入口

```bash
.venv/bin/revise-reconstruct --help
.venv/bin/revise-batch-reconstruct --help
.venv/bin/revise-batch-analyze --help
.venv/bin/python -m pytest -q tests/application/test_ist_ot.py tests/application/test_ot_delivery_config.py tests/batch/test_runner.py
.venv/bin/python -m pytest -q tests/integration/solvers/test_local_refinement_solver_smoke.py tests/integration/solvers/test_tacco_solver_smoke.py
```

单样本命令使用 `revise-reconstruct --config PATH_TO_YAML`。从 `revise/application/templates/` 复制对应模板，按真实观测单位选择 VisiumHD、Xenium 或 Visium，再指定空间数据与参考、标注列和独立输出目录。Xenium 的 cluster 路线可用 `--select-ct`。批量入口为 `revise-batch-reconstruct --config PATH_TO_BATCH_YAML`，批量 YAML 参考根目录 `batch.yaml` 和 `docs/development/batch/protocol.md`。

## 交接数据与启智

- [交接摘要](handoff-summary.json) 和 [Fig. 3 指标定义](metric-definitions.csv) 来自 2026-11-21 21:35（新加坡时间）的交接记录。第一梯队按收据登记 iST 24/25、hST 28/28、sST 63/63。完整逐样本索引、交接 ZIP 和原数据保存在源存储。输入及已生成的 H5AD 在启智对应批次目录，按样本收据查找。
- 启智 Notebook 为 `jyf-h800`。在项目根运行 `tools/revise-qz probe` 查看三个既有作业、iST 状态和三件套文件标记数。重启 VPS 后在 Orca 终端运行 `~/.local/bin/virtualembryo-unlock-qz` 恢复共用的加密配置。8443 通道由当前 Mac 隧道提供。
- 正式运行使用启智项目根 `/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE`。11 月 17 日批次位于 `tier1_runs_20261117`，11 月 20 日 iST 批次位于 `tier1_ist_soft_20261120`。从指定样本的配置和收据确认工作目录、解释器、输入指纹及输出根。新运行使用独立输出路径，真实批次参考与参数沿用该任务授权。
- 三件套文件标记证明路径和文件存在，重建通过以正式收据为准。Fig. 3 指标的定义与产数状态见 [设计记录](fig3_design_20261111.md) 和指标定义表。

## 部署后启智只读验收

2026-11-25 18:22 新加坡时间，[实时查询记录](qz-observed-20261125.json) 显示 `jyf-h800` 正在运行。iST 状态表有 25 条 verified，三件套标记为 iST 25、hST 28、sST 63。早期 iST 作业退出码为 -15，后续控制作业和留出作业均退出 0。此次查询只核对已存在的作业、状态表和文件标记。
