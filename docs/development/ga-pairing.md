# CNWTB Global Anchoring 配对评测

入口：`scripts/ga_pairing.py`。这是 GA-only 实验，不产生完整 SVC，也不修改原始 H5AD。采用 `configs/application/Visium.yaml` 的 sST/sr、TACCO、seed 42 和预处理阈值，broad 标签改为 `Level 1`，关闭可选 PM 输入。缺失 broad 标签仅在内存中移除。

## 执行

从新仓库根目录运行，复用历史 REVISE 环境：

```bash
PY=/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE/.venv/bin/python
RUN=results/ga_pairing/20261016_cnwtb_ga
export MPLBACKEND=Agg
"$PY" scripts/ga_pairing.py prepare --out "$RUN"
"$PY" scripts/ga_pairing.py run --out "$RUN"
```

`prepare` 备份两份来源 CSV 至运行目录的 `meta_backup/`，仅修正有物理文件依据的路径、补齐已核实的 ST 组织状态及存在性。来源仍保留在元数据中。候选仅取 CNWTB 映射表中与 ST 同癌种／器官的参考，矩阵保留全部候选列。跨器官、跨肿瘤状态和缺失数据记录为 excluded。

`run` 先执行所有同队列配对，再执行跨队列配对。`--workers` 控制常驻计算进程数（默认 1，本次续跑为 4），每个进程复用依赖导入和 JIT；每对仍重新加载输入并重置 seed，默认数值库线程数为 4。单对错误记录在 `pair_results.csv`；共享环境、保存或进程池错误停止并保留已完成结果。中断后使用相同命令续跑，失败项仅在明确修复后加 `--retry-failed`。代码／配置或输入的路径、大小、mtime 改变时，不复用旧实验；不对每份 H5AD 反复计算完整哈希。

## 输出与重新聚合

- `unit_metrics/<pair_id>.csv.gz`：ST unit 原始 ID、confidence、certainty、margin；完整写入后才登记成功。
- `pair_results.csv`：候选关系、状态、错误、参考规模、有效类别与基因数、分数和排名。
- `st_meta.csv`、`sc_meta.csv`：矩阵顺序、样本身份、原始组织状态和输入标识。
- `summary/{confidence,certainty,margin}.csv`：ST × SC，空缺不填零。
- `report.html`：离线报告，内嵌三个热图、候选排名、患者汇总、覆盖情况和运行配置。
- `run.json`：执行位置、代码版本与代码校验值、解释器、配置、来源和状态。

默认每个 spot 等权取中位数。只重算均值（不触发 GA）：

```bash
"$PY" scripts/ga_pairing.py aggregate --out "$RUN" --method mean --destination results/ga_pairing/20261016_cnwtb_ga_mean
```

更多聚合规则可直接读取逐 unit CSV，原始指标无需重算。`aggregate` 同时核对保存结果的有限值、唯一 ID 和同一 ST 的 unit 一致性。

## 解读

三个指标均衡量类型分配集中程度。GA 的类别轴是细胞类型，不是参考单细胞；当前 unit 是 Visium spot。同一 ST 内降序排名，数值相等使用并列最小排名。分别显示独占第一和并列第一；跨 ST 绝对分数不用于质量榜。

同患者身份通过来源配对表建立 SC/ST 队列对应，跨队列同名 patient 不合并。患者统计先平均一份 ST 的匹配参考，再平均同患者切片，最后患者等权。超过其他参考比例使用严格大于（并列不计胜）；分数差比较匹配参考均值与其他患者参考均值。缺少匹配正例、其他患者参考或仍存在未完成／失败候选的 ST 不进入对应候选范围的成功率分母。两种候选范围分别汇总。

验证范围：新增脚本的三项聚焦测试与既有 confidence 三项测试；一个真实 ST 的两对试运行；最终文件回读与 HTML 浏览器检查。运行完成不等于配对假设或生物学准确性得到验证。

## 4×4 并发续跑

`run --workers 4 --threads 4` 使用 spawn 常驻进程池；每个进程复用导入/JIT，数值库线程限制在启动前生效。每对仍新建 AnnData 并由原 GA 入口重置 seed。`.work/<pair_id>/` 保存独立日志、阶段和工作结果；主进程独占运行锁，检查逐 unit 文件及 ST spot 顺序后更新配对表。同队列阶段全部收尾后才进入跨队列阶段。未登记成功的文件不会被续跑跳过。

串行到并行采用一次性迁移：旧作业当前配对保存后停止，保留原目录，新目录记录 `parent_run`、父版本和 `imported_results.json`，已成功 unit 文件硬链接复用。迁移核对全部输入身份、科学引擎/config 指纹，以及 GA 计算主体、指标、配对规则未改变；不提供任意版本强制复用开关。

普通配对错误登记后继续；共享环境/保存错误、进程池异常停止调度并保留成功结果。`resources.jsonl` 每分钟记录在途进程 CPU ticks、RSS pages、major faults、wchan 和完成数量，供判断吞吐与存储等待。固定并发规模，不自动扩缩容。

本地 `scripts/collect_ga_pairing.py` 接受 `--qz --notebook --job --remote --out --python`，只观察已有作业，不提交科学计算。每五分钟有新增状态才下载增量 unit 文件，校验传输后从完整快照重新聚合，最后替换 HTML。报告保留 Viridis 色阶和快照时间。最终要求远程作业 `exited 0`、运行状态 `complete`，并完成本地文件回读和报告生成。浏览器仍需刷新页面显示新快照。
