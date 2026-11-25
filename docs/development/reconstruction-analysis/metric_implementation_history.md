# tier1_metrics.py 交接说明（2026-11-18）

文件：`scripts/tier1_metrics.py`、`tests/test_tier1_metrics.py`（revise-2.0，HEAD a3449ba，未提交）。
验证：`/opt/miniconda3/envs/revise310/bin/python -m pytest tests/test_tier1_metrics.py`，17 个测试通过（约 90 秒）。只用了合成数据，没有碰真实切片，也没有连远程。

## 用法

```bash
# Raw（--common-with 给出同一切片其他方法的 h5ad，A/B 层用它们共有的基因）
python scripts/tier1_metrics.py compute --sample-id S --modality iST --platform Xenium --method Raw \
  --sample-dir <含 raw.h5ad、SVC.h5ad 的文件夹> --common-with <SVC.h5ad> [其他 baseline.h5ad ...] \
  --reference <参考.h5ad> --reference-label-col <Level1 列> --out metrics_long.csv
# REVISE（sST 必须加 --positions 随机位置表）
python scripts/tier1_metrics.py compute ... --method REVISE --sample-dir <文件夹> [--positions randpos.csv] --out metrics_long.csv
# type-mean 不需要 h5ad，由 Raw 现算；其他 baseline 用 --method 名字 --adata 文件
python scripts/tier1_metrics.py aggregate --long metrics_long.csv [更多.csv] --out scores_by_platform.csv
```

- 远程机器上要把用户的 `pathway_evaluator.py` 原样放到 `scripts/` 旁边（或 `--pathway-evaluator 路径` / 环境变量 `PATHWAY_EVALUATOR`），否则 C6 记 n/a。
- 随机位置表：需要 `x`、`y` 两列和一列细胞 id（`cell_id`/`cell`/`obs_name`/`barcode`/`index`，否则取第一列）；csv/tsv/parquet 都行；缺细胞会报错。
- 读长表请用 `tier1_metrics.read_long`：普通 `pd.read_csv` 会把 status 的 `n/a` 读成缺失值。
- 多个进程不要同时往同一个 csv 追加；每个切片写一个文件，`aggregate --long` 可以收多个文件。
- 用 importlib 按路径加载本脚本时，要先 `sys.modules[name] = module` 再 `exec_module`（dataclass 的要求，测试里是这样写的）。
- 速度（本机，单块 8,100 单元 × 6,000 基因、50 个 Hallmark）：Raw 37 秒，稠密重建 21 秒。超过 10 万单元的样本是 5 块。

## 指标名（长表 metric 列）

计分 16 个：A1_ARI A1_NMI A2_ASW A3_cLISI A4_isolated_labels A5_TMP A5_MER / B1_MISC B2_MIDC B3_CHAOS B4_PAS B5_local_entropy / C1_region_subtypes C2_nhood_enrichment C3_hallmark_programs C4_ligand_receptor。
只报告：A2_ASW_Level2 A5_off_target B6_moran_plain C6_median_delta_moran C6_frac_restored C6_frac_oversmoothing。

## 会出现 n/a 的情况

| 指标 | 原因（note 列原文） |
|---|---|
| C1、C4 | `not implemented yet`（占位） |
| A3、A4 | `scib-metrics not importable`（本机没装，依赖 jax；调用代码按 scib-metrics 源码写好但没跑过） |
| A5 | 没给 marker 表也没给参考；或没有任何类型有 ≥2 个 marker 在共有基因里 |
| B1–B6、C2、C3、C6 | sST 虚拟细胞没给位置表 |
| A2_ASW_Level2、C2 | 没有 Level2：REVISE 自己没有 Level2 列，或其他方法找不到 REVISE 的亚型数。**sST 的交付文件按 delivery.py 不带 revise_Level2，所以 sST 这两项很可能全是 n/a** |
| C3、C6 | 非人样本且没给基因集文件；没有基因集有 ≥5 个基因在场 |
| C6 | 方法是 Raw；找不到 pathway_evaluator.py |
| 全部 | 方法和 Raw 都没有 Level1 标签（TESLA、iStar 这类无标签方法暂不支持） |

## 和规范/任务不一致或自行决定的地方

1. **AUCell 默认用脚本内置的排序版，不是 `score_gene_set_aucell`**。原因（已实测）：OmicVerse 版的截断比例取"检出基因占比的 1% 分位数"，随矩阵变化；矩阵没有零（type-mean、稠密重建）时截断等于全部基因，ctxcore 直接 AssertionError；速度约每 3,000 单元每条通路 2 秒。内置版对所有方法用同一截断（前 5% 基因，只计表达 >0 的基因）。`--aucell omicverse` 可切回，失败时 C3/C6 记 n/a 并写原因。
2. `compute_leiden_sweep` 没有复用：它内部会重新过滤、归一化、选 HVG，和"共有基因 + 前 50 PC"的口径冲突。另写了二分法 Leiden。
3. sST 重建的"已归一化"：代码里是 normalize_total 后做 parent 校正、没有 log1p，所以脚本对它只做 log1p（`--scale` 可改）。iST 的 SVC 是"参考 X 原样"，如果参考本身已经取过 log，必须手动加 `--scale lognorm`，脚本判断不出来。
4. 大样本分块用于全部指标（规范只说成对距离类）；块中心由 Raw 坐标的 k-means 决定，每块取最近的 8,000 个单元；只有一种 Level1 的块，A1–A4 在该块记 n/a，note 里写"mean of k/5"。
5. 第 7 节：层得分 = 该方法能算的计分指标的平均（如果严格"只用所有方法都能算的指标"，有 TESLA/iStar 时 A 层会整层消失）；C 层全部做 min-max；ASW 直接用原值（范围 −1 到 1）；"相对最佳 baseline 的提升"没算；默认按 modality（iST/hST/sST）分组，`--group-by platform` 可改；只有一个取值的 min-max 指标记为空。
6. C3 的显著性规范没写怎么算：现在是在每个 Level1 内打乱得分 999 次、单侧、BH 校正。type-mean 因此恒为 0。
7. Raw 和 baseline 的亚型：每个 Level1 内 Leiden，簇数取 REVISE 在同一批单元里的 Level2 数（来自 `--revise-h5ad` 或 raw.h5ad 的 revise_Level2）。只有 `--method REVISE` 或显式 `--subtype-col` 才用自带亚型。
8. C6：README 的闸门（contrast < 0.05 → Moran 置 0）在包装函数里补上了，用户文件没改。iST/hST 按共有 obs_names 配对；sST 两边各用自己的图，note 写 `unpaired`。**注意阈值是按 0–3 的得分范围定的，AUCell 得分范围很小：合成的稠密重建里 50 条通路有 35 条被闸门归零**，真实数据上需要看一下是否要换阈值或换打分。
9. A5 的一个偏差：在 log 空间里，稀疏的 Raw 比"同样均值但去噪"的矩阵 TMP/MER 更高（合成例子 0.60 对 0.41），因为零不贡献 off-target。按规范实现了，但会对重建不利。
10. scib 的 `isolated_labels` 在只有一个批次时，把所有 Level1 都当作 isolated，等于各类型轮廓系数的宏平均，并不专门针对稀有类型。
11. Raw 默认在全部有标签的单元上算；`--units-from SVC.h5ad` 可以限制到重建保留的单元。
12. 参考 marker：每类最多抽 2,000 个细胞做 Wilcoxon，取得分为正的前 10 个。
13. 空间邻居图：6 近邻、对称化的 0/1 图（自建，不依赖 squidpy）；PAS 用 10 近邻。B5 用不归一化的香农熵（nats）。
14. 额外加了只报告的 `B6_moran_plain`（全图 Moran's I 的基因中位数），测试 (b) 用它；Geary's C 没写。

## AUCell：内置版、OmicVerse 版和论文做法的核对（2026-11-18 补充，尚未改代码）

论文怎么算的（已查原文和 notebook）：
- Methods（`REVISE_NBT/Latex/NBT/main_0615.tex` 第 627 行）：AUCell，OmicVerse 实现，MSigDB Hallmark。notebook 实际读的是 `h.all.v2025.1.Hs.symbols.gmt`，正文写的是 "Hallmark 2020"。
- Fig. 5g/h 的 EMT：`ov.single.geneset_aucell(adata, geneset_name, geneset=valid_genes)`，默认 `AUC_threshold=0.01`、`seed=42`（`REVISE/reproduce/original/sp_SVC_case.ipynb` cell 20；整理版 `REVISE/reproduce/case/spatial_metric.py:466` 的 `plot_pathway`；revise-2.0 `reproduce/case/VisiumHD_sp_SVC.ipynb` cell 31–32 改用 `score_gene_set_aucell`，是同一个函数的包装）。打分对象是重建结果（原版是成纤维细胞子集 94,431 个单元，整理版是随机抽 30,000 个）；保留下来的 notebook 里没有找到给 Raw HD 打分的那一格。
- Fig. 6m 的 TLS、Fig. 7 的 hypoxia：不是 AUCell，是 `sc.tl.score_genes`（`plot_signature` 默认值；`score_method="AUC"` 那行被下一行覆盖）。
- revise-2.0 的 `reproduce/case/Visium_sc_SVC_P2CRC.ipynb`（sST）已经自己写了两个版本：空间图用 Raw 和重建共用一个 K（两边"检出基因数 1% 分位数"的较小值）；散点图用和 OmicVerse 等价的公式。

逻辑差别：
- 截断：OmicVerse 取本矩阵"每个单元检出基因数"的 1% 分位数再减 1（随矩阵变）；内置版取本矩阵基因数的 5%（固定比例）。
- 并列：OmicVerse 先按种子把基因列打乱一次，所有单元共用同一个并列顺序，零值也参与排序；内置版每个单元各自加随机微扰，表达为 0 的基因不计分。
- 归一化：OmicVerse 除以 (K+1)×基因集基因数，达不到 1；内置版除以可达到的最大值。只影响得分量纲（C6 的 contrast 阈值），不影响 Moran's I 和 C3。
- 矩阵没有零时 OmicVerse 版报错。

真实数据核对（`REVISE_0812/compare_backup/imputation_benchmark/{Raw,REVISE,Tangram}_part1.h5ad`，Xenium，13,226 个细胞 × 363 基因，25 条 Hallmark 可打分；脚本 `/private/tmp/claude-501/-Users-jiaoyifeng-PycharmProjects-revise-2-0/c1a96057-6d73-4eca-bdf8-a70aca4ae644/scratchpad/aucell_compare.py`）：
- OmicVerse 的截断：Raw 前 26 个基因，REVISE 前 111 个，Tangram（全部非零）直接报错；内置版三者都是前 19 个。
- 同一矩阵上两种打分的逐细胞 Spearman：Raw 中位数 0.91；REVISE 中位数 0.75，最低 −0.20。
- ΔMoran（重建 − Raw）中位数：OmicVerse 各用各的截断 0.170；内置 5% 0.057；两边共用 K=27 0.071。逐通路的 ΔMoran 在两种打分之间 Spearman 只有 0.12，符号一致 64%。
- C3（25 条里显著的条数）：Raw 三种都是 24；REVISE 为 25（OmicVerse）、21（内置）、20（共用 K）。
- Raw 的 Moran's I 中位数约 0.5，不是 README 假设的约 0，所以"恢复"规则（Δ > 0.6）在这份数据上没有一条通路满足。

## 更新（2026-11-18）：AUCell 默认已改为 OmicVerse（用户决定"先用 OmicVerse 默认的"）

上文"自行决定的地方"第 1 条作废。现在：
- `aucell_scores` / `compute_slice_metrics` / `--aucell` 默认都是 `omicverse`：调用 `ov.single.pathway_aucell`，参数 `AUC_threshold=0.01`、`seed=42`（OmicVerse 默认，和论文 Fig. 5g/h 一致）。它对每个矩阵只排序一次、所有基因集共用，测试里已核对和 `score_gene_set_aucell` 逐条通路的结果完全相同。8,000 单元 × 18,000 基因 × 50 条 Hallmark 约 9 秒。
- 矩阵在 1% 分位上"所有基因都检出"（没有零，例如 type-mean、Tangram 这类稠密输出）时，OmicVerse 默认截断等于全部基因，无法计算：C3、C6 记 n/a，note 写 "matrix without zeros"。没有自动换成别的打分。
- 内置版仍可用 `--aucell rank`。OmicVerse 不能导入时自动用内置版，并在 note 里写 `AUCell=rank (OmicVerse not importable)`。
- 内存：OmicVerse 把整块矩阵转成稠密再排序。不分块的样本最多 10 万单元，乘以 1.8 万基因约 7 GB（float32），远程需要留意。
- 已知后果：Raw 和重建各用各的截断（Xenium 例子里 Raw 前 26 个基因、REVISE 前 111 个），C6 的 ΔMoran 会因此偏高（同一例子 0.170，共用截断时 0.071）。
