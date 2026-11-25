# Fig. 3 BioFidelity 指标梳理

整理日期：2026-11-11。依据：论文正文 `REVISE_NBT/Latex/NBT/main_0615.tex` 与 Figure 1–7、`Supplementary_material_0615.docx`（Fig. S1–S24、Table S1–S15）、飞书《REVISE — Complete Figure 1–6 Storyline and Research Plan》、SOHIB（指标文档、SOHIB-Corpus、论文 Fig. 1–6），以及 revise-2.0 与旧仓库代码。本文只做梳理，没有运行任何计算；表中所有"已有代码"均已用 `ls` 核实存在。

## 1. 结论

- **Fig. 3 回答的问题**：准确的重建能否转化为更可靠的生物学信息。与 Fig. 2（Sim2Real，有真值，PCC/SSIM/MSE）分工：Fig. 3 只用真实数据，没有表达真值，用三层指标评价重建后的 SVC。
- **三层 + 汇总**：A Cellular Fidelity（细胞类型和亚型能否分清）、B Spatial Fidelity（空间结构是否连续、不串扰）、C Biological Utility（下游分析能否检出更多、更特异的生物学信号），D 按平台汇总成数值得分。
- **三个平台分开比较**：iST、hST、sST 的 baseline 各不相同，所以每个平台单独一张得分表；跨平台只比较"REVISE 相对 Raw 的提升"。
- **对比组**：每个平台都包含 Raw、该平台的外部 baseline、type-mean 对照（旧论文的 ST/SC cell-type mean）和 REVISE。全量 atlas 样本都跑 baseline；某个 baseline 的输入条件不满足时记 n/a 并写明原因。
- **当前状态**：atlas 还没有正式重建（只有 P1CRC_HD、P2CRC_Xenium、P2CRC_Visium 的约 1% mini ROI 做过工程验证）；Fig. 3 需要的指标约一半已在 revise-2.0 实现，其余需要从旧仓库移植或新写，见第 10 节。

## 2. 通用口径

| 项目 | 口径 |
|---|---|
| 评价单位 | 每个样本算一个值；样本是箱线图中的一个点 |
| 细胞类型标签 | 统一用 Level1（Raw 的 `Level1` / 交付文件的 `revise_Level1`）。注：该标签由 REVISE/TACCO 注释产生 |
| 亚型标签 | REVISE 用自身的 Level2 / `SVC_cluster`。Raw 和 baseline 在每个 Level1 内做 Leiden 亚聚类，亚型数与 REVISE 相同，这样亚型级指标对所有方法都可算 |
| 表达预处理 | 所有方法统一 `normalize_total` + `log1p`；sST 的 SVC 已归一化并做 parent 校正，不再重复归一化 |
| 基因集 | A、B 层默认用该平台所有方法共有的基因（iST：panel 基因；hST/sST：Raw 的 2,000 个 HVG 与各方法输出的交集）。C 层用各方法自己的全部输出基因，因为基因覆盖的扩展正是要体现的收益 |
| 嵌入 | 需要嵌入的指标（ARI/NMI、ASW、cLISI、Isolated labels）用各方法表达矩阵的前 50 个 PC；ResolVI 直接用其潜变量 |
| sST 的 Raw | 在 spot 上照算，每个 spot 取主导 Level1；参与计算的单位数与 SVC 细胞数不同，在表中注明 |
| 大样本 | 超过 10 万单元的样本，成对距离类计算按 SOHIB 的做法取空间连续子块（5 块，每块 5,000–10,000 个单元）后平均 |

## 3. 数据

### 3.1 按平台

| 平台 | 数据 | 规模 | 位置 | 状态 | 参考 scRNA |
|---|---|---|---|---|---|
| iST | P2CRC Xenium | 340,837 细胞，422 基因 | qz `…/jiaoyifeng/REVISE/raw_data/Real_application/P2CRC_Xenium.h5ad`（本地 `REVISE_0812/raw_data/Real_application/` 同文件） | 可用，带 Level1 | `adata_sc_all_reanno.h5ad`（P1–P5，Level1/Level2） |
| iST | P1CRC、P5CRC Xenium | 307,762 / 275,998 细胞，422 基因 | 同上目录 | 可用，带 Level1 | 同上 |
| iST | CosMx 人肺（SOHIB Task 12/13） | 296,146 / 227,110 细胞 | Hugging Face `han-shu/SOHIB-Corpus`，需申请访问 | 待核实 panel 大小。按 SOHIB Fig. 1d 的特征数（约 10³）推断为 NanoString NSCLC FFPE 960-plex，属实则与 Xenium 同属 panel 受限的 iST；若为 6K panel 则单列说明。带作者细胞类型标签 | 需另配肺癌参考 |
| iST | atlas iST | 待定 | 无清单。候选：合作者目录 `wuyushuai/…/01_tidy_data/01_spatial/` 下的 public10x Xenium 卡片（乳腺 rep1、GBM、结肠 P1/P5、CRC add-on） | 未登记、未核实 | atlas 参考目录 |
| hST | P1CRC Visium HD | 507,684 个 8 µm bin，18,085 基因 | qz `…/jiaoyifeng/REVISE/raw_data/Real_application/P1CRC_HD.h5ad` | 可用，带 Level1 | `adata_sc_all_reanno.h5ad` |
| hST | P2CRC Visium HD（10x 发布名 `Visium_HD_Human_Colon_Cancer`） | — | qz `…/public/duyixuan/syt/downstream/Spatial_domain/Visium_HD_CRC/`（binned outputs、H&E、10x 的 `2/8/16um_squares_annotation.csv`） | 需转成 h5ad 并打 Level1 | 同上 |
| hST | P5CRC、P3NAT、P5NAT Visium HD | — | 合作者冷盘 `/mnt/nfs_data/wys/01_data/01_spatial/public_sources/10x/human/colon/Visium_HD_Human_Colon_{Cancer_P5,Normal_P3,Normal_P5}/local_20261016`（qz 未挂载） | 需拷贝到 qz 后准备 | 同上（P3NAT/P5NAT 已有按病人拆分的参考） |
| hST | atlas hST | 待定 | 无清单 | 未登记 | atlas 参考目录 |
| sST | atlas Visium | 39 张，97,988 spot；LUNG 31、BRCA 4、KIRC 2、LGG 2；24 张 tumor_delivery、15 张 evaluation_control | 清单 `results/ga_pairing/20261110_master_chain/master_source/st_meta.csv`；数据在 qz `…/REVISE/raw_data/Real_application/cnwtb-record/spatial-cnwtb-record/h5ad/{LUNG_VX,LUNG_Visium,BC,RCC,Glioma}` | 参考选择已完成（同病人命中 16/19），未重建 | `delivered_reference_h5ad_meta.csv`（2,297 个样本，约 1,430 万细胞） |
| sST | P2CRC Visium（GSE280313 / GSM8594561） | — | qz `…/REVISE/raw_data/Real_application/cnwtb-record/spatial-cnwtb-record/h5ad/CRC/0035__GSE280313__GSM8594561_P2CRC.h5ad` | mini 已验证 | `adata_sc_all_reanno.h5ad` |
| sST（补充） | DLPFC Visium（SOHIB Task 1–3） | 3 个任务，各 4 张切片 | Hugging Face `han-shu/SOHIB-Corpus` | 人工分层标注，作空间域恢复的阳性对照，放 Supplementary | 需另配 DLPFC snRNA 参考 |

### 3.2 同一病人跨平台

P1CRC、P2CRC、P5CRC 同时有 Xenium 和 Visium HD，P2CRC 还有 Visium。Fig. 3 用它们展示"同一组织在三个平台上的提升方向一致"；跨平台差异本身属于 Fig. 4，不在这里展开。

## 4. 重建配置

| 平台 | 路由（`revise/batch/runner.py:25-27`） | 配置模板 | 关键参数 | 入口 | 交付 |
|---|---|---|---|---|---|
| iST | sc-SVC，`cluster` 模式 | `revise/application/templates/Xenium.yaml` | TACCO；Level1 做全局锚定，Level2 做局部细化；`ist_mapping`（`random`/`mean`/`within_cluster`/`outside_cluster`）；根目录 `batch.yaml` 用 `within_cluster`、`alpha 0.2`、分辨率 0.6/0.7/0.8、排除 Tumor 与 Intestinal Epithelial | 单样本 `reconstruct.py --config`；批量 `batch_reconstruct.py`（`modality: iST`） | `raw.h5ad`、`SVC.h5ad`（`revise_Level1/2`、`SVC_cluster`、`Confidence`）、`sample.yaml` |
| hST | sp-SVC | `revise/application/templates/VisiumHD.yaml` | POT；`strength 0.2`；spatial 最少 30 细胞，reference 最少 50 细胞 | 同上（`modality: hST`） | 同上 |
| sST | sc-SVC，`sr` 模式 | `configs/application/Visium.yaml` | TACCO；`sr_cell_count_method: cyto_linear_v1`；可选 `pm_on_cell` 形态学先验；`strength 0.0`；图 pca、alpha 0.2、各 10 近邻 | 同上（`modality: sST`） | 同上；SVC 的 X 已归一化并做 parent 校正（`uns.sst_parent_gene_correction`） |

注意：`revise/batch/catalog_dispatcher.py` 里的 `CatalogBatchDispatcher` 不在执行路径上，且它的路由键 `HST` 和 `sc-SVC-sr` 与 runner 不一致（runner 用 `hST`，sST 用 `sc-SVC` 加 `mode: sr`），atlas 批量运行前需要修正。

## 5. 指标总表

列说明：**方向** ↑ 越大越好、↓ 越小越好；**sST 的 Raw** 指在 Raw spot 上能否算；**计分** 指是否计入第 7 节的层得分；**代码状态** 已有 = revise-2.0 已实现，移植 = 只在旧仓库，新写 = 尚无实现。

### 5.1 A Cellular Fidelity：细胞类型和亚型能否分清

| 编号 | 指标 | 定义与口径 | 方向 | iST | hST | sST 的 Raw | 计分 | 代码与状态 | 旧出处 | 推荐展示 |
|---|---|---|---|---|---|---|---|---|---|---|
| A1 | ARI、NMI | 对每个方法的 PCA 分别做 K-means、GMM（tied 协方差）、Leiden（二分法找分辨率），聚类数都等于 Level1 类型数，取 ARI+NMI 最高的一种，与 Level1 比较（SOHIB 口径） | ↑ | ✓ | ✓ | ✓（spot 主导 Level1） | ✓ | `compute_leiden_sweep`（`revise/analysis/basic/unsupervised.py:13`）需改造；K-means/GMM 新写 | Fig. 5d、S12B、Table S8；S10 / Table S9 | 主图得分表；Supplementary 每个指标的箱线图 |
| A2 | ASW | 嵌入中 Level1 的轮廓宽度；另报 Level2 一级 | ↑ | ✓ | ✓ | ✓ | Level1 计分，Level2 只报告 | `compute_asw`（`biological_metrics.py:390`）已有 | S10 / Table S9 | 同上 |
| A3 | cLISI | 嵌入中 90 近邻的 Level1 标签纯度（scib-metrics `clisi_knn`） | ↑ | ✓ | ✓ | ✓ | ✓ | 新写（调用 scib-metrics） | SOHIB | 同上 |
| A4 | Isolated labels | 稀有 Level1 类型与其他类型的分离度（scib-metrics `isolated_labels`） | ↑ | ✓ | ✓ | ✓ | ✓ | 新写（调用 scib-metrics） | SOHIB | 同上 |
| A5 | TMP、MER | 每个 Level1 类型：on-target marker 表达占 on+off 的比例（TMP），on/off 平均表达比（MER），类型间宏平均；另报 off-target contamination | ↑ | ✓ | ✓ | ✓ | ✓（MER 取 log 后归一化） | `compute_tmp_mer`、`summarize_tmp_mer`（`biological_metrics.py:217/316`）已有；marker 表 `REVISE/cell_type_marker/1.yaml` 需移植并扩展到 atlas 癌种 | S10 / Table S9（HD）；S17 / Table S13（Xenium）；Table S12 | 主图得分表；Supplementary 按细胞类型的条形图 |
| A6 | 亚型分辨：亚型间 DEG 数 | 每个 Level1 内，亚型两两比较的显著 DEG 数（log2FC > 1，校正 P < 0.05），同时报告占检验基因数的比例 | ↑ | ✓ | ✓ | ✓（spot 亚聚类，意义较弱，注明） | 只报告 | `get_degs`（`revise/analysis/basic/differential_expression.py:8`）已有 | Fig. 6e（18.6×）、Table S10/S11 | Supplementary |
| A7 | Marker 点图、雷达图 | 定性展示 | — | 示例 | 示例 | 示例 | 否 | scanpy | Fig. 5f；Fig. 6d,f,g；S15/S16 | 主图示例行 e 或 Supplementary |

### 5.2 B Spatial Fidelity：空间结构是否连续、不串扰

| 编号 | 指标 | 定义与口径 | 方向 | iST | hST | sST 的 Raw | 计分 | 代码与状态 | 旧出处 | 推荐展示 |
|---|---|---|---|---|---|---|---|---|---|---|
| B1 | MISC | 只保留同 Level1 的空间邻居对，计算基因的 Moran's I，基因取中位数 | ↑ | ✓ | ✓ | ✓ | ✓ | `compute_conditional_moran_i`、`summarize_conditional_moran_i`（`biological_metrics.py:147/204`）已有 | Fig. 4f、Methods | 主图得分表；Supplementary MISC–MIDC 散点 |
| B2 | MIDC | 只保留不同 Level1 的空间邻居对，计算 Moran's I；高值说明跨类型串扰 | ↓ | ✓ | ✓ | ✓ | ✓ | 同上 | Fig. 4f | 同上 |
| B3 | CHAOS | A1 选中的聚类，每个单元到同簇最近单元的距离（坐标各轴标准化）之和除以单元数 | ↓ | ✓ | ✓ | ✓ | ✓ | 新写（按 SOHIB 定义） | SOHIB | 主图得分表 |
| B4 | PAS | A1 选中的聚类，10 个空间近邻中超过 5 个属于其他簇的单元比例 | ↓ | ✓ | ✓ | ✓ | ✓ | 新写（按 SOHIB 定义） | SOHIB | 主图得分表 |
| B5 | 局部聚类熵 | A1 选中的聚类在空间邻域内的标签熵（不用 Level1，因为 Level1 对 Raw 和 SVC 相同） | ↓ | ✓ | ✓ | ✓ | ✓ | `compute_local_label_entropy`（`biological_metrics.py:347`）已有 | 新 | 主图得分表 |
| B6 | Moran's I、Geary's C（按细胞类型） | 每个 Level1 类型内基因的 Moran's I 与 Geary's C | Moran ↑、Geary ↓ | ✓ | ✓ | ✓ | **只报告**（平滑会抬高，旧 S10 已提示） | Moran：`compute_groupwise_spatial_autocorrelation`（`revise/analysis/basic/spatial_autocorrelation.py:9`）已有；Geary's C 新写 | Fig. 5e、S13 | Supplementary 热图 |
| B7 | 空间域稳健性 | 7 种空间聚类算法（Leiden、Louvain、STAGATE、SpaGCN、SpaceFlow、stLearn、DeepST）结果之间的 AMI、NMI、VI | ↑（VI 取反） | ✓ | 可选 | 可选 | 只报告 | `REVISE/review/2/sc_spatial_clustering_robustness_experiment/run_domain_robustness.py` 需移植 | S19 / Table S14 | Supplementary 雷达图 |
| B8 | 空间图样 | 代表基因的空间图 | — | 示例 | 示例 | 示例 | 否 | 绘图 | Fig. 3c、4e、5i；S6、S9 | 主图示例行 e |

### 5.3 C Biological Utility：下游分析能否检出更多、更特异的生物学信号

| 编号 | 指标 | 定义与口径 | 方向 | iST | hST | sST 的 Raw | 计分 | 代码与状态 | 旧出处 | 推荐展示 |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 | 区域特异亚型 | 先按 Level1 定义区域：每个单元半径内 Tumor 比例 > 0.5 为肿瘤区，< 0.1 为正常区，其余为交界区（各方法共用同一区域划分）；统计在某一区域显著富集（置换检验，FDR < 0.05）的亚型比例 | ↑ | ✓ | ✓ | ✓（spot 亚聚类，注明） | ✓ | 新写 | Fig. 6b–d,h,i（T_3、TAM_3 位于交界区） | 主图得分表；示例行 e |
| C2 | 邻域富集 | 亚型之间的 squidpy `nhood_enrichment`（1,000 次置换），统计显著（\|z\| > 2）的亚型对比例；在 Level1 上算对 Raw 和 SVC 没有区别，所以只在亚型上算 | ↑ | ✓ | ✓ | ✓ | ✓ | `REVISE/results_unified/Fibroblast_spatial/run_nhood_region.py` 需移植 | Fig. 6j、S21D | 主图得分表；Supplementary 热图 |
| C3 | 功能程序 | 50 个 Hallmark 程序的 AUCell 得分，在同 Level1 邻居对上的 Moran's I 显著（FDR < 0.05）的程序数；只用同类型邻居，避免平滑抬高 | ↑ | ✓ | ✓ | ✓ | ✓ | `score_gene_set_aucell`（`revise/analysis/advanced/aucell.py:23`）已有，GMT `reproduce/case/pathway/h.all.v2025.1.Hs.symbols.gmt`；计数逻辑新写 | Fig. 5g,h；Fig. 6m；Fig. 7c | 主图得分表；示例行 e（程序空间图） |
| C4 | 配体–受体 | 空间相邻的 Level1 / 亚型对之间显著的 CellPhoneDB 配体–受体对数；以打乱邻接关系为对照 | ↑ | ✓ | ✓ | ✓ | ✓ | `run_cellphonedb_v5`（`revise/analysis/advanced/cell_communication.py:80`）已有，数据库 `reproduce/case/CCI/cellphonedb.zip` | Fig. 6n | 主图得分表 |
| C5 | DEG 与通路敏感度 | 亚型对之间 DEG 数及其显著富集的通路数（Hallmark、GO BP） | ↑ | ✓ | ✓ | ✓ | 只报告 | `get_degs`、`get_enrichment_local`（`revise/analysis/advanced/enrichment.py:60`）已有 | Fig. 6e、S18、Fig. 7c | Supplementary 网络图 |

### 5.4 sST 与 Raw 的可比性汇总

- 在 Raw spot 上照算、与 SVC 直接比较数值：A1–A5、B1–B6、C2–C4。差别只是参与计算的单位数（spot 数 vs 细胞数），在图注中写明。
- 意义较弱、只报告：A6、C1、C5 在 Raw 上依赖 spot 亚聚类。
- TESLA、iStar 没有细胞类型：需要 Level1 的指标（A1–A5、B1、B2、C1–C4）对它们记 n/a；无需标签的指标照算（B3–B5 用它们自己的聚类、B6、C3 的普通 Moran's I 版本）。
- 一致性检查（不计分，不作卖点）：SVC 回聚合到 spot 后与 Raw 的一致性（REVISE 有 parent 校正，数值会高）；每个 spot 的细胞组成与独立反卷积（RCTD）的 Jensen–Shannon 距离。

## 6. Baseline

| 平台 | 方法 | 类别 | 输入要求 | 输出 | 能算的指标 | 代码位置 | 备注 |
|---|---|---|---|---|---|---|---|
| 全部 | Raw | 未校正 | — | 原始单元 | 全部 | — | iST 为细胞，hST 为 8 µm bin，sST 为 spot |
| 全部 | type-mean（ST / SC cell-type mean） | 简单对照 | Level1；SC 版需参考 | 每个单元替换为其类型均值 | 全部；A 层会偏高（类型内无差异），作为参照线解读 | `make_cell_type_mean_baseline`（`biological_metrics.py:458`）；sST 另有 `SSTBaseline.cluster_means`（`revise/batch/inputs.py`） | 用来回答"REVISE 是否只是照搬参考" |
| iST | Tangram | 深度学习映射 | scRNA 参考；建议 GPU | 每个细胞的全参考基因表达 | 全部 | `REVISE_0812/baselines/tangram/reconstruct.py` | 大样本需分块 |
| iST | moscot | OT 映射 | scRNA 参考；JAX/GPU，内存大 | 同上 | 全部 | `REVISE_0812/baselines/moscot/reconstruct.py` | 30 万细胞级需分块 |
| iST | uniPort | VAE + 非平衡 OT | scRNA 参考；GPU | 同上 | 全部 | `REVISE_0812/baselines/uniport/reconstruct.py` | — |
| iST | gimVI | 生成模型 | — | — | — | `REVISE_0812/baselines/gimvi/reconstruct.py` | 排除：Xenium 实数据内存不足，与旧 S13 一致 |
| hST | kNN 平滑 | 空间平滑 | 坐标 | 平滑后表达 | 全部 | `REVISE/scripts/plot_ari_nmi_from_adata.py:137/156` 需移植 | k = 5（脚本默认 30，按论文改为 5） |
| hST | Gaussian 平滑 | 空间平滑 | 坐标 | 平滑后表达 | 全部 | `REVISE/scripts/plot_ari_nmi_from_adata.py:174/219` 需移植 | σ = 2 个 bin，截断 3σ |
| hST | ResolVI | 误分配校正（潜变量） | 分割后的细胞；scvi-tools | 潜变量，无基因级输出 | 只有嵌入类：A1–A4、B3–B5 | `REVISE_0812/baselines/resolvi/reconstruct.py` | 与旧 S10 一致 |
| hST | SPLIT | 误分配校正 | RCTD + scRNA 参考（R） | 纯化后表达 | 全部 | `REVISE_0812/baselines/split/reconstruct.py` + `run_split.R` | — |
| hST | Proseg | 重新分割 | 转录本坐标（HD 用 2 µm bin） | 重新分割的细胞 | 全部（单位为其自身的细胞） | `REVISE_0812/baselines/proseg/reconstruct.py` | 需要 2 µm 级数据 |
| sST | TESLA | 组织学超分辨率 | 全分辨率 H&E | 超像素基因图，无细胞类型 | 无需标签的指标 | `REVISE_0812/baselines/tesla/reconstruct.py` | 只有低分辨率 H&E 的 atlas 样本记 n/a |
| sST | iStar | 组织学超分辨率 | 全分辨率 H&E（约 0.5 µm/px）；GPU | 8–16 µm 超像素基因图，无细胞类型 | 无需标签的指标 | `REVISE_0812/baselines/istar/reconstruct.py` | 同上 |
| sST | Spotiphy | 反卷积 + 核分割 | H&E + scRNA 参考 | 单细胞表达与细胞类型 | 全部 | `REVISE/REVISE_SR_baseline_CR/run_spotiphy/run_spotiphy.py` | 同上 |

## 7. 汇总计分（用数值，不用排名）

1. **统一方向**：↓ 指标改为 1 − x（有界）或取负后再归一化（无界）。
2. **归一化**：有界指标（ARI、NMI、ASW、cLISI、Isolated labels、TMP、PAS）直接用原值；无界指标（MER 取 log、CHAOS、MISC、MIDC、局部熵、C 层计数）在同一平台内对所有方法 × 样本做 min-max 归一化到 0–1。
3. **层得分**：该层计分指标的平均。只用该平台所有方法都能算的指标；某方法缺失的指标不进它的层得分，在图中用空心符号标出。
4. **Overall**：A、B、C 三层得分的平均。B6（Moran's I、Geary's C）只报告不计分；B1/B2（MISC/MIDC）计分。
5. **标题数字**：每个指标报告 REVISE 相对 Raw、相对该平台最佳 baseline 的平均提升百分比（与旧论文"mean increase of X%"的写法一致），并报配对 Wilcoxon 检验 P 值（样本为配对单位）。

## 8. Figure 3 版式

主图约一页半（整页 + 续页）。若篇幅不够，优先把 f 移到 Supplementary。

| Panel | 内容 | 作用 | 参考 |
|---|---|---|---|
| a | 左：评价设计示意。三个平台的测量单元（细胞、8 µm bin、55 µm spot）与各自对比的方法，汇入三层指标；每层配一对"好 vs 差"小示意并列出指标名。右：评估样本分布散点，每点一个样本，x = 每样本单元数、y = 测到的基因数（均为对数），形状 = 平台，旁注总样本数与总单元数。癌种构成由 g 的分组条和 Fig. 1 的 Atlas 模块交代 | 回答"评什么、怎么评"，作为 b–d 宽表的读图说明；散点直接显示三个平台在分辨率与基因覆盖上的差异 | SOHIB Fig. 1b；旧论文 Fig. 1a |
| b | iST 逐项指标表：行 = Raw、type-mean、Tangram、moscot、uniPort、REVISE；列 = 16 个计分指标（Cellular 7、Spatial 5、Utility 4），每格为全部样本均值（圆面积与深浅 = 归一化值，横线 = 无此输出）；右侧三层得分与 Overall 条形 | 展示 REVISE 在哪些具体指标领先、领先多少 | scIB / SOHIB 汇总表 |
| c | hST 逐项指标表：行 = Raw、kNN、Gaussian、ResolVI、SPLIT、Proseg、type-mean、REVISE | 同上 | 同上 |
| d | sST 逐项指标表：行 = Raw、TESLA、iStar、Spotiphy、type-mean、REVISE（TESLA/iStar 需要标签的指标为 n/a） | 同上 | 同上 |
| e1 | Cellular：6 个代表样本（iST 2、hST 2、sST 2）的 UMAP，按 Level1 着色；上行 Raw、下行 REVISE | 直观看到类型分离 | SOHIB Fig. 2a |
| e2 | Spatial：同样 6 个样本的交界区放大图，按亚型着色；上下配对 | 直观看到空间连续、不串扰 | SOHIB Fig. 2b |
| e3 | Utility：同一区域的程序得分图（如 EMT、TLS）；上下配对 | 直观看到功能信号变清楚 | 旧 Fig. 5g、6m |
| f | 每个方法的 Cellular 得分对 Spatial 得分（误差线为样本间 SD，形状 = 平台）。平滑类方法空间分高、细胞分低；type-mean 细胞分高、空间分一般；REVISE 两者都高 | 区分真实恢复和平滑假象，回应"空间自相关更强不等于更正确" | SOHIB Fig. 2f、5f |
| g | 全 atlas 改善热图：列 = 每个样本（按平台、癌种排序），行 = 16 个指标，颜色 = REVISE 相对 Raw 的改善（蓝–灰–红发散色）；可在右侧加每个指标"改善样本比例" | 展示改善在整个 atlas 是否普遍，以及变差集中在哪些样本或指标 | SOHIB Fig. 2c、3f |

**Supplementary 分工**：每个指标按平台、按样本的箱线图（A1–A5、B1–B5、C1–C4）；ΔCellular 与 ΔUtility 的层间相关散点（原 g）；B6 Moran's I / Geary's C 热图；A5 按细胞类型的 TMP/MER；A6、C5 的 DEG 与通路结果；B7 七算法稳健性雷达图；CosMx 结果；DLPFC 空间域阳性对照；按癌种拆分的指标表。

## 9. 参考 SOHIB 的部分

| 采用 | 内容 | 原因 |
|---|---|---|
| 指标 | 3 种聚类取最佳的 ARI/NMI（A1）、cLISI（A3）、Isolated labels（A4）、CHAOS（B3）、PAS（B4）、Geary's C（B6） | 聚类口径对所有方法公平；补充邻域纯度、稀有类型和不依赖真值的空间连续性 |
| 计分思想 | 空间自相关类只报告不计分 | 平滑会抬高 Moran's I |
| 数据 | CosMx 人肺（iST，待核实 panel）、DLPFC Visium（阳性对照） | 补 Xenium 以外的 iST；sST 空间域有人工标注 |
| 版式 | Fig. 1d 数据总览、Fig. 2d/e 按平台得分表、Fig. 2f/5f 两类得分散点、Fig. 5c/d 层间一致性 | 见第 8 节 |

不采用：批次指标（iLISI、kBET、bPCR、bASW、graph connectivity）、SWAC/AMR、跨平台任务 25–28（属于整合或跨平台问题）；Distance correlation 与 Trustworthiness（假设表达相似度随空间距离变化，对重建表达不成立）；排名式计分（体现不出差距大小）。

## 10. 旧图表的去向

### 10.1 主图

| 旧图 | 内容 | 去向 |
|---|---|---|
| Fig. 1 | 框架、CF 分类、SOTA 总览 | 新 Fig. 1 |
| Fig. 2a–d | sp-SVC 校正分割与 bin2cell 误差（PCC/SSIM/MSE） | Fig. 2 |
| Fig. 2e–h | SVC 置信度与总计数直方图 | Fig. 2 |
| Fig. 3a–c | 批次效应、超分辨率基准、代表基因图 | Fig. 2 |
| Fig. 4a–c | 基因确定性分数 | Fig. 2 |
| Fig. 4d,e | 插补基准、非特异预测图 | Fig. 2 |
| Fig. 4f | MISC / MIDC | **Fig. 3 B1/B2**（改在真实数据上算） |
| Fig. 5a,b | HD 的 UMAP 与细胞类型空间图 | **Fig. 3 e** |
| Fig. 5c | Leiden 空间图 | **Fig. 3 B3–B5** |
| Fig. 5d | ARI / NMI | **Fig. 3 A1** |
| Fig. 5e | 按类型 Moran's I | **Fig. 3 B6** |
| Fig. 5f | Marker 点图 | **Fig. 3 A7** |
| Fig. 5g,h | EMT 程序空间图、ΔMoran's I 与 EMT 相关 | **Fig. 3 C3**（方法）；具体发现去 Fig. 5/6 |
| Fig. 5i | 代表基因空间图 | **Fig. 3 B8** |
| Fig. 5j,k | TCGA 相关与生存 | Fig. 5/6 |
| Fig. 6a | cluster 模式示意 | Fig. 1 / Methods |
| Fig. 6b | 三个组织区域 | **Fig. 3 C1**（区域定义） |
| Fig. 6c,d,h,i | T、TAM 亚型空间图与点图 | **Fig. 3 C1、A7** |
| Fig. 6e | DEG 数（18.6×） | **Fig. 3 A6 / C5** |
| Fig. 6f,g | Marker 雷达图 | **Fig. 3 A7** |
| Fig. 6j | 共定位 | **Fig. 3 C2** |
| Fig. 6k,l | TCGA 相关与生存 | Fig. 5/6 |
| Fig. 6m | TLS 得分图 | **Fig. 3 C3**（方法）；发现去 Fig. 5/6 |
| Fig. 6n | 细胞通讯 | **Fig. 3 C4** |
| Fig. 7a–m | CAF 亚型、IFA、谱系追踪 | Fig. 5/6；7c 的通路富集方法归 **Fig. 3 C5** |

### 10.2 Supplementary 图

| 旧图 | 内容 | 去向 |
|---|---|---|
| S1、S2 | Sim2Real 总览、三个区域 | Fig. 2 |
| S3、S4 | 分割混淆矩阵、参数敏感性 | Fig. 2 |
| S5–S9 | 批次、超分辨率、插补、确定性阈值、预测图 | Fig. 2 |
| S10 | HD 上平滑与误分配校正 baseline（ARI、NMI、ASW、Moran's I、TMP、MER） | **Fig. 3 hST（c）**：A1、A2、A5、B6 |
| S11 | 四个 HD 样本 UMAP | **Fig. 3 Supplementary** |
| S12 | 四个 HD 样本聚类与 ARI/NMI | **Fig. 3 A1、B3–B5** |
| S13 | 五个 HD 样本按类型 Moran's I | **Fig. 3 B6** |
| S14 | TCGA 分期 | Fig. 5/6 |
| S15、S16 | scRNA 参考的 Level1 / Level2 注释 | Methods / 数据说明 |
| S17 | Xenium 上 TMP/MER（Tangram、moscot、uniPort） | **Fig. 3 iST（b）**：A5 |
| S18 | 通路富集网络 | **Fig. 3 C5** |
| S19 | 七种空间聚类算法稳健性 | **Fig. 3 B7** |
| S20–S24 | 生存、免疫治疗、CAF、谱系追踪 | Fig. 5/6 |

### 10.3 Supplementary 表

| 旧表 | 内容 | 去向 |
|---|---|---|
| S1–S7 | Sim2Real 各基准的 PCC/SSIM/MSE、确定性 | Fig. 2 |
| S8 | 五个 HD 样本 ARI/NMI | **Fig. 3 A1** |
| S9 | HD baseline 六项指标 | **Fig. 3 A1、A2、A5、B6** |
| S10、S11 | 亚型 DEG 表 | **Fig. 3 A6、C5** |
| S12 | TMP/MER 的 marker 表 | **Fig. 3 A5** 的 marker 来源 |
| S13 | Xenium 上 TMP/MER | **Fig. 3 A5** |
| S14 | 七算法聚类稳健性 | **Fig. 3 B7** |
| S15 | MYH11⁺ 成纤维细胞 IFA 统计 | Fig. 5/6 |

## 11. 缺口清单

**代码**

1. `batch_analyze.py` 目前是空框架（根目录 `batch.yaml` 中 `analysis: {}`，仓库内没有任何 adapter），需要写 Fig. 3 的分析 adapter，一次算完第 5 节的指标并输出每样本一行的表。
2. marker 表 `REVISE/cell_type_marker/1.yaml` 只覆盖 CRC 的 15 个类型，需要移植到 revise-2.0 并扩展到 atlas 癌种的 Level1（如肺上皮、乳腺上皮、肾小管、胶质细胞与少突胶质细胞）。
3. 需移植：kNN / Gaussian 平滑、邻域富集脚本、七算法聚类稳健性、全部外部 baseline runner（`REVISE_0812/baselines/`、Spotiphy）。
4. 需新写：3 种聚类的 ARI/NMI、cLISI、Isolated labels、CHAOS、PAS、Geary's C、区域划分与 C1、C3 程序计数、C4 打乱邻接对照、第 7 节计分。
5. 每个 baseline 的输入条件检查（全分辨率 H&E、2 µm 数据、参考、GPU 内存），不满足时写 n/a 原因。
6. `CatalogBatchDispatcher` 的路由键与 runner 不一致，atlas 批量前需修正。

**数据**

7. hST：P2CRC 从 binned outputs 转 h5ad 并打 Level1；P5CRC、P3NAT、P5NAT 从合作者冷盘拷到 qz 后准备。
8. iST、hST 的 atlas 清单尚不存在，需要登记（候选见 3.1）。
9. CosMx：需在 Hugging Face 申请 SOHIB-Corpus 访问，核实 panel 大小后再定平台类别；需配肺癌参考。
10. DLPFC：需配 DLPFC snRNA 参考。
11. 全部 atlas 样本尚未正式重建；Fig. 3 的数值要等重建完成。
