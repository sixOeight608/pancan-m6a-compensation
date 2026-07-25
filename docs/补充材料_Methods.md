# 补充材料 Methods：泛癌33癌种图谱式分析的可复现方法学

> 对应正文第5章 · 2026-07-24 · 预注册方案 v1.1（SHA-256 见旁证文件 `02_泛癌33癌种分析方案_预注册v1.1.sha256`，当前值 `d0f5d6bb…`）+ 附录C修订5条

## 1. 数据来源与版本

| 数据 | 来源与版本 | 规模与核验 |
|---|---|---|
| PanCanAtlas 450K 甲基化 β 值单矩阵 | UCSC Xena pancanatlas hub：`jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.synapse_download_5096262.xena`[214,215] | 14,176,577,895 B（14.18 GB）；396,065 探针 × 9,664 TCGA 样本；SHA-256 前8位 `f7561ba9`；gzip 完整性校验通过 |
| Toil 统一表达矩阵 | UCSC Xena toil hub：`TcgaTargetGtex_rsem_gene_tpm.gz`（TCGA+TARGET+GTEx 统一重比对）[207,215] | 60,498 基因 × 19,131 样本（TCGA 10,535 / GTEx 7,862 / TARGET 734）；SHA-256 前8位 `a8c36cb1`；**数值尺度核验**：零表达地板值恰为 −9.9658=log₂(0.001)，判定为 log2(TPM+0.001)，按 log2(2^x+0.999) 转换为 log2(TPM+1) |
| Toil 表型 | `TcgaTargetGTEX_phenotype.txt.gz`（135,753 B） | 19,131 行 × 7 列；GTEx 组织映射按 `data/freeze/sample_counts.tsv` 冻结表执行 |
| 肿瘤纯度 | Aran et al. 2015（ncomms9971 Suppl. Data 1）CPE 为主、ABSOLUTE 为备[211]；缺失癌种（ESCA/STAD/DLBC/LAML 等）用 GDC PanCanAtlas ABSOLUTE 总表（`TCGA_mastercalls.abs_tables_JSedit.fixed.txt`）补 | 33 癌种均有可用值（`purity_33ca.tsv`，11,027 样本） |
| 拷贝数 | GDC hub 逐癌种 `TCGA-{C}.gene-level_ascat-ngs.tsv.gz`（30 癌种）→ 实测多癌种覆盖极差后统一改用 `gene-level_ascat3.tsv.gz`（33 癌种，SNP6-ASCAT）[213] | 整数绝对拷贝数按 clip(CN−2, −2, 2) 映射为 −2,−1,0,1,2 阈值化数值（附录C修订#3）；33 文件 gzip 校验通过 |
| m6A 图谱 | m6A-Atlas v2.0（rnamd.org/m6a）[212] | 427,760 个人源单碱基位点 + 97 个 MeRIP 条件峰；严格口径=基因携带≥1个单碱基技术位点 |
| GEO meRIP 队列（正交层） | 检索/筛选/排除全过程冻结于 `data/freeze/appendixB_GEO_meRIP_cohorts.md`（PRISMA 式：186→108→25→17核实→**纳入7**） | 见下表 |

**GEO 队列（7 个纳入，样本构成以冻结文件为准）**：

| GSE | 癌种 | 组织样本构成 | 技术 |
|---|---|---|---|
| GSE179042 | 结直肠 | 10 对 肿瘤+癌旁 | MeRIP-seq |
| GSE196429 | 结直肠 | 6 对 肿瘤+癌旁 | MeRIP-seq |
| GSE120860 | 肝 | 约 7–8 对 肿瘤+癌旁（另含细胞系） | MeRIP-seq |
| GSE179657 | 肺 | 7 对 肿瘤+配对正常 | meRIP-seq |
| GSE119168 | 卵巢 | 6 网膜转移肿瘤 + 7 正常输卵管 | MeRIP-seq |
| GSE281749 | 膀胱 | 9 对 肿瘤+瘤旁 | m6A-seq（GLORI 单碱基） |
| GSE179907 | 胰腺 | 53 肿瘤 + 24 正常 | m6A-seq（仅处理后数据） |

## 2. 探针→基因聚合规则（与方案§1.2冻结一致）

1. 探针注释：GEO GPL13534（`GPL13534_platform.soft.txt`）的 UCSC_RefGene_Name/Group 字段，分号多映射逐对展开；
2. 剔除 Chen et al. 2013 交叉反应探针（29,233 个）；剔除同时映射启动子区与基因体的歧义探针（21,018 个）；无基因注释探针（119,977 个）剔除；
3. 启动子甲基化 = 同基因 TSS1500/TSS200/1stExon 探针 β 均值；Body 甲基化单独聚合（仅对照用）；
4. 剔除全矩阵缺失 >20% 的探针（泛癌矩阵实测剔除 398 个）；剩余缺失不插补，按成对完整观测计算；
5. 保留探针数 <2 的基因剔除（启动子 17,340 基因、Body 12,209 基因通过）。

## 3. 模块A–D 判据（全文）

**模块A（HMS 基因，每癌种）**：A1 肿瘤启动子 M 中位数 ≥0.3；A2 ΔM=肿瘤−正常 M 中位数 ≥0.2（正常参照按 §1.4 分级：癌旁≥10 直接用、0<n<10 标记、n=0 按 Tier-2w 用肿瘤 M 下四分位组内参照并标记"参照降级"）；A3 肿瘤样本内 Spearman ρ(M, log2TPM) ≤−0.2 且癌种内 BH-FDR≤0.05；A4 正常组中位 TPM ≥1（表达参照：Tier-1 癌旁 / Tier-1b 癌旁+GTEx / Tier-2 GTEx）；A5 肿瘤 ≥50% 样本 TPM>0.1；配对肿瘤样本 ≥30 的癌种才进入。

**模块B（四象限，基因×样本）**：5mC高 ⇔ M_g,s ≥0.3；m6A高 ⇔ 样本 ssGSEA 评分 z ≥ 癌种中位数。

**模块C（交互模型，核心）**：对每癌种每 HMS 基因跨肿瘤样本拟合
`log2TPM_g,s = α + β1·M_g,s + β2·m6A_s + β3·(M_g,s × m6A_s) + β4·purity_s + β5·CNV_g,s + ε`
其中 M 为启动子甲基化测量值（0–1，符号约定 v1.1），m6A_s 为癌种内 z 标准化 ssGSEA 评分；β3 为补偿统计量；S_c = 该癌种 HMS 基因 β3 中位数。

**模块D（补偿基因，全部满足）**：D1 HMS 基因；D2 β3>0 且基因级单侧 BH-FDR≤0.10；D3 基础模型（log2TPM~M+纯度+CNV）残差在 m6A 高样本均值>0、单侧置换 p≤0.05（1,000 次）；D4 m6A-Atlas 严格证据；D5 ≥70% 肿瘤样本 CNV 阈值化值 ≤0（非扩增）。

## 4. 统计细节

- 标准误：模块C 报告 β3 的 HC3 稳健 SE 与 95%CI；S_c 的 SE 采用基因层 bootstrap（2,000 次重抽样，附录C修订#4 登记——方案未指定 SE 来源，此为执行层登记选择）；
- 置换检验：S_c 显著性用 10,000 次癌种内 m6A 评分标签置换（随机种子 42），模块D 的 D3 用 1,000 次；
- 合并：33 个 S_c 经 DerSimonian–Laird 随机效应合并，报告 Q/I²/τ²；LAML 按方案特殊标记保留全量合并并做剔除敏感性；
- 多重检验：基因级与癌种级均用 Benjamini–Hochberg FDR；
- 环境无 scipy/statsmodels：t 分布、正态尾、χ² 生存函数、Wilcoxon、HC3 等统计量全部自实现并经标准算例验证；ssGSEA 实现经闭式验证（手工算例 ±7/15 全等、双实现互验 <1e-12，符合方案 ±0.01 容差条款；官方参考实现环境不可得，按方案允许条款文档化）。

## 5. S1–S10 敏感性网格（方案§4冻结）

| 编号 | 变动项 | 网格（加粗=主口径） |
|---|---|---|
| S1 | 5mC 阈值 | 0.25 / **0.3** / 0.4（模块B象限 + 模块C二分化M变体） |
| S2 | 模块A 相关阈值 | ρ≤−0.15 / **−0.2** / −0.3 |
| S3 | m6A 分界 | **中位数** / 上下三分位 |
| S4 | 评分算法 | **ssGSEA** / PC1 / 均值z |
| S5 | CNV 处理 | **协变量调整** / 剔除扩增样本 |
| S6 | 纯度 | 无 / **CPE** / ABSOLUTE |
| S7 | 正常对照来源 | **分级方案** / 仅TCGA癌旁（剔 Tier-2/2w） |
| S8 | m6A 证据口径 | **strict** / loose（影响模块D） |
| S9 | 检测偏差对照 | HMS 内正常表达十分位分层 + 长度/外显子匹配对照集 |
| S10 | 主评分构成 | **16 基因** / 18 基因（eraser 取负） |

## 6. 预注册与数据冻结

- 分析方案 v1.1 于任何分析执行前冻结，文档 SHA-256 记录于旁证文件（当前 `d0f5d6bb…`）；
- 附录C 修订 5 条摘要：#1 主评分改 16 基因（擦除酶不入主评分+新增 S10）；#2 符号约定 M/β 分离与 S1 适用范围；#3 CNV 改 ASCAT clip 映射（GISTIC 产品下架的合规替代）；#4 S_c 的 bootstrap SE 登记；#5 post-hoc 分解检验（D-a/D-b/D-c）登记（主分析完成后、写作前登记，先于其执行）；
- 数据冻结：`data/freeze/freeze_log.md` 登记 **149 项输入文件**（文件名/URL/大小/SHA-256/下载日期/用途），含追加登记（ascat3 33 文件、GEO 队列），此后输入只读；
- 随机种子统一 42；全部步骤输出 jsonl 审计日志（`logs/pancan_*.jsonl`）。

## 7. 代码清单（`code/pancan_*.py`，共 26 个脚本，逐一核实）

| 脚本 | 功能 |
|---|---|
| pancan_01_expr_preprocess.py / 01b_expr_all33.py / 01c_convert.py / 01d_split.py | Toil 表达矩阵分癌种提取、log2(TPM+1) 转换、蛋白编码过滤、患者去重（33 癌种 + GTEx） |
| pancan_02a_decompress.py / 02b_aggregate.py / 02c_seg.py / 02d_finalize.py | 14.18 GB 甲基化矩阵分段解压、探针→基因流式聚合（5 段 × reduceat 累加）、按癌种拆分 |
| pancan_03_purity_cnv.py / 03b_cnv_ascat3.py | 纯度 33 癌种抽取（CPE/ABSOLUTE）；CNV 阈值化整合（ascat3 统一版） |
| pancan_04_ssgsea.py | ssGSEA 主评分 + 5 亚评分（含闭式验证） |
| pancan_05_moduleA.py / 06_moduleB.py / 07_moduleC.py / 08_moduleD.py | 模块 A（§1.4 分级正常参照）/ B / C（向量化充分统计量 + HC3 + 10,000 置换）/ D |
| pancan_09_meta.py | 33 癌种 DL meta + H2 meta 回归 + bootstrap SE + O0 质控表 |
| pancan_10_figures.py | O1–O4、O6 图（PDF 矢量 + PNG 300dpi，CJK 字体） |
| pancan_11_H3.py | H3 亚评分分层 + 配对 Wilcoxon |
| pancan_12_sensitivity.py / 13_O7.py | S1–S10 全网格（30 癌种 × 16 点位）与 O7 汇总/总稳健性判定 |
| pancan_13_orthogonal.py | O8：GEO meRIP 队列正交验证（三重复核） |
| pancan_14_final_summary.py | 终版结果汇总文档生成（数字从源表读取） |
| pancan_15_decomposition.py / 15b_combine.py | 修订#5 分解检验（D-a/D-b/D-c）与汇总 |
| pancan_mod_common.py | 共享数据装载（符号基因公共键、纯度 CPE/ABSOLUTE 回退） |
| **pancan_run_all.py** | **总控：模块 A–D 一键顺序执行（幂等，种子 42）** |

## 8. 运行环境

Kimi Work 托管 Python 3.12.13（Windows）；关键库：pandas 3.0.2、numpy 2.4.4、matplotlib 3.10.9、seaborn 0.13.2；环境无 scipy/statsmodels（统计量自实现，见 §4）；随机种子统一 42。

---

## 数字核对记录（7 处）

| # | 数字 | 本文 | 源文件 | 一致 |
|---|---|---|---|---|
| 1 | 甲基化矩阵 | 14,176,577,895 B / 9,664 样本 / `f7561ba9` | `data/freeze/_sha_manifest_pancan.txt`、freeze_log | ✓ |
| 2 | Toil 尺度 | −9.9658=log2(0.001) | freeze_log §1 尺度判定 | ✓ |
| 3 | GEO 纳入 | 7 队列（186→108→25→17→7） | `appendixB_GEO_meRIP_cohorts.md` | ✓ |
| 4 | 缺失>20% 探针剔除 | 398 个 | `logs/pancan_02_log.jsonl`（5 段 drop_na20 合计 115+98+74+54+57） | ✓ |
| 5 | 单碱基位点 | 427,760 | freeze_log 表四 m6A-Atlas 条目 | ✓ |
| 6 | 脚本数 | 26 个 | `ls code/pancan_*.py` 实际计数 | ✓ |
| 7 | 环境版本 | Python 3.12.13 / pandas 3.0.2 / numpy 2.4.4 / matplotlib 3.10.9 / seaborn 0.13.2 | 运行时实际查询（2026-07-24） | ✓ |
