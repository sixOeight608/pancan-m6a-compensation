# Data Availability（输入数据公开来源与完整性校验）

所有输入数据均为公开数据，需使用者自行下载。以下为来源清单与预期 SHA-256（完整 149 项登记见 `preregistration/freeze_log.md` 与 `_sha_manifest_*.txt`）。

## 1. UCSC Xena（https://xenabrowser.net）

| 数据 | 来源 hub / 文件 | 预期 SHA-256（前 16 位） |
|---|---|---|
| 泛癌 450K 甲基化 β 值矩阵（396,065 探针 × 9,664 样本，14.18 GB） | pancanatlas hub：`jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.synapse_download_5096262.xena` | `f7561ba9b9f9d2ef` |
| Toil 统一表达矩阵（60,498 基因 × 19,131 样本；log2(TPM+0.001) 尺度） | toil hub：`TcgaTargetGtex_rsem_gene_tpm.gz` | `a8c36cb16ef82ecc` |
| Toil 表型 | toil hub：`TcgaTargetGTEX_phenotype.txt.gz` | `ba4d4461cff0fe5e` |
| 12 癌种 GDC 甲基化（阶段1；COAD/READ/UCEC/LUAD/LUSC/ESCA/LIHC/STAD/KIRC/HNSC/BLCA/BRCA） | gdc hub：`TCGA-{CANCER}.methylation450.tsv.gz` | 见 `_sha_manifest_methyl12.txt` |
| 33 癌种 ASCAT 基因级拷贝数 | gdc hub：`TCGA-{CANCER}.gene-level_ascat3.tsv.gz`（30 癌种首轮为 ascat-ngs，后统一 ascat3，见 freeze_log 追加登记） | 见 `_sha_manifest_cnv_ascat3.txt` |
| 临床/亚型/生存 | gdc hub `TCGA-{CANCER}.clinical.tsv.gz`；pancanatlas `TCGASubtype.20170308.tsv.gz`、`Survival_SupplementalTable_S1_20171025_xena_sp`、`TCGA_phenotype_denseDataOnlyDownload.tsv.gz` | 见 freeze_log 表二/表三 |

## 2. NCBI GEO（正交 meRIP/m6A-seq 队列）

7 个纳入队列（检索与排除全过程冻结于 `preregistration/appendixB_GEO_meRIP_cohorts.md`）：
**GSE179042**（结直肠 10 对）、**GSE196429**（结直肠 6 对）、**GSE120860**（肝 ~7–8 对）、**GSE179657**（肺 7 对）、**GSE119168**（卵巢 6 转移+7 正常）、**GSE281749**（膀胱 9 对，GLORI 单碱基）、**GSE179907**（胰腺 53 肿瘤+24 正常）。下载文件的预期哈希见 `_sha_manifest_geo_merip.txt`。

探针注释平台：GEO **GPL13534**（Illumina HumanMethylation450K），`GPL13534_platform.soft.txt`，SHA-256 前 16 位 `ecf5b3d0fe41b99b`。

## 3. m6A-Atlas v2.0（http://www.rnamd.org/m6a）

427,760 个人源单碱基 m6A 位点 + 97 个 MeRIP 条件峰文件（`m6A-Atlas2_hg38_CL_Tech.txt.gz`、`m6A-Atlas2_Condition_hg38.txt.gz`、各条件峰文件）。94 个文件的预期哈希见 `_sha_manifest_m6a.txt`。

## 4. 基因注释与纯度

| 数据 | 来源 | 预期 SHA-256（前 16 位） |
|---|---|---|
| GENCODE v22 GTF（GRCh38） | EBI GENCODE release 22 | `c302e7815598fb39` |
| Aran et al. 2015 肿瘤纯度（ncomms9971 Suppl. Data 1） | static-content.springer.com | `fce1ba13ff3a6432` |
| GDC PanCanAtlas ABSOLUTE 总表 | api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5 | `f430a975433d82e0` |
| Chen et al. 2013 交叉反应探针列表（29,233 个） | GitHub 镜像（sirselim/illumina450k_filtering） | 见 `data/processed/chen2013_xreactive_probes.txt`（派生） |

## 5. 校验方式

下载后执行（Git Bash / Linux）：

```bash
sha256sum <file> | cut -c1-16   # 与上表或 _sha_manifest_*.txt 比对
gzip -t <file.gz>               # gzip 完整性
```

任何哈希不一致的文件请勿用于复现分析，并核对下载是否完整（本项目的下载均使用 `curl -L --retry 3 -C -` 断点续传 + `gzip -t` 校验）。

---

## 核对记录

| # | 内容 | 来源 | 一致 |
|---|---|---|---|
| 1 | 甲基化矩阵哈希前16位 | `_sha_manifest_pancan.txt` | ✓ |
| 2 | Toil 表达/表型哈希 | `_sha_manifest_pancan.txt` | ✓ |
| 3 | GEO 7 队列 GSE 号 | `appendixB_GEO_meRIP_cohorts.md` | ✓ |
| 4 | GPL13534/gencode/Aran/ABSOLUTE 哈希 | `_sha_manifest_core.txt` | ✓ |
| 5 | 149 项完整登记指引 | `freeze_log.md` 冻结完成确认 | ✓ |
| 6 | ascat-ngs→ascat3 变更说明 | `freeze_log.md` 四、追加登记 | ✓ |
