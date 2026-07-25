# 数据冻结日志（泛癌33癌种分析，预注册方案 v1.1 §8/附录A）
> 冻结时间：2026-07-23 · 执行：Kimi Work 托管 Python / curl · 此后 `data/raw/` 全部输入只读
> 哈希算法 SHA-256；本日志与 `sample_counts.tsv`、`_sha_manifest_*.txt` 构成冻结档案。
> 方案文档哈希自检：c9cd84e6…bae59d 与旁证文件 `02_泛癌33癌种分析方案_预注册v1.1.sha256` **一致** ✅

## 一、获取途径决策记录
### 1. 表达（方案§1.3，按首选执行）
- Toil 矩阵 `TcgaTargetGtex_rsem_gene_tpm.gz`：1,323,254,426 B，45.1 s 下载，gzip 校验通过。
- 结构核验：60,498 基因（Ensembl 带版本号）× 19,131 样本（TCGA 10,535 / GTEx 7,862 / TARGET 734）。
- **数值尺度判定：log2(TPM+0.001)** —— 零表达地板值恰为 −9.9658 = log2(0.001)，抽查最大值 17.0536（每100行抽样），与方案预期一致；预处理时按数学关系转换为 log2(TPM+1) 并记录。
- 表型 `TcgaTargetGTEX_phenotype.txt.gz`：135,753 B，19,131 行 × 7 列（含 latin1 特殊字符，读取需 encoding='latin1'）。

### 2. 甲基化（方案§1.2，按首选执行——实测未触发>15GB备选条款）
- Xena H2 API 查询 pancanatlas hub（`POST /data/`，日志 `logs/_pancan_datasets_raw.txt`）：24 个数据集中定位泛癌450K β值矩阵 `jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.synapse_download_5096262.xena`。
- HEAD 实测 **14,176,577,895 B（14.18 GB）< 15 GB 阈值** → 按首选路径下载（两段断点续传 300 s + 269.9 s，合计约 9.5 min），`gzip -t` 通过（295.6 s）。
- 结构核验：行=cg 探针（whitelisted 450K，行数将在预处理时全量计数）、**列=9,664 TCGA 样本**、值为 0–1 β 值——满足方案"单一矩阵、行=探针、列=样本、值=β"的内容要求。
- 既有 12 癌种 GDC 版甲基化文件保留登记（见表三），作为与阶段1结果衔接的备份输入。

### 3. CNV（方案§1.5，首选内容与要求不符→备选亦失效→合规替代，如实记录）
- **首选**：pancanatlas hub 唯一基因级 CNV `broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.gene.xena`（630,340,957 B，HEAD 确认在线）——抓取前 3 MB 验证内容为 **SNP6 log2 拷贝比连续值**（如 −0.0193/0.2526/1.0438），**非方案要求的 GISTIC2 阈值化数值（−2,−1,0,1,2）**，且无法从 log2 比无损反推 GISTIC 离散判定 → 不满足内容要求，未下载全量。
- **备选**：GDC hub 逐癌种 `TCGA-{CANCER}.gistic.tsv.gz` —— 实测 **403 AccessDenied（S3 对象已下架）**；查 gdc hub 889 个数据集，`.gistic` 产品已被 ASCAT 系列取代。
- **替代（记录为执行层决定，不修改方案）**：GDC hub 逐癌种 `TCGA-{CANCER}.gene-level_ascat-ngs.tsv.gz`（30 癌种）+ `gene-level_ascat3.tsv.gz`（LAML/READ/SARC 无 ascat-ngs 产品）——内容为**基因级整数绝对拷贝数**（0/1/2/3/…，NA 缺失），按确定性公式 **thresholded = clip(CN − 2, −2, 2)** 映射为方案要求的 −2,−1,0,1,2 阈值化数值（无主观阈值，映射可逆审计）。33 个文件全部下载并 `gzip -t` 通过。
  - 与 GISTIC2 判定值的差异：ASCAT 整数拷贝经 clip 后与 GISTIC2 离散档高度一致，但 GISTIC2 另含焦点/臂水平的统计显著性判定；模块 C 协变量与 D5 排除变量的影响将在分析日志中评估并如实报告。
- 影响范围：方案§1.5"统一为阈值化数值作为连续协变量"的输入格式不变（仍为 −2..2），仅生成来源由 GISTIC2 改为 ASCAT 整数拷贝 clip。此偏离拟在正式分析前以附录C修订登记（建议）。

### 4. 样本计数（方案§1.4 分级核对，详见 `sample_counts.tsv`）
- 33 癌种肿瘤样本（条码 01/03）合计 **9,359**，TCGA 癌旁（条码 11）合计 **727**（TARGET 734 例将按方案剔除）。
- **与方案预分配的差异（仅记录，分级按方案执行）**：
  1. **SARC**：方案 Tier-2 假设"无癌旁"，实测有 **2 例**癌旁 → 仍按方案执行 Tier-2；
  2. **THYM**：实测癌旁 2 例（Tier-1b 预分配），但 **GTEx 无胸腺组织** → 触发方案 Tier-2w 条款（"THYM若GTEx胸腺不可得"）；
  3. READ 癌旁恰好 10 例，满足 Tier-1（n≥10）边界；
  4. CHOL 癌旁 9 例，与方案"n<10 标记"一致；
  5. 注意：Toil 矩阵中 **UCEC 肿瘤仅 180 例**（GDC 版为 430）——Toil 统一 QC 后的子集，以 Toil 口径为准；
  6. GTEx 无对应组织确认：UVM（眼）、THYM（胸腺）、CHOL（胆道）无直接对应；MESO 按方案用肺代理、SARC 用骨骼肌/脂肪代理。

## 二、冻结文件登记

### 表一：核心注释/纯度/方案文件（7）

| 文件 | 大小(B) | SHA-256 | 来源/用途 |
|---|---|---|---|
| `02_泛癌33癌种分析方案_预注册v1.1.md` | 20,717 | `c9cd84e6efc23f5ef9ed8a5df9830f19758bfa6c0601c07b3d93734e89bae59d` | （本机文档，旁证哈希 02_泛癌33癌种分析方案_预注册v1.1.sha256）；预注册方案本体 |
| `data/raw/GPL13534_platform.soft.txt` | 217,308,479 | `ecf5b3d0fe41b99bb3a482c00d413edf0ef5e2f9910405af4e4af365201e682b` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=full；450K探针→基因注释（启动子/Body/3'UTR），§1.2 |
| `data/raw/gencode.v22.annotation.gtf.gz` | 40,933,020 | `c302e7815598fb39f93cbf233bd78aedfc8e2c1fc61eda31c79b43d419bb8259` | ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_22/gencode.v22.annotation.gtf.gz；蛋白编码基因注释、长度/外显子数，§1.3 |
| `data/processed/m6a_gene_sets.tsv` | 3,657,252 | `00e2bec4a52a57f4d8652486329f90d24668f50b3783e2b5c721c364f4a43265` | （本机自 m6A-Atlas 构建，code/02b_m6a_gene_table.py）；基因级m6A证据（strict/loose/组织集），§1.6 |
| `data/processed/m6a_sites_singlebase.tsv` | 25,624,438 | `a0512b5537cdfb3d1fe134fad7e63b55a1a7345ec511da143797ecee3b52c63c` | （本机自 m6A-Atlas 单碱基表解析）；单碱基m6A位点坐标（湿实验候选位点），§1.6 |
| `data/raw/TCGA_purity.Aran2015.ncomms9971_SupplementaryData1.xlsx` | 553,082 | `fce1ba13ff3a6432b7e4f260eb516e407c967d615ca87bc8dffa7765baf97529` | https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9971/MediaObjects/41467_2015_BFncomms9971_MOESM1236_ESM.xlsx；CPE/ABSOLUTE等纯度，§1.5 |
| `data/raw/TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | 901,812 | `f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd` | https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5；PanCanAtlas ABSOLUTE纯度总表（ESCA/STAD等补缺），§1.5 |

### 表二：本次新下载·泛癌文件（36）

| 文件 | 大小(B) | SHA-256 | 来源/用途 |
|---|---|---|---|
| `data/raw/pancan/TcgaTargetGtex_rsem_gene_tpm.gz` | 1,323,254,426 | `a8c36cb16ef82eccb0b6e1e62a2af3ab9d54c1f56735bc59dfac4cbbe2391d4d` | https://toil.xenahubs.net/download/TcgaTargetGtex_rsem_gene_tpm.gz；Toil泛癌表达矩阵（TCGA+TARGET+GTEx），§1.3 |
| `data/raw/pancan/TcgaTargetGTEX_phenotype.txt.gz` | 135,753 | `ba4d4461cff0fe5e91cc3e58f793aa47ff3c5d6fbf77d65ccff5a07231aaf2db` | https://toil.xenahubs.net/download/TcgaTargetGTEX_phenotype.txt.gz；Toil表型（癌种/组织/样本类型），§1.3/§1.4 |
| `data/raw/pancan/jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.gz` | 14,176,577,895 | `f7561ba9b9f9d2ef7abc4f2dcc4f13304ef5b76659dc9809db81dac2dd32d9f1` | https://pancanatlas.xenahubs.net/download/jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.synapse_download_5096262.xena.gz；泛癌450K甲基化β值单矩阵（首选路径），§1.2 |
| `data/raw/pancan/cnv/TCGA-ACC.gene-level_ascat-ngs.tsv.gz` | 473,727 | `f15315f4da2b6721cbeec3b92c87c3331cd3512bd8f4e63cdd40344606a40338` | https://gdc.xenahubs.net/download/TCGA-ACC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-BLCA.gene-level_ascat-ngs.tsv.gz` | 351,896 | `3d2b5a9c9b1aae61151afa8f2e6b17678d4850305b06ea084a80e3db3de6386c` | https://gdc.xenahubs.net/download/TCGA-BLCA.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-BRCA.gene-level_ascat-ngs.tsv.gz` | 596,796 | `ed6a4323619c97b8807ea51fa4283030eb75b372e1499c3c09dd3b6ebef83dd4` | https://gdc.xenahubs.net/download/TCGA-BRCA.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-CESC.gene-level_ascat-ngs.tsv.gz` | 264,411 | `391f51c737ab1ddb3dc0ef84f4dcf8ba7bbc72307deacc1947c200a3b2964dd0` | https://gdc.xenahubs.net/download/TCGA-CESC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-CHOL.gene-level_ascat-ngs.tsv.gz` | 397,365 | `5672aeb07ed508bed684a67fa666852dde4186a9c55aa473d07ec96044979fa4` | https://gdc.xenahubs.net/download/TCGA-CHOL.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-COAD.gene-level_ascat-ngs.tsv.gz` | 357,167 | `ae5684a1da42e5f0a572936ad83eb872b8eaf9a1b42af6c36a79d3ef787f09f1` | https://gdc.xenahubs.net/download/TCGA-COAD.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-DLBC.gene-level_ascat-ngs.tsv.gz` | 375,053 | `ba1620db70d96400ec27d05f8d7c71d33c7e0193549c410314fb4db3a08d9e79` | https://gdc.xenahubs.net/download/TCGA-DLBC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-ESCA.gene-level_ascat-ngs.tsv.gz` | 359,433 | `d057fb832095ce44af86806f90f5f2f9b59470738bb0716c604c0d29e66b8db0` | https://gdc.xenahubs.net/download/TCGA-ESCA.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-GBM.gene-level_ascat-ngs.tsv.gz` | 313,720 | `335920571c172c80106b9c2b6027531210d4e3e9f4d265711fb3ded864601923` | https://gdc.xenahubs.net/download/TCGA-GBM.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-HNSC.gene-level_ascat-ngs.tsv.gz` | 369,577 | `234bdab11aea23ddf3b454e8076b6866453ed1b8dd66e18a6e62ca592e755b45` | https://gdc.xenahubs.net/download/TCGA-HNSC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-KICH.gene-level_ascat-ngs.tsv.gz` | 432,207 | `ac77a7172b4efc0532fa530ed073948b61b99fa6e747fee9e142e785657c5dac` | https://gdc.xenahubs.net/download/TCGA-KICH.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-KIRC.gene-level_ascat-ngs.tsv.gz` | 297,156 | `fd39b909eff0666f26d0c552c9621d4ad5a6022f53973198ee4dc1a27d32adf7` | https://gdc.xenahubs.net/download/TCGA-KIRC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-KIRP.gene-level_ascat-ngs.tsv.gz` | 319,779 | `9ff99b380380788b1aac7ae9ec8a3a179e463c0ebb7515a9e361ba9a056fe611` | https://gdc.xenahubs.net/download/TCGA-KIRP.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-LAML.gene-level_ascat3.tsv.gz` | 789,876 | `97d137e3efe8e79be3c3d7c49cc7fff6ae75965d7372add96440af4d4e480df1` | https://gdc.xenahubs.net/download/TCGA-LAML.gene-level_ascat3.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-LGG.gene-level_ascat-ngs.tsv.gz` | 332,188 | `8394490bc26421eb0e31f8ed8342ad01849bf088df6f3233f963d1176dbf3574` | https://gdc.xenahubs.net/download/TCGA-LGG.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-LIHC.gene-level_ascat-ngs.tsv.gz` | 320,295 | `353dce696d230375002bdb942b6da82d2548e93b169d013ebccde07f84655e07` | https://gdc.xenahubs.net/download/TCGA-LIHC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-LUAD.gene-level_ascat-ngs.tsv.gz` | 267,320 | `fc3700387821fb08e2bc9d9cef61b62c0438d74c00a4ed25617fb465f34e2522` | https://gdc.xenahubs.net/download/TCGA-LUAD.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-LUSC.gene-level_ascat-ngs.tsv.gz` | 507,708 | `c2c28f8fda2445fe8841c1d16e0463ba22f92ab838053910ca5b226c6b322e17` | https://gdc.xenahubs.net/download/TCGA-LUSC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-MESO.gene-level_ascat-ngs.tsv.gz` | 453,266 | `b021250816d13c9489463bdcae308c0c7a67b3499e9f2963b2a73624db2cf9a8` | https://gdc.xenahubs.net/download/TCGA-MESO.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-OV.gene-level_ascat-ngs.tsv.gz` | 610,550 | `691c0b02b4a4444e384811c1669ede391ef7aa4ee1fff9dd31f12d86581f6d6d` | https://gdc.xenahubs.net/download/TCGA-OV.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-PAAD.gene-level_ascat-ngs.tsv.gz` | 640,943 | `ce2e40960641a06327fb49b8879e97e693dcb50fefa8c5ec8f23f52512c54e8e` | https://gdc.xenahubs.net/download/TCGA-PAAD.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-PCPG.gene-level_ascat-ngs.tsv.gz` | 597,962 | `dd34f4c7f5d0661f618af848b2cf3bfe99a41919a495695be966c05185c88e68` | https://gdc.xenahubs.net/download/TCGA-PCPG.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-PRAD.gene-level_ascat-ngs.tsv.gz` | 367,387 | `ca22ce91eafb1525cba141106a9269cb75b1299061ca13a0c7cab4418cdf15f9` | https://gdc.xenahubs.net/download/TCGA-PRAD.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-READ.gene-level_ascat3.tsv.gz` | 628,069 | `9edf095251a8220d471ebb8c6cf1ca141b5ed7175b739aad282ebd1aebdb07e6` | https://gdc.xenahubs.net/download/TCGA-READ.gene-level_ascat3.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-SARC.gene-level_ascat3.tsv.gz` | 992,999 | `4cbcb5bcd27794ce9a1ab164d40e1ef1145a30b35f71f71ce906e437d1b1b39e` | https://gdc.xenahubs.net/download/TCGA-SARC.gene-level_ascat3.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-SKCM.gene-level_ascat-ngs.tsv.gz` | 337,879 | `e7c468ec038d57a10b16d43b47b03b0cb631e4b083e4dd10eb7e6ff6c65d233b` | https://gdc.xenahubs.net/download/TCGA-SKCM.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-STAD.gene-level_ascat-ngs.tsv.gz` | 347,025 | `2a4a977b0dd5e943864163d94fdc1a28b90a8e4f23f54293e26010a9e4efa1fa` | https://gdc.xenahubs.net/download/TCGA-STAD.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-TGCT.gene-level_ascat-ngs.tsv.gz` | 923,512 | `798448428544df26929bebc9bcbb33e4f35d91ba531a00afbc5182f6180079af` | https://gdc.xenahubs.net/download/TCGA-TGCT.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-THCA.gene-level_ascat-ngs.tsv.gz` | 300,625 | `4d90897887e9bb2c2d2d1d2fccaadb8a954af2ecd39e126a3c56f1caa2d9b379` | https://gdc.xenahubs.net/download/TCGA-THCA.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-THYM.gene-level_ascat-ngs.tsv.gz` | 453,484 | `379074d6b50ee8ac4e97a3599d9c9c15acec619aaf4e1883ad900aa2949ac9dc` | https://gdc.xenahubs.net/download/TCGA-THYM.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-UCEC.gene-level_ascat-ngs.tsv.gz` | 309,273 | `7b3adb612b57e600d9022c433051fb56e1b623ae3bb2f48c904b4ec21ec1d36d` | https://gdc.xenahubs.net/download/TCGA-UCEC.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-UCS.gene-level_ascat-ngs.tsv.gz` | 444,387 | `5737625c93c3b90e4a63c3a66865bc37f63735371a32a363c735f8550c33b357` | https://gdc.xenahubs.net/download/TCGA-UCS.gene-level_ascat-ngs.tsv.tsv.gz |
| `data/raw/pancan/cnv/TCGA-UVM.gene-level_ascat-ngs.tsv.gz` | 356,025 | `fed5b9361db7f07ad9a33150f75ce61e6c2a8542ae62cd4b80f2d3bed57fab80` | https://gdc.xenahubs.net/download/TCGA-UVM.gene-level_ascat-ngs.tsv.tsv.gz |

### 表三：既有 12 癌种 GDC 甲基化备份输入（12）

| 文件 | 大小(B) | SHA-256 | 来源/用途 |
|---|---|---|---|
| `data/raw/TCGA-BLCA.methylation450.tsv.gz` | 1,473,380,912 | `e4462225a4ecddc3a367c823c6805b93bdec312ec3d951bb74d85b9ee49bd53d` | https://gdc.xenahubs.net/download/TCGA-BLCA.methylation450.tsv.gz |
| `data/raw/TCGA-BRCA.methylation450.tsv.gz` | 2,985,684,079 | `71f7a02dd9ff849f43e05c6e54a9b8266349c9697601dc0450c9dc30f47679db` | https://gdc.xenahubs.net/download/TCGA-BRCA.methylation450.tsv.gz |
| `data/raw/TCGA-COAD.methylation450.tsv.gz` | 1,178,010,264 | `1948a8f5416312d53beb1e6cbaccfd480a64b9d0cf36493cc0eba62ba9a83f2b` | https://gdc.xenahubs.net/download/TCGA-COAD.methylation450.tsv.gz |
| `data/raw/TCGA-ESCA.methylation450.tsv.gz` | 684,102,133 | `54d1289f88628dac929b3fce9cb9b2b1d1e56f66561829cdb75385530b78732e` | https://gdc.xenahubs.net/download/TCGA-ESCA.methylation450.tsv.gz |
| `data/raw/TCGA-HNSC.methylation450.tsv.gz` | 1,966,979,368 | `a42ff301f7ab3fd80cba7f4ee8e65fb53819682363b32a59e10ef39cf9c09cc7` | https://gdc.xenahubs.net/download/TCGA-HNSC.methylation450.tsv.gz |
| `data/raw/TCGA-KIRC.methylation450.tsv.gz` | 1,628,945,910 | `2391b7e7993c0e5941a82c09db9af488074289fbab91967c2ce6e68668fc62a6` | https://gdc.xenahubs.net/download/TCGA-KIRC.methylation450.tsv.gz |
| `data/raw/TCGA-LIHC.methylation450.tsv.gz` | 1,439,452,304 | `4c29186d0a778148dea30fe1102b670b1c60548ed89d064c28e9cb002a0dda6b` | https://gdc.xenahubs.net/download/TCGA-LIHC.methylation450.tsv.gz |
| `data/raw/TCGA-LUAD.methylation450.tsv.gz` | 1,706,564,154 | `e29623cccc87c128c0f4a24e5564676d1f4a15190b2beb147897a06b91d22be9` | https://gdc.xenahubs.net/download/TCGA-LUAD.methylation450.tsv.gz |
| `data/raw/TCGA-LUSC.methylation450.tsv.gz` | 1,394,459,408 | `6ab759a4b90d7fec76804320beba9b70f2a966c66ac3e463c4a3d09d35143db1` | https://gdc.xenahubs.net/download/TCGA-LUSC.methylation450.tsv.gz |
| `data/raw/TCGA-READ.methylation450.tsv.gz` | 363,163,184 | `74cd0f4c32c2c067ad96f2b9c4239e80316a1151d3c7b03c0186b59b318aa236` | https://gdc.xenahubs.net/download/TCGA-READ.methylation450.tsv.gz |
| `data/raw/TCGA-STAD.methylation450.tsv.gz` | 1,325,740,274 | `87c3f54e034d7fe693ecf2a8e059b8bc329712bf0703a1e886e6f428db23b29c` | https://gdc.xenahubs.net/download/TCGA-STAD.methylation450.tsv.gz |
| `data/raw/TCGA-UCEC.methylation450.tsv.gz` | 1,633,356,811 | `f36a8cbfdf29cd14795d1b747d9df03deef4177d10d367aa6027e1fa8b65d34c` | https://gdc.xenahubs.net/download/TCGA-UCEC.methylation450.tsv.gz |

### 表四：m6A-Atlas v2.0 文件（94）

| 文件 | 大小(B) | SHA-256 | 来源/用途 |
|---|---|---|---|
| `data/raw/m6a/m6A-Atlas2_Condition_hg38.txt.gz` | 6,041,793 | `998b250f34ace1bd381e1b882e80431184bf7fe4f420cdba1f77ea29d563010f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Colon-3.txt` | 5,840,220 | `881097eee133e19da66269b1de19162b9eac0bf10d3f6377b825b5aefe2ee6ad` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Colon.txt` | 22,173,905 | `da9ddb411e5c2dcfb92b289df2ecf617691ecdfeab8d137e4cd41e88f6d40925` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_HCCLM3.txt` | 3,546,785 | `52c914f7d41dadacadf93ca0c19888647f08a931725b8af98bfd4e2ca0114d3e` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_HCT116.txt` | 6,251,529 | `874a6ed46ea815b7594f494acc18af5afcd0ad0809fda98fb330ad82b2e5700d` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_HEC-1-A.txt` | 6,178,801 | `90d4d61f5e966a9f8c14711114b671e0553df95d251e684e59a61623ca34e024` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_HT29.txt` | 6,186,004 | `97c34a9b1b3825d72c8227cdee4a5fa3bf29532c092502f17002d43ee74343fd` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Huh7.txt` | 3,125,274 | `5ddca5681a1d211b3cca37eb289a9a662e6482ae3a9b5c7c229be9a7e4551499` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Liver-4.txt` | 2,695,018 | `c30977ba56e73c9840fb7512733ac84525f6b2c41bc8321ed96f514c9ad29a40` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Liver.txt` | 269,953 | `c295ecc839acb95767b7f5b8f23dd1c0a643153b0e8ec7d86ebece56fd8c84df` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Rectum-4.txt` | 5,490,065 | `351f504e0f63646fa81ec1a0fd920513d6f6b0a559bae1098ac252276fb9786a` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_Rectum-5.txt` | 3,818,850 | `96a09bbc2c861ba8aef96727f9639b77d4a4e64db683383b20167493e37d2796` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_SMMC7721.txt` | 2,358,164 | `fe107665d7cd0446cb57fdf49756b87fe2d86185df82c67535e1c0ffd626a67a` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_CRA001315_Esophagus-3_-.txt` | 9,168,041 | `97637869429c27bf66be661715037faa3a673e72e4bf162a222b35333f8d0b49` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_CRA001315_Esophagus-4_-.txt` | 7,331,593 | `cdd820245e0e511d4e9855ab431db9ce72ee0e9c37e09e2e0a9b8a2a1735ccae` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_CRA001315_Lung-2_-.txt` | 7,012,384 | `b4d4e4a01b7832c397639de644efb192f04cc139851d3abee83646d10daf4f38` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_CRA001315_Lung-4_-.txt` | 6,480,151 | `742260db92a59cdb5e1a7edc9063a61f5636034378aa1abc780e1721ada1d58a` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE102336_HepG2_Ctrl.txt` | 7,325,455 | `4aad7df34265fdd291d38bd5d5548f1fa71e293202bbc04712e53c8179c3c871` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE102336_HepG2_ZCCHC4KO.txt` | 4,422,538 | `ca2ca67e5b28c7921f986f64ab636c32507be85fac8e2f9cf6e35218499245f0` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE110320_HepG2_Ctrl.txt` | 7,433,486 | `9230715a6014db04099e31b198073ede66e20ca41e949516c16ea379cf1ebbd1` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE110320_HepG2_M14KO.txt` | 638,233 | `98829c12c37d061706c79a4a141528a09fd8278a53d2ba8865564d194f0b98ed` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE110320_HepG2_M3KO.txt` | 7,503,231 | `e112924de8cfa7ea2862fc94b19755fa08503cfd31d669d9917eaefcbb926a4f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE110320_HepG2_SETD2KO.txt` | 6,024,191 | `0cde85aeca3cec0bbec99454cd27267ad97d53efa2448b4de73180df5f6fa5f1` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE110320_HepG2_WTAPKO.txt` | 9,112,219 | `39cc10152e6e44a95024366b9d07d08d2d76bb7cad3e14c43e67f93fba687588` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE112795_HeLa_Ctrl.txt` | 6,128,363 | `4287514afa0b6acd602e32fa0dd8b69e5e30e7b17b374cfc9afc381f93cb6986` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE112795_HeLa_EMT.txt` | 6,819,503 | `3913727e7a62e2f8ea2cbce37293e2d3825acfd1eb14086cc22c586d352906a9` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE112970_16HBE_Ctrl.txt` | 4,822,464 | `68cc3c5b0d4d0077bfe2127d4edb7201580940455ae0eea732f232df1c39c031` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE114150_lung_22weeks.txt` | 11,822,455 | `41203846e13d44e27952b05cb6a1750f32fc885f982068cfbb1ee6dcb3a25814` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE114486_HBV-HepG2_120hr.txt` | 9,685,728 | `7056154f42ae2cd6b1b2e64a3edd21cc477374420cdbe23ef74971183a1f7bae` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE117299_lung_Cancer.txt` | 1,930,899 | `96785e6b9e4ee02a5d7c74e7dcee4daa92607a36c583c758a29b879684835ae2` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE120229_HEK293T_Ctrl.txt` | 1,926,396 | `89fa4e8a3c62aa50b28e6cd944ccf47bf9e950a03d26a11a56385e21b2d34a55` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE120229_HEK293T_PCIF1KD.txt` | 1,793,816 | `8592a908b332d3a56ab28148a5681ea73b3d65eb5f3c09e66631ebcf943500d3` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE122744_Lung_Ctrl.txt` | 2,070,589 | `d052f0f05c8745b189c994b6f12c5cd1ac6a7351775d231e00f8f004ec036a7d` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE125803_RSV-A549_36hr.txt` | 7,162,589 | `13d66ba978acd38b15f2d80fd79090adee7424eee98c50d580f370b4158de13c` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE125803_RSV-A549_mock.txt` | 5,490,298 | `eb5e21cea05e965b5caa4eee0592e96789a6e54015e0da2fa4935495d7b16277` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE125803_RSV-Hela_36hr.txt` | 7,263,867 | `4c229c2435a6f7bb143e6cb5b6da364af02089e4da529c8de2a756824f5887a9` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE125803_RSV-Hela_mock.txt` | 6,587,344 | `334da3fa1a0fc1315c4842a3066b47117e66331581ceb11e20689b3a20f9b85a` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE128443_HeLa_Ctrl.txt` | 1,472,609 | `1b8c9adac834c442b3924e776cce425ae82e0fd18aa7fb3f48cffa50d0f58829` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE128443_HeLa_SFPQOE.txt` | 1,373,850 | `81ec50b5470542446c427bb70d559f90c0009e3b2bae003b0d65021968a05303` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE130687_HIV-1-HEK293T_24hr.txt` | 5,746,230 | `4a9e7597dc2790d264bc462e688e093129ec9f9f9b937351952fb17d66a15ec2` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE136139_hMPV-A549_24hr.txt` | 9,382,955 | `d86cbdb41964bcc86a5f66274294e16bcefb2fbff48b3109140ad381ab0770de` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE136139_hMPV-A549_mock.txt` | 8,378,531 | `99a905311c58a739f162dd8b124db889c5988ac7eb92380d1a0f572b2b48ec3f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE136433_A549_Ctrl.txt` | 8,885,238 | `cf32e08228677886a77e1c71cc429068a2e242ffb01da7885230a87f5e9700e9` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE136433_A549_cisplatin.txt` | 10,933,294 | `69c0d7946c751cc68d438d66e10fbc4a381b96c98199c256cb7e9d85982e0686` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE137752_K562_Ctrl.txt` | 2,660,846 | `f7491cf6c1e715635f38cddcba405418b06e8af4ceed10cbe16f46f993abc074` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE164200_HeLa_Ctrl.txt` | 4,006,901 | `9e032a2b3bbb5ccccefac51f0c476cef719036a62acdf9f2877379041d98deaf` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE164200_HeLa_HS-HSATIIIKD.txt` | 4,575,596 | `77477eb5619e3e7a05b17673b9fa520eeb8686507b52b7c300af0c79eedca6fa` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE164200_HeLa_Recovery-HSATIIIKD.txt` | 3,938,842 | `c08f58ae4f6b31a766921be4362bc0b8f260bbfe0cc9f0ee67958dfc56a3e446` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE164200_HeLa_Recovery.txt` | 4,487,738 | `b8df99c3469422604901531bcfcdcd3572968bda3d596d23bd2d67be4867711e` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE164200_HeLa_heatshock.txt` | 2,968,591 | `e3472d2eb17387bb8f1a6e554972aeebe6f377baa7b7898aabf7f1aeb4696583` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE165690_HeLa_Ctrl.txt` | 10,592,862 | `c560ba23d63c93ba8a41d42133857abebb324360a085acef122abaf4376c9b03` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE165690_HeLa_Rapamycin.txt` | 10,772,298 | `b4a2e08602d24e38e9d24066e08c2224855ce29d6a949fc3ff56f53736070d78` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE171472_H322_Ctrl.txt` | 707,260 | `86b30d80c1146c96f24542d1ffe97ab5aef3b5537569e8b19f3a5cfa2609237e` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE171472_H6658_FTO knockdown.txt` | 1,799,538 | `ecbac36006aa567bff09caadb98823dbf88478ebe933b788ded3d02cc6b59802` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE29714_HEK293T_Ctrl.txt` | 11,057,895 | `62773ff7e0feeb24159369bcd55e120e298b6969e8ba3e0fde9dc9b4999164cf` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE37002_HepG2_HGF.txt` | 3,244,161 | `58a7289372e348e02bf400f8234ed9f6246a6f86e9af2b2a27e22184c5f9bbd8` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE37002_HepG2_HS.txt` | 7,918,046 | `2676003395c5d910a279b105c27b3ea13ba4e71a63c687cf8b6093b781066d0f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE37002_HepG2_IFN.txt` | 413,659 | `25e403c7679a865a9b53fddf8de6dacce1efaaf53790b3b5a405fc9d63cc39cf` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE37002_HepG2_UV.txt` | 2,128,825 | `b206adc34b884ea49a314e5918a41ae4e07f07abc0d34e4d540b0f41bcac80a4` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE37003_HepG2_Ctrl.txt` | 18,734,867 | `2d6c60c0b6b72f86fcc15b4d0abff3fcecbf62e833e89416cae9845116745b33` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE46705_HeLa_Ctrl.txt` | 8,993,097 | `348960650174aaeedd234c57a21186c93ae54b34afcdaf54cd658c1f8a5dbf10` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE46705_HeLa_M14KO.txt` | 4,805,218 | `b08373a6f97ad1493da8f80b77e8133bd28ed78126ec4b57b4300e0c117c7b8b` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE46705_HeLa_M3KO.txt` | 5,806,206 | `33b60eea756265ece0f11fb304c081ad26695eecdc51132fd553a9f8132b7443` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE46705_HeLa_WTAPKO.txt` | 3,609,490 | `6c919003ba10dcc8e52175ed4f034e48db767e637021d174f72d33530e71a531` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_Ctrl.txt` | 1,391,385 | `1b9e46be2e008ae48ea5535230ad7fbbc6019edd5f4eb154e04b886d34f60443` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_GFPKO.txt` | 1,149,408 | `ea34700fd366b983c9eab25205058ab3d8511ccffc8b778186c6cf406def2d18` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_KIAA1429KO.txt` | 1,071,654 | `5fa5717be04858a4a31ef8f65a7f90180c2dc1d4a9f2149d9288c7488f320fc0` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_M14KO.txt` | 1,316,718 | `b7ae796d757011c0df5d941406d18385587631425026eb3607e141bd6adf6a49` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_M3KO.txt` | 1,040,018 | `1e8b6230e58e9645eae4feece249832ae6c9a7b81ec41bf26686551d1da5f714` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_M3M14KO.txt` | 1,194,737 | `34ae66d464a1e46c737aa6f2ebf4c701c54c3047f268dd9cb3c2684a6134932f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_A549_WTAPKO.txt` | 815,586 | `e058f19da063a5cf1c14a02ba62e8b31ce5b750a6bc609013eae0ec3a0a94c43` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_HEK293T_Ctrl.txt` | 1,105,175 | `99b8d1f7aa65f9699b6ad3c195c752d9bd0a57b967702fdc93d187a3c894b59c` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_HEK293T_M3KO.txt` | 708,644 | `716fb741754941ec73b3d88a088846e42dbbc97687c5b1088aeb09fc416ee393` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE55572_HEK293T_WTAPKO.txt` | 869,677 | `3bfdf221f43b7520971684dcd98a62177705ba38db89be030274ed8d80e356aa` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE76367_A549_Ctrl.txt` | 4,383,095 | `b15057092ee88ce8ce1c30f8b3ff2cadb821d447ea49da6f63e3f73b49a2339f` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE76367_H1299_Ctrl.txt` | 3,986,170 | `e9cb4c458cbd8d88db6e1dd356f36f47b228fa397df6a2a4fbe4c892de19a075` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE87516_HEK293T_Ctrl.txt` | 8,287,514 | `3f53fe820b51bd86859173fd08785f675bffd8098e246ace5093e0ea792bda62` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE87516_ZIKV-HEK293T_48hr.txt` | 12,521,513 | `ef3de7bb7e9c113e02eb1bfe9267f77c0526962e359ef1c9330678e8b8117714` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE87516_ZIKV-HEK293T_mock.txt` | 4,593,130 | `1131a0ba31b107a0a0687eaebd2d78761b9b5f368c2a3c1a9bea4105cd368690` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE90642_HepG2_Ctrl.txt` | 6,763,204 | `8907a01bacf5da8b4d75f46b52154e1e767ea547b8047f26765911fe6d9c23b4` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE90642_HepG2_METTL14KD.txt` | 6,354,696 | `7fe55153752a4ebc07e603c523a5c025364e594222b704742c40a70bcfffda04` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE90914_HEK293A-TOA_Ctrl.txt` | 9,971,721 | `e348163584768bfd4ff1676165e9d83b8e07329314ed9a1eb88aa39517dfe758` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE90914_HEK293A-TOA_M16KO.txt` | 9,699,120 | `de82ba9883fe2b6ae3939d7074e76c514b8aea4e1dad8ad61fb4990f88f87f26` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_adjacent_patient1.txt` | 8,948,094 | `0bd95f4b55a053a1df61376ebe3a3be5a9a5ef527699f27fda993c3f5a11057e` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_adjacent_patient2.txt` | 22,640,897 | `350fb1cc554b2b0540a0209d6333f102f5173d73f51bbdc967d6d0037d0db38c` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_adjacent_patient3.txt` | 15,933,493 | `91997c7d29654d10e510e7a8381c0c4e3f04875062bf6d503317c9e049a4b9f5` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_adjacent_patient4.txt` | 19,267,601 | `eb663fc64ef35e426d7ef517d84bfe9b718106febf5a683f975b865cb5737c3d` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_tumor_patient1.txt` | 5,001,266 | `90f63718ca79323d91337e0417207c0fd8dde62b716ba45036c6ab1a13ae52bb` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_tumor_patient3.txt` | 17,727,489 | `50138e6160ea2c17e1f3b2834e01141c05e6adf408e76ed7207a8256b8f29c99` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_MeRIP_peaks_cond_GSE93911_endometrial_tumor_patient4.txt` | 13,675,097 | `7fda8b0d91915ca76ecc455982a1bad53d95521b743cfdf344b802b1dbbb251e` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6A-Atlas2_hg38_CL_Tech.txt.gz` | 20,246,265 | `0bf62f1985649e0708f9f5605b7c710844af6e0bef86ac9f85abdca8e83cea93` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6aatlas_anno_info.json` | 37,043 | `654826e80b370b2c1e520bbd6b6c26035aaf40f625838eb0176900fd1455ddd1` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6aatlas_count_info.json` | 7,355 | `659f702cd0ff08194f9fb1161167e7f47380f45869a803a15ffe7431d0ba2b14` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |
| `data/raw/m6a/m6aatlas_merip_conditions_human.json` | 102,702 | `d28c520d43d97e61f71a118f4c4bcf4d27491a6847a2f509d0a1e587825e1d07` | http://www.rnamd.org/m6a（m6A-Atlas v2.0） |

## 三、冻结完成确认

- 登记文件总数：**149**（含方案文档）
- 全部输入自此只读；任何新增/替换输入须追加本日志并注明日期与理由。
方案v1.1数据冻结更新（附录B填入+修订#3登记）后哈希重算于2026-07-23

---

## 追加段：GEO meRIP 正交验证层下载（2026-07-22，依据 appendixB_GEO_meRIP_cohorts.md 冻结清单）

存放：`data/raw/geo_merip/`。仅处理后数据（峰表/counts/BED/GLORI 表），未下载任何原始 fastq。GEO 补充文件页与 filelist.txt **均不提供 MD5**（仅文件大小），故记录"URL + 页面标称大小 + 本地实算 MD5"三级校验；本地 MD5 清单另存 `data/freeze/_sha_manifest_geo_merip.txt`。

### GSE196429（结直肠，6 对）✅
- URL 模式：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196429/suppl/{file}`
- 12 个每样本峰 xlsx（T1–6/N1–6 IPVST/N input_peak），页面标称 1.9–13.1 MB，实下合计 59.6 MB；列结构：seqnames/start/end/width/geneId/transcriptId/distanceToTSS/geneName/Description/GO（exomePeak 风格，已抽查 T1）
- 样本分组：`GSE196429_samples.tsv`（24 GSM = 6 对 × IP/input，标题如 "N59903, IP"，N/T 编号对应 6 名患者）

### GSE179657（肺 NSCLC，7 对）✅
- `…/GSE179nnn/GSE179657/suppl/GSE179657_RAW.tar`，标称 561,674,240 B，实下一致；tar 内 31 项（N1–7/T1–7 的 .bw + MACS_peaks.txt.gz，H1299 细胞系 2 bw + 1 peaks）
- 样本分组：`GSE179657_samples.tsv`（16 GSM：Normal tissue1–7 / Tumor tissue1–7 / H1299）

### GSE281749（膀胱 UCB，9 对，GLORI 单碱基）✅
- `GSE281749_GLORI_totalm6A.FDR.tar.gz` 70,024,308 B（21 个 CSV：9 Tumoral + 9 Paratumoral + 3 HEK）
- `GSE281749_RAW.tar` 标称 128,512,000 B，实下一致（39 个 per-sample GLORI_totalm6AFDR.csv.gz）
- 样本分组：`GSE281749_samples.tsv`（39 GSM：Tumoral1–9 / Paratumoral1–9 / 细胞系）

### GSE179907（胰腺 PDAC，77 例）✅
- `…/GSE179nnn/GSE179907/suppl/GSE179907_RAW.tar` 标称 15,349,760 B，实下一致；tar 内 154 个 raw_count.txt.gz（53 tumor + 24 normal × INPUT/IP，编号 A_1–A_58，部分患者有 tumor+normal 配对、部分仅 tumor）
- 样本分组：`GSE179907_samples.tsv`（154 GSM，标题含 tumor/normal 与 INPUT/IP 标记）

### GSE120860（肝 HCC，患者组织部分）✅
- 16 个患者峰 BED：`…/GSE120nnn/GSE120860/suppl/GSE120860_{patient.1–4, 0204.2/4/5/13}{T,P}.bed.gz`，gzip -t 全过（872 B–212 KB；0204.2P/4P 峰极少，为原始提交面貌，如实保留）
- 样本分组：`GSE120860_samples.tsv`（36 GSM：#1–#8 Tumor/Paratumor × input/IP + SMMC7721 细胞系）→ 患者 8 对
- 未下载：7721-Hx/Nx（细胞系，Atlas 已收录且本项目已有其峰数据）

### 失败/异常
- GSE196429 首批 4 个 xlsx 因 FTP 传输慢中断（N2/N4 不完整），已用 `-C -` 断点续传补齐，最终 12/12 完整（大小与页面标称一致）。
- 其余文件均一次下载成功，字节数与 GEO 标称完全一致；无访问失败条目。

## 四、冻结后追加登记（2026-07-23，第二轮）

| 事项 | 内容 |
|---|---|
| 新增输入 | `data/raw/pancan/cnv/TCGA-*.gene-level_ascat3.tsv.gz`（33 个，SNP6-ASCAT 基因级整数拷贝） |
| 原因 | 首轮登记的 ascat-ngs（WXS-ASCAT）实测多癌种样本覆盖极差（BLCA 12、COAD 23、UCEC 7、THCA 13、LUAD 2 例）；ascat3 覆盖完整（UCEC 518/COAD 422/THCA 493/LUAD 503 等）。CNV 整合统一改用 ascat3，clip(CN−2,−2,2) 公式不变（修订#3 精神一致：阈值化数值来自确定性映射） |
| 哈希 | 见 `data/freeze/_sha_manifest_cnv_ascat3.txt`（33 项） |
| 原 ascat-ngs 文件 | 保留未删，仅不再作为分析输入 |
方案哈希因登记修订#4重算（2026-07-23），见sha256旁证文件
方案哈希因登记修订#5（post-hoc分解检验，2026-07-24）重算
