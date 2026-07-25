# 附录B：GEO 肿瘤 meRIP-seq/m6A-seq 队列清单（数据冻结版）

- **冻结日期**：2026-07-22（检索与核实同日完成）
- **用途**：预注册方案 §1.6 第 3 层（正交验证层），复核模块 C/D 的 top 发现
- **纳入标准（§1.6 冻结）**：人源肿瘤组织或肿瘤类器官；meRIP-seq/m6A-seq 原始或处理后数据公开；样本量 ≥6 对（肿瘤 vs 癌旁）或 ≥10 例；有对应表达数据优先
- **冻结声明**：本清单按纳入标准执行，未以结果为导向增删

---

## 1. 检索式与检索日期（预注册要求记录）

- 检索库：NCBI GEO（`db=gds`，eutils esearch/esummary + GEO Accession Display 页面逐一核实）
- 检索日期：**2026-07-22**
- 检索式 R1（宽式，初检）：
  `("m6A" OR "methylated RNA immunoprecipitation" OR "MeRIP") AND ("cancer" OR "tumor" OR "carcinoma") AND "Homo sapiens"[Organism] AND gse[Filter]` → **786 命中**（过宽，含大量细胞系/机制研究）
- 检索式 R2（标题限定，迭代优化后作为正式筛选入口）：
  `("m6A-seq"[Title] OR "MeRIP-seq"[Title] OR "MeRIP seq"[Title] OR "methylated RNA immunoprecipitation"[Title] OR "m6A"[Title]) AND ("cancer"[Title] OR "tumor"[Title] OR "tumour"[Title] OR "carcinoma"[Title]) AND "Homo sapiens"[Organism] AND gse[Filter]` → **186 命中**（UID 清单与 esummary 存 `data/freeze/_esummary_186.json` / `_esummary_rows.json`）

## 2. 筛选流程（PRISMA 式数字）

| 步骤 | 剩余 |
|---|---|
| R2 命中 | 186 |
| 样本量初筛（GSE 总样本数 ≥10，esummary `n_samples`） | 108 |
| 标题/摘要初筛：疑似组织/类器官队列且含 meRIP/m6A-seq（剔除明显细胞系机制研究、非 m6A 修饰如 m1A/m5C/m7G） | 25 |
| GEO 页面逐一核实（Overall design / Samples / 平台 / 附件；GSE117299 另核家族 SOFT 全文样本清单） | 核实 17 个 |
| **最终纳入** | **7** |

---

## 3. 纳入清单（7 个队列，全部经 GEO 页面核实）

| # | GSE | 癌种 | 样本构成（组织部分） | 数据类型 | 表达数据 | PMID | m6A-Atlas v2.0 收录 |
|---|---|---|---|---|---|---|---|
| 1 | **GSE179042** | 结直肠（colon） | 10 对 肿瘤+癌旁（40 GSM = 10对×IP/input） | MeRIP-seq（NovaSeq 6000）；有处理后峰表 | 有（FPKM xlsx） | 34307389 | ✅ 已收录（Colon;cancer / Colon;para-carcinoma），**可复用已下载峰数据** |
| 2 | **GSE196429** | 结直肠 | 6 对 肿瘤+癌旁（24 GSM：T1–6/N1–6×IP/input） | MeRIP-seq（NovaSeq 6000）；每样本处理后峰 xlsx | input 可作表达 | 无（GEO 未挂） | ❌ 未收录 |
| 3 | **GSE120860** | 肝（HCC） | 患者组织约 7–8 对 肿瘤+癌旁（patient.1–4 与 0204.2/4/5/13 的 T/P 峰文件；另含 SMMC7721 细胞系） | MeRIP-seq（HiSeq 4000）；处理后 BED 峰 | 未见独立表达附件 | 31735169 | ⚠️ 部分收录（仅 SMMC7721 细胞系条件；组织部分未被 Atlas 收录，不可直接复用） |
| 4 | **GSE179657** | 肺（NSCLC） | 7 对 肺癌+配对正常（另含 H1299 细胞系） | meRIP-seq（HiSeq 3000）；处理后 BW/TXT | 同研究 SuperSeries GSE179659 含 RNA-seq | 36448247 | ❌ 未收录 |
| 5 | **GSE119168** | 卵巢（HGSC） | 6 例网膜转移肿瘤 + 7 例正常输卵管（26 GSM = 13 例×IP/input） | MeRIP-seq（NextSeq 500）；处理后差异峰+counts | 有（readCounts.tsv） | 31870409 | ✅ 已收录（13 个 ovary 条件），**可复用（峰数据在 Atlas API 可拉取；本项目尚未下载该 GSE）** |
| 6 | **GSE281749** | 膀胱（UCB） | 9 对 肿瘤+瘤旁（GLORI；39 GSM 含 T24/RT4/UM-UC-3/HEK293T 细胞系） | **m6A-seq（GLORI，单碱基）**；处理后 GLORI m6A 表 | 有（姊妹系列 GSE281750 的 9 对 RNA-seq counts） | 41872550 | ❌ 未收录（2024 年提交） |
| 7 | **GSE179907** | 胰腺（PDAC） | 53 肿瘤 + 24 正常 = 77 例组织（154 GSM） | m6A-seq；**仅处理后数据**（raw counts，原始数据存 GSA） | 处理后 counts 即含 | 无（GEO 未挂） | ❌ 未收录 |

覆盖癌种方向：结直肠 ×2、肝 ×1、肺 ×1（预注册点名的三个方向全部覆盖），另卵巢/膀胱/胰腺。

## 4. 排除清单（GEO 页面/附件已核实）

| GSE | 方向 | 排除理由（核实依据） |
|---|---|---|
| GSE93911 | 子宫内膜 | 组织部分仅 4 对（tumor_patient1–4 + adjacent_patient1–4）+ HEC-1-A 细胞系；**<6 对且 <10 例**。注：已被 Atlas 收录（12 条件），本项目已下载其峰数据，可作补充参考但不计入正交验证队列 |
| GSE271081 | 结直肠 | 仅 4 原发 + 4 肝转移、无癌旁；<10 例 |
| GSE208023 | 卵巢 | 3 转移 + 3 原位 = 6 例；<10 |
| GSE196748 | 卵巢（EOC） | 3 EOC + 3 子宫内膜异位 = 6 例；<10 |
| GSE271997 | 肝（MASH-HCC） | 5 对 <6 对；且平台为 Arraystar circRNA 表观转录组**芯片**（非测序） |
| GSE176348 | 肺（LUAD） | 6 对但平台为 Arraystar m6A **芯片**（非 meRIP-seq/m6A-seq） |
| GSE289147 | 肾（RCC） | Arraystar m6A-lncRNA **芯片**（非测序） |
| GSE161304 | 前列腺 | 全部细胞系（LNCaP/RWPE miCLIP 等），无组织 |
| GSE137258 | 乳腺 | 全部细胞系（HMEC/MCF7/MDA/LM2/SKBR3）+ 异种移植，无患者组织队列 |
| GSE228558 | 肾（HLRCC） | 患者来源**细胞系** m6A-IP，非组织 |
| GSE150310 | 结直肠 | 子系列为细胞系 RIP-seq/RNA-seq（F. nucleatum 机制研究），无组织队列 |
| GSE117299 | 肺 | 家族 SOFT 全文核实：肺肿瘤 meRIP 仅 4 例（lungcancer1–4）、无癌旁，其余为 HeLa；**<10 例** |
| GSE200794 / GSE200792 | 鼻咽（NPC） | 4 对组织；<6 对且 <10 例 |
| GSE240438 | 结直肠 | 标题即结肠癌细胞系表观转录组（无组织） |
| GSE179881 | 胰腺 | 胰腺癌细胞（标题），细胞系 |
| GSE53370 | 乳腺 | m**5C** MeRIP（非 m6A） |
| GSE221398 / GSE195637 | 口腔/泛癌 | m**7G** / m**1A**（非 m6A，标题级排除） |

## 5. 待核实 / 访问失败

- **无**。计划核实的 17 个条目（16 个 GEO Accession 页面 + GSE117299 家族 SOFT 全文）全部访问成功并完成判定。
- 标题/摘要级初筛排除的其余 83 个 GSE（108 − 25）未逐页核实；如需扩大候选池，应对 R1（786 命中）做二次标题挖掘，属冻结后增补，须走附录 C 修订流程。

## 6. 与 m6A-Atlas v2.0 重合映射（对照 `data/raw/m6a/m6aatlas_merip_conditions_human.json`）

| GSE | Atlas 收录 | 说明 |
|---|---|---|
| GSE179042 | ✅ Colon;cancer、Colon;para-carcinoma | 本项目已下载两条件峰数据（`m6A-Atlas2_MeRIP_peaks_Colon.txt`），正交验证可直接复用 |
| GSE119168 | ✅ 13 个 ovary 条件（含 omental_tumor 与正常） | Atlas 已收录；如需复用可经 API 按 ConditionID 拉取（本项目尚未下载） |
| GSE120860 | ⚠️ 仅 SMMC7721;Ctrl | 组织部分（患者 T/P）未被 Atlas 收录，需从 GEO 原始/处理后数据自建 |
| GSE93911（未纳入） | ✅ 12 条件 | 虽因样本量未纳入正交层，已下载峰数据可作描述性参考 |
| GSE196429 / GSE179657 / GSE281749 / GSE179907 | ❌ | 均为 Atlas 未收录的独立队列，正交验证价值最高，需从 GEO 获取 |

## 7. 执行备注

- 中间证据文件：`data/freeze/_esummary_186.json`（186 条 esummary 原始 JSON）、`data/freeze/_esummary_rows.json`（解析表）、`data/freeze/_gse117299_family.soft.gz`（GSE117299 家族 SOFT，用于肺肿瘤样本数判定）。
- 本文件冻结后只读；任何增删走预注册附录 C 修订流程。
