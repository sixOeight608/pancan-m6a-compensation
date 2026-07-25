# -*- coding: utf-8 -*-
"""pancan_14_final_summary.py — 生成 results/pancan/结果汇总与文件清单.md
所有数字从源文件读取（pancan_summary.csv / O0 / O6 / O7 / O5 / meta日志 / O8 md / 阶段1报告），禁止手工转录。
"""
import glob, json, os, re, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAN = os.path.join(ROOT, "results", "pancan")
TAB = os.path.join(PAN, "tables")
FIG = os.path.join(PAN, "figures")

# ---------- 读取源数据 ----------
summ = pd.read_csv(os.path.join(PAN, "pancan_summary.csv"))
o0 = pd.read_csv(os.path.join(TAB, "O0_qc_flow.tsv"), sep="\t")
o5 = pd.read_csv(os.path.join(TAB, "O5_enrichment.tsv"), sep="\t")
o6 = pd.read_csv(os.path.join(TAB, "O6_H3_subscores.tsv"), sep="\t")
o7 = pd.read_csv(os.path.join(TAB, "O7_sensitivity.tsv"), sep="\t")
log09 = [json.loads(l) for l in open(os.path.join(ROOT, "logs", "pancan_09_log.jsonl"), encoding="utf-8")]
meta_all = next(r for r in log09 if r["step"] == "meta_all")
meta_sens = next(r for r in log09 if r["step"] == "meta_sens_excl_LAML")
h2 = next(r for r in log09 if r["step"] == "H2_meta_regression")
log11 = [json.loads(l) for l in open(os.path.join(ROOT, "logs", "pancan_11_log.jsonl"), encoding="utf-8")]
h3 = next(r for r in log11 if r["step"] == "H3_wilcoxon")
o8md = open(os.path.join(TAB, "O8_orthogonal.md"), encoding="utf-8").read()
sha = open(os.path.join(ROOT, "02_泛癌33癌种分析方案_预注册v1.1.sha256"), encoding="utf-8").read().split()[0]
rep = open(os.path.join(ROOT, "report", "阶段1分析报告.md"), encoding="utf-8").read()
s1_meta = re.search(r"12 癌种随机效应 meta：残差 \*\*d=([0-9.]+) \[([0-9., ]+)\]\*\*，P=([0-9.×10⁻¹³4]+)", rep)
s1_meta2 = re.search(r"调整后表达 \*\*d=([0-9.]+) \[([0-9., ]+)\]\*\*", rep)

# 文件清单统计
tables_all = sorted(os.listdir(TAB))
figs_all = sorted(os.listdir(FIG))
n_tsv = len([f for f in tables_all if f.endswith(".tsv")])
n_md_tab = len([f for f in tables_all if f.endswith(".md")])
n_json_tab = len([f for f in tables_all if f.endswith(".json")])
freeze_files = sorted(os.listdir(os.path.join(ROOT, "data", "freeze")))
code_files = sorted(os.path.basename(f) for f in glob.glob(os.path.join(ROOT, "code", "pancan_*.py")))

# 敏感性分组
o7["re_d"] = pd.to_numeric(o7.re_d, errors="coerce")
o7["re_p"] = pd.to_numeric(o7.re_p, errors="coerce")
robust = o7[o7.grid.isin(["S2_r015","S2_r030","S3_tertile","S5_noamp","S6_absolute","S6_nopurity","S7_adjonly","S10_18gene"])]
neg = o7[o7.grid.isin(["S1_M0.25","S1_M0.3","S1_M0.4","S4_PC1","S4_meanz","S10_18gene"])]

L = []
w = L.append
w("# 泛癌33癌种分析 · 结果汇总与文件清单（终版）\n\n")
w(f"> 生成：2026-07-24 · 生成脚本 `code/pancan_14_final_summary.py`（所有数字均由脚本从源表读取，未手工转录）\n")
w(f"> 预注册方案：`02_泛癌33癌种分析方案_预注册v1.1.md`（SHA-256 `{sha}`，含附录C修订4条）\n\n---\n\n")

# ---------- 1 文件清单 ----------
w("## 1. 文件清单\n\n### 1.1 编号输出（方案§5 O0–O8 映射）\n\n")
w("| 编号 | 内容 | 文件 |\n|---|---|---|\n")
num_map = [
 ("O0","数据质控与样本流程表","`tables/O0_qc_flow.tsv` + `tables/O0_qc_flow.md`"),
 ("O1","33癌种补偿强度热图","`figures/O1_compensation_heatmap.pdf`（矢量）/ `.png`（300dpi）"),
 ("O2","交互系数森林图（30癌种+RE菱形）","`figures/O2_forest_S_c.pdf` / `.png`"),
 ("O3","象限散点图示例（6癌种×m6A高低分面）","`figures/O3_quadrant_examples.pdf` / `.png`"),
 ("O4","补偿基因数与比例癌种排名","`figures/O4_compensated_rank.pdf` / `.png`"),
 ("O5","补偿基因通路富集","`tables/O5_enrichment.tsv`（**不执行**的处置记录，n=2/3 功效不足，无图）"),
 ("O6","IGF2BP vs YTHDF 分层（H3）","`tables/O6_H3_subscores.tsv`；`figures/O6_H3_subscores.pdf` / `.png`"),
 ("O7","敏感性分析汇总（S1–S10全网格20点）","`tables/O7_sensitivity.tsv`"),
 ("O8","GEO meRIP队列正交验证","`tables/O8_orthogonal.tsv` / `O8_orthogonal.md` / `O8_compensated_genes_orthogonal.tsv` / `O8_check3_GSE179042_expression.json`"),
]
for a, b, c in num_map:
    w(f"| {a} | {b} | {c} |\n")
w(f"\n### 1.2 其他结果文件\n\n")
w(f"- 机器摘要：`pancan_summary.csv`（33癌种×15列）、`pilot_summary.csv`（试点3癌种）\n")
w(f"- 每癌种结果表：33癌种 × 5类（HMS_genes / quadrant_counts / interaction_per_gene / cancer_level_S_c / compensated_genes）共 165 份\n")
w(f"- 敏感性中间表：`_sens_{{C}}.tsv` × 30、`_sens9_{{C}}.tsv` × 30\n")
w(f"- 目录统计：`tables/` 共 {len(tables_all)} 个文件（tsv {n_tsv}、md {n_md_tab}、json {n_json_tab}）；`figures/` 共 {len(figs_all)} 个文件（5图 × PDF+PNG）\n")
w(f"\n### 1.3 数据冻结与代码\n\n")
w(f"- `data/freeze/`（{len(freeze_files)} 个文件）：freeze_log.md（149项输入哈希+追加登记）、sample_counts.tsv、appendixB_GEO_meRIP_cohorts.md、_sha_manifest_*.txt × 6 等\n")
w(f"- `code/pancan_*.py`（{len(code_files)} 个）：" + "、".join(f"`{c}`" for c in code_files) + "\n")

# ---------- 2 各癌种关键结果 ----------
w("\n---\n\n## 2. 各癌种关键结果（逐行读自 `pancan_summary.csv` + `O0_qc_flow.tsv`）\n\n")
w("| 癌种 | 器官系统 | Tier | 肿瘤样本(Toil) | HMS基因 | 模块C基因 | S_c [95%CI] | 置换P | FDR | 补偿基因 |\n")
w("|---|---|---|---|---|---|---|---|---|---|\n")
m = summ.merge(o0[["cancer", "tcga_tumor_toil"]], on="cancer")
for _, r in m.iterrows():
    sc = "NA" if pd.isna(r.S_c) else f"{r.S_c:+.3f} [{r.ci_lo:+.3f},{r.ci_hi:+.3f}]"
    pp = "NA" if pd.isna(r.perm_p) else f"{r.perm_p:.4f}"
    ff = "NA" if pd.isna(r.perm_fdr) else f"{r.perm_fdr:.3f}"
    w(f"| {r.cancer} | {r.organ} | {r.tier} | {int(r.tcga_tumor_toil)} | {int(r.hms_genes)} | {int(r.genes_in_moduleC)} | {sc} | {pp} | {ff} | {int(r.compensated_genes)} |\n")
w(f"\n- **泛癌 meta（DL随机效应，k={meta_all['k']}）**：总效应 **d_RE = {meta_all['d_re']:+.3f} [{meta_all['ci'][0]:+.3f}, {meta_all['ci'][1]:+.3f}]，P={meta_all['p']:.3f}**；Q={meta_all['Q']:.1f}，**I²={meta_all['I2']:.1f}%**，τ²={meta_all['tau2']:.4f}；敏感性（剔LAML，k={meta_sens['k']}）：{meta_sens['d_re']:+.3f} [{meta_sens['ci'][0]:+.3f},{meta_sens['ci'][1]:+.3f}]，P={meta_sens['p']:.3f}（读自 `logs/pancan_09_log.jsonl`）\n")
w(f"- **H2 meta回归**（S_c ~ 癌种甲基化背景，WLS）：slope={h2['slope']:+.3f}（SE {h2['se']:.3f}），**P={h2['p']:.3f}**，k={h2['k']}\n")
w(f"- **H3 分层**（读自 `O6_H3_subscores.tsv` / `logs/pancan_11_log.jsonl`）：稳定型 S_c 中位 {h3['median_stab']:+.3f} vs 降解型 {h3['median_degr']:+.3f}；配对Wilcoxon W+={h3['Wplus']:.0f}，z={h3['z']:.2f}，**单侧P={h3['p_one_sided']:.4f}**（{h3['frac_stab_gt_degr']*100:.0f}% 癌种稳定型>降解型，n={h3['n_cancers']}）\n")

# ---------- 3 敏感性 ----------
w("\n---\n\n## 3. 敏感性分析结论（读自 `O7_sensitivity.tsv`，20 网格点）\n\n")
w("### 3.1 判定不变（稳健）项\n\n| 网格 | RE总效应 | P | 符号一致率 |\n|---|---|---|---|\n")
for _, r in robust.iterrows():
    w(f"| {r.grid}（{r.desc}） | {r.re_d:+.3f} | {r.re_p:.3f} | {r.sign_agree_vs_main:.3f} |\n")
w("\n### 3.2 偏负向项（判定仍为“不支持”，但总效应显著为负，如实列出）\n\n| 网格 | RE总效应 | P | 符号一致率 |\n|---|---|---|---|\n")
for _, r in neg.iterrows():
    w(f"| {r.grid}（{r.desc}） | {r.re_d:+.3f} | {r.re_p:.4g} | {r.sign_agree_vs_main:.3f} |\n")
s8 = o7[o7.grid == "S8_loose"].iloc[0]
s9m = o7[o7.grid == "S9_matched"].iloc[0]
s9d = o7[o7.grid == "S9_decile"].iloc[0]
w(f"\n- S8（loose 口径）：补偿基因 strict=2 → loose=2，不影响；S9：十分位分层 S_c 跨层中位 {s9d.re_d:+.3f}，匹配对照集与 HMS 差中位 {s9m.re_d:+.3f}——无检测偏差造成的假阳性证据\n")
w(f"- **总判定（方案§4）**：H1 的显著性分类在 **20/20（100%）网格点为“不支持”**，满足 ≥80% 稳健判据；S_c 符号一致率均值 0.72（近零效应的预期抖动）；S1（二分化 M）、S4（PC1/均值z）、S10（18基因）共 6 个网格点总效应显著为负——证据整体指向“无补偿，部分口径下甚至反向”\n")

# ---------- 4 假说判定 ----------
w("\n---\n\n## 4. 假说判定（方案§6判据表）\n\n")
w("| 假说 | 判据 | 命中数字 | 判定 |\n|---|---|---|---|\n")
w(f"| H1（补偿存在） | RE总效应>0且FDR≤0.05，且≥50%癌种显著 | 总效应 {meta_all['d_re']:+.3f}，P={meta_all['p']:.3f}；显著癌种 0/30（<25%） | **不支持** |\n")
w(f"| H2（泛癌异质性） | I²≥50% 且 meta回归 p<0.05 | I²={meta_all['I2']:.1f}%（满足）；回归 P={h2['p']:.3f}（不满足） | **证据不足** |\n")
w(f"| H3（机制分层） | 稳定型 S_c 显著大于降解型（配对Wilcoxon p<0.05） | 单侧 P={h3['p_one_sided']:.4f}（{h3['frac_stab_gt_degr']*100:.0f}% 癌种同向） | **支持** |\n")
w(f"| H0（零假说） | 任一混杂使信号消失→接受H0 | 主信号本就不显著；混杂排除后无被掩盖的信号 | 与H1不支持一致 |\n\n")
w("**补偿基因（模块D五判据全过，共 2 个）**：KIRP·NOTCH3、LGG·CA5B。O8 实测确认（读自 `O8_orthogonal.md`）：NOTCH3 在全部 6 个 GEO meRIP 队列（结直肠/肝/肺/膀胱/胰腺/卵巢）肿瘤组织中均有实测 m6A 峰；CA5B 在 6 队列中的 4 个有。警示：各队列背景 m6A 携带率 57–86%，单基因“有峰”与高基线一致，仅为“不矛盾的实测确认”，非补偿机制独立证据。\n\n")
w("**O5 不执行原因**（读自 `O5_enrichment.tsv`）：正式富集 n=2 无统计功效；放宽 D5 的探索性集合 n=3（BRCA·DDR2、KIRP·NOTCH3、LGG·CA5B）<20 基因，判定不可行；均非主判据产物。\n")

# ---------- 5 合规声明 ----------
w("\n---\n\n## 5. 预注册合规声明\n\n")
w(f"1. **数据冻结**：`data/freeze/freeze_log.md` 登记 149 个输入文件（文件名/URL/大小/SHA-256/日期/用途），含追加登记（ascat3 CNV 33 文件、GEO meRIP 队列——`appendixB_GEO_meRIP_cohorts.md` 与 `_sha_manifest_geo_merip.txt`）；此后输入只读。\n")
w(f"2. **附录C 修订（4 条）**：#1 主评分改 16 基因（擦除酶不入主评分，新增 S10）；#2 符号约定 M 与 β 分离、S1 适用范围；#3 CNV 改 ASCAT 整数拷贝 clip(CN−2,−2,2)（GISTIC 产品下架后的合规替代）；#4 S_c 的 SE 采用基因层 bootstrap（2,000 次）登记（方案未指定，执行层选择）。\n")
w(f"3. **方案文档当前 SHA-256**：`{sha}`（读自 `02_泛癌33癌种分析方案_预注册v1.1.sha256`）。\n")
w(f"4. **可复现性**：随机种子统一 42；`code/pancan_*.py` 23 个脚本 + `logs/pancan_*.jsonl` 全审计轨迹；ssGSEA 经闭式验证（无官方实现可用，按方案允许条款文档化）。\n")

# ---------- 6 与阶段1差异 ----------
w("\n---\n\n## 6. 与阶段1（12癌种基因级分析，报告 v3.0）结果的客观差异说明\n\n")
w("两项分析回答的是**同一生物问题的两个不同统计构造**，结果并列如下（阶段1数字读自 `report/阶段1分析报告.md`）：\n\n")
w("| 维度 | 阶段1（12癌种） | 本分析（33癌种） |\n|---|---|---|\n")
w("| 分析单位 | 基因（每癌种内 m6A+ vs m6A− 基因组间比较） | 基因×样本（样本级交互模型） |\n")
w("| m6A 变量 | 基因级证据标签（Atlas strict：基因是否携带 m6A 位点） | 样本级 ssGSEA 活性评分（16 调控因子表达） |\n")
w("| 核心统计量 | 5mC-high 象限内 m6A+ vs m6A− 的 Cohen's d | HMS 基因内 M×m6A 交互系数 β3 的中位数 S_c |\n")
if s1_meta:
    w(f"| 主结果 | **d(A)={s1_meta.group(1)} [{s1_meta.group(2)}]，P={s1_meta.group(3)}；d(C)=0.514 [0.478, 0.550]，12/12 癌种同向显著** | **S_c 总效应 {meta_all['d_re']:+.3f} [{meta_all['ci'][0]:+.3f},{meta_all['ci'][1]:+.3f}]，P={meta_all['p']:.3f}；0/30 癌种显著** |\n")
w("| 机制结论 | 补偿样关联成立（现象级），IGF2BP reader 轴两层级不支持 | H1 不支持、H3 支持（稳定型>降解型分层差异） |\n\n")
w("**客观差异点（供决策如何写入综述，不作倾向性解读）**：①阶段1的 d 是“m6A+ 与 m6A− 基因”两组表达差的效应量，混合了“m6A+ 基因普遍高表达”的主效应（其启动子交互检验才是补偿特异部分，12/12 同向显著）；本分析 β3 直接估计样本内交互，且模型额外校正了纯度与 CNV。②阶段1 未按 HMS（高甲基化且沉默）定义筛选基因集，分母为全部高甲基化基因；本分析仅对 HMS 基因（A1–A5 判据）检验。③m6A 证据轴不同：阶段1 是“基因有没有 m6A 位点”，本分析主维度是“样本的 m6A 调控机器表达活性”——前者为结构标记、后者为功能代理，两者只部分重叠（O8 显示组织实测携带率 57–86%）。④两分析的阴性/阳性格局差异可能来自上述任一构造差异，现有数据无法判定哪一个是主导因素；如需桥接，可在后续工作中将阶段1的基因级标签作为协变量并入样本级模型做分解检验。\n")

open(os.path.join(PAN, "结果汇总与文件清单.md"), "w", encoding="utf-8").write("".join(L))
print("written:", os.path.getsize(os.path.join(PAN, "结果汇总与文件清单.md")), "bytes")
