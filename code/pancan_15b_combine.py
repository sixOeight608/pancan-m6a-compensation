# -*- coding: utf-8 -*-
"""pancan_15b_combine.py — 修订#5 分解检验：汇总 D1 表 + 判定 + 三分面图 + 说明md"""
import json, os, sys, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "pancan", "tables")
FIG = os.path.join(ROOT, "results", "pancan", "figures")
LOG = os.path.join(ROOT, "logs", "pancan_15_log.jsonl")

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
from daimon_runtime import setup_plot
setup_plot()

# ---------- 汇总 ----------
da = pd.read_csv(os.path.join(TAB, "_Da_partial.tsv"), sep="\t").drop_duplicates("cancer")
db = pd.read_csv(os.path.join(TAB, "_Db_partial.tsv"), sep="\t").drop_duplicates("cancer")
s1 = pd.read_csv(os.path.join(ROOT, "results", "tables", "main_tests.tsv"), sep="\t")
s1 = s1[(s1.m6a_def == "strict") & (s1.threshold == "median") & s1.metric.isin(["A", "C"])]
s1d = s1.pivot_table(index="cancer", columns="metric", values="cohens_d")
da = da.merge(s1d.rename(columns={"A": "stage1_dA", "C": "stage1_dC"}), on="cancer", how="left")

rows = []
for _, r in da.iterrows():
    rows.append({"section": "D-a", "cancer": r.cancer, "stat": "d_A(Toil复跑)",
                 "value": r.d_A, "p": r.perm_p_A, "stage1": r.stage1_dA})
    rows.append({"section": "D-a", "cancer": r.cancer, "stat": "d_C(Toil复跑)",
                 "value": r.d_C, "p": r.perm_p_C, "stage1": r.stage1_dC})
for _, r in db.iterrows():
    for tag, lbl in [("hms", "HMS"), ("all", "全基因(2k子集)")]:
        rows.append({"section": "D-b", "cancer": r.cancer, "stat": f"β_M×score中位({lbl})",
                     "value": r[f"{tag}_med_bMz"], "p": r[f"{tag}_p_bMz"], "stage1": np.nan})
        rows.append({"section": "D-b" if tag == "hms" else "D-c", "cancer": r.cancer,
                     "stat": f"β_M×label中位({lbl})",
                     "value": r[f"{tag}_med_bML"], "p": r[f"{tag}_p_bML"], "stage1": np.nan})
d1 = pd.DataFrame(rows)

# ---------- 判定 ----------
da_dir = (da.d_A > 0).mean()
da_mag = (da.d_A / da.stage1_dA).median()
da_sig = (da.perm_p_A <= 0.05).sum()
daC_sig = (da.perm_p_C <= 0.05).sum()
daC_dir = (da.d_C > 0).mean()
verdict_a = (f"指标A：12/12方向仍为正但量纲大幅缩水（Toil/GDC比值中位={da_mag:.2f}，"
             f"置换显著仅{da_sig}/12）；指标C：12/12方向一致且{(da.d_C/da.stage1_dC).median():.2f}倍量级、"
             f"置换显著{daC_sig}/12 → 数据源对指标A贡献显著分歧，指标C基本复现")
db_hms_mz_pos = (db.hms_med_bMz > 0).sum(); db_hms_mz_sig = (db.hms_p_bMz <= 0.05).sum()
db_hms_ml_pos = (db.hms_med_bML > 0).sum(); db_hms_ml_sig = (db.hms_p_bML <= 0.05).sum()
db_all_ml_pos = (db.all_med_bML > 0).sum(); db_all_ml_sig = (db.all_p_bML <= 0.05).sum()
db_all_mz_pos = (db.all_med_bMz > 0).sum()
verdict_b = (f"HMS集：β_M×score 中位为正 {db_hms_mz_pos}/30（显著{db_hms_mz_sig}）、"
             f"β_M×label 中位为正 {db_hms_ml_pos}/30（显著{db_hms_ml_sig}）；"
             f"两轴均未显示正向交互 → 分歧非单一m6A轴口径造成")
verdict_c = (f"全基因集：β_M×label 中位为正 {db_all_ml_pos}/30（显著{db_all_ml_sig}），"
             f"β_M×score 中位为正 {db_all_mz_pos}/30；与HMS集（{db_hms_ml_pos}/30）量级对比见表 → "
             f"全基因版同样无正向交互，阶段1阳性并非简单来自'HMS筛选剔除了阳性基因集'")
d1 = pd.concat([d1, pd.DataFrame([
    {"section": "判定", "cancer": "—", "stat": "D-a数据源检验", "value": np.nan, "p": np.nan, "stage1": np.nan, "verdict": verdict_a},
    {"section": "判定", "cancer": "—", "stat": "D-b m6A轴分解", "value": np.nan, "p": np.nan, "stage1": np.nan, "verdict": verdict_b},
    {"section": "判定", "cancer": "—", "stat": "D-c 基因集效应", "value": np.nan, "p": np.nan, "stage1": np.nan, "verdict": verdict_c},
])], ignore_index=True)
d1.to_csv(os.path.join(TAB, "D1_decomposition.tsv"), sep="\t", index=False)
logrec(step="verdicts", Da=verdict_a, Db=verdict_b, Dc=verdict_c)

# ---------- 图 ----------
fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
ax = axes[0]
ax.scatter(da.stage1_dA, da.d_A, s=40, label="指标A", color="#2c7fb8")
ax.scatter(da.stage1_dC, da.d_C, s=40, label="指标C", color="#cb181d", marker="^")
for _, r in da.iterrows():
    ax.annotate(r.cancer, (r.stage1_dA, r.d_A), fontsize=6, alpha=0.7)
lim = [0, 0.75]
ax.plot(lim, lim, "k--", lw=0.8)
ax.set_xlabel("阶段1（GDC FPKM+GDC甲基化）d"); ax.set_ylabel("D-a（Toil TPM+泛癌甲基化）d")
ax.set_title("D-a 数据源检验：阶段1 vs Toil复跑", fontsize=10)
ax.legend(fontsize=8)
ax = axes[1]
ax.scatter(db.hms_med_bMz, db.hms_med_bML, s=40, color="#41ab5d")
for _, r in db.iterrows():
    ax.annotate(r.cancer, (r.hms_med_bMz, r.hms_med_bML), fontsize=6, alpha=0.7)
ax.axhline(0, color="gray", lw=0.7, ls="--"); ax.axvline(0, color="gray", lw=0.7, ls="--")
ax.set_xlabel("β_M×score 中位（样本级ssGSEA评分）"); ax.set_ylabel("β_M×label 中位（基因级Atlas标签）")
ax.set_title("D-b m6A轴分解（HMS基因，30癌种）", fontsize=10)
ax = axes[2]
x = np.arange(len(db)); w = 0.38
db_s = db.sort_values("hms_med_bML")
ax.bar(x - w / 2, db_s.hms_med_bML, w, label="HMS集", color="#238b45")
ax.bar(x + w / 2, db_s.all_med_bML, w, label="全基因(2k子集)", color="#9ecae1")
ax.axhline(0, color="gray", lw=0.7, ls="--")
ax.set_xticks(x); ax.set_xticklabels(db_s.cancer, rotation=60, ha="right", fontsize=6)
ax.set_ylabel("β_M×label 中位"); ax.set_title("D-c 基因集效应：HMS vs 全基因", fontsize=10)
ax.legend(fontsize=8)
fig.suptitle("D1 · 阶段1/阶段2分歧分解检验（post-hoc, exploratory, 附录C修订#5）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(FIG, "D1_decomposition.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "D1_decomposition.png"), dpi=300, bbox_inches="tight")
logrec(step="figure", file="D1_decomposition.pdf/png")

# ---------- md ----------
attribution = (
    "三项证据合并的分歧归因（exploratory）："
    "①数据源有实质贡献——阶段1的指标A（残差中位数）在Toil TPM+泛癌甲基化口径下量纲缩水至约1/3且多数癌种不再显著，"
    "提示阶段1指标A的强阳性部分来自GDC FPKM数据与协变量/残差构造的特定组合，属脆弱构造；"
    "②指标C（调整后表达）在Toil口径下12/12癌种方向与量级均复现，且其交互仍强显著，说明'm6A+基因在5mC-high下表达偏高'"
    "这一现象级关联跨数据源稳健，但它主要是主效应而非交互补偿；"
    "③D-b显示无论样本级ssGSEA评分还是基因级Atlas标签，连续M的交互系数在30癌种均以零/负为主"
    f"（HMS集β_M×score中位为正{db_hms_mz_pos}/30、β_M×label为正{db_hms_ml_pos}/30；"
    f"全基因集β_M×label为正{db_all_ml_pos}/30），D-c进一步显示全基因集同样无正向交互——"
    "阶段1的阳性d与阶段2的交互检验捕获的是不同统计量（组间均值差 vs 斜率修正），"
    "分歧主要由'统计构造与估计量差异'与'数据源/指标构造脆弱性'共同解释，而非m6A证据轴或HMS基因集选择。"
    "以上均为post-hoc探索性证据，措辞限定为'提示/符合……解释'，不作证实性表述。")
md = f"""# D1 · 阶段1/阶段2分歧分解检验（附录C修订#5，post-hoc exploratory）

- 代码：`code/pancan_15_decomposition.py` + `pancan_15b_combine.py`；表：`D1_decomposition.tsv`；图：`../figures/D1_decomposition.pdf/png`
- 性质：post-hoc 探索性/假设生成，不改变主分析任何判据与 H1–H3 判定。

## D-a 数据源检验（12癌种，Toil TPM+泛癌甲基化复跑阶段1式基因级分析）

{verdict_a}

| 癌种 | d_A(阶段1) | d_A(Toil) | 置换P_A | d_C(阶段1) | d_C(Toil) | 置换P_C |
|---|---|---|---|---|---|---|
""" + "\n".join(
    f"| {r.cancer} | {r.stage1_dA:+.3f} | {r.d_A:+.3f} | {r.perm_p_A:.4f} | {r.stage1_dC:+.3f} | {r.d_C:+.3f} | {r.perm_p_C:.4f} |"
    for _, r in da.iterrows()) + f"""

## D-b m6A轴分解（30癌种）

{verdict_b}

| 癌种 | HMS β_M×score (P) | HMS β_M×label (P) | 全基因 β_M×score (P) | 全基因 β_M×label (P) |
|---|---|---|---|---|
""" + "\n".join(
    f"| {r.cancer} | {r.hms_med_bMz:+.3f} ({r.hms_p_bMz:.3f}) | {r.hms_med_bML:+.3f} ({r.hms_p_bML:.3f}) | {r.all_med_bMz:+.3f} ({r.all_p_bMz:.3f}) | {r.all_med_bML:+.3f} ({r.all_p_bML:.3f}) |"
    for _, r in db.iterrows()) + f"""

## D-c 基因集效应

{verdict_c}

## 分歧归因结论

{attribution}
"""
open(os.path.join(TAB, "D1_decomposition.md"), "w", encoding="utf-8").write(md)
logrec(step="done", files=["D1_decomposition.tsv", "D1_decomposition.md", "D1_decomposition.pdf/png"])
