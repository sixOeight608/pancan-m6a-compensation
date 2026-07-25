# -*- coding: utf-8 -*-
"""pancan_10_figures.py — O1/O2/O3/O4/O6 图表（PDF矢量 + PNG 300dpi，CJK字体）
输出 results/pancan/figures/
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pancan_mod_common import load_cancer, ROOT, BASE

FIG = os.path.join(ROOT, "results", "pancan", "figures")
TAB = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_10_log.jsonl")
os.makedirs(FIG, exist_ok=True)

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

t0 = time.time()
open(LOG, "w").close()
df = pd.read_csv(os.path.join(ROOT, "results", "pancan", "pancan_summary.csv"))
organ_order = ["消化道","肺","肺(代理)","妇科","乳腺","泌尿","头颈","神经","内分泌","胸腺",
               "神经内分泌","皮肤","软组织","生殖","血液","眼"]
df["organ"] = pd.Categorical(df.organ, organ_order, ordered=True)
df = df.sort_values(["organ", "S_c"], ascending=[True, False]).reset_index(drop=True)

def save(fig, name):
    fig.savefig(os.path.join(FIG, f"{name}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, f"{name}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    logrec(step="figure", file=name)

# ---------- O1 热图 ----------
met = df.set_index("cancer")
organs = met["organ"].tolist()
cols = ["S_c", "perm_fdr", "comp_ratio", "hms_genes"]
disp = met[cols].copy()
disp.columns = ["S_c（β3中位数）", "置换FDR", "补偿基因比例", "HMS基因数"]
norm = disp.copy()
norm["S_c（β3中位数）"] = disp["S_c（β3中位数）"].clip(-0.6, 0.6)
fig, axes = plt.subplots(1, 4, figsize=(11, 10), gridspec_kw={"width_ratios": [1.4, 1, 1, 1]})
for ax, col in zip(axes, disp.columns):
    v = norm[col].values.reshape(-1, 1)
    if col == "S_c（β3中位数）":
        im = ax.imshow(v, aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
        fig.colorbar(im, ax=ax, shrink=0.5)
    elif col == "HMS基因数":
        im = ax.imshow(np.log10(np.maximum(v, 0.1)), aspect="auto", cmap="viridis")
        fig.colorbar(im, ax=ax, shrink=0.5, label="log10")
    else:
        im = ax.imshow(v, aspect="auto", cmap="magma_r", vmin=0, vmax=1)
        fig.colorbar(im, ax=ax, shrink=0.5)
    for i, val in enumerate(disp[col].values):
        txt = "NA" if pd.isna(val) else (f"{val:.2f}" if col != "HMS基因数" else f"{int(val)}")
        ax.text(0, i, txt, ha="center", va="center", fontsize=7,
                color="white" if col == "HMS基因数" else "black")
    ax.set_xticks([0]); ax.set_xticklabels([col], rotation=20, ha="right", fontsize=9)
    ax.set_yticks(range(len(disp)))
    ax.set_yticklabels([f"{c}（{o}）" if col == disp.columns[0] else "" for c, o in zip(disp.index, organs)], fontsize=7)
fig.suptitle("O1 · 33癌种补偿强度热图（按器官系统排序；NA=HMS为0或未达样本门槛）", fontsize=12)
save(fig, "O1_compensation_heatmap")

# ---------- O2 森林图 ----------
ok = df.dropna(subset=["S_c"]).copy()
meta_re, meta_lo, meta_hi = -0.0124, -0.0836, 0.0588    # 来自 pancan_09（DL-RE，k=30）
fig, ax = plt.subplots(figsize=(8, 11))
y = np.arange(len(ok))[::-1]
ax.errorbar(ok.S_c, y, xerr=[ok.S_c - ok.ci_lo, ok.ci_hi - ok.S_c],
            fmt="s", color="#2c7fb8", ecolor="#7babc9", elinewidth=1.2, capsize=2, ms=4)
for i, (_, r) in enumerate(ok.iterrows()):
    star = "*" if r.perm_fdr <= 0.05 else ""
    ax.text(ok.S_c.max() + 0.75, y[i], f"{r.S_c:+.3f} [{r.ci_lo:+.3f},{r.ci_hi:+.3f}]{star}",
            va="center", fontsize=7)
ax.set_yticks(y)
ax.set_yticklabels([f"{r.cancer}（n_HMS={int(r.hms_genes)}）" for r in ok.itertuples()], fontsize=7)
ax.axvline(0, color="gray", lw=0.8, ls="--")
diam_y = -1.5
ax.fill([meta_lo, meta_re, meta_hi, meta_re], [diam_y, diam_y + 0.5, diam_y, diam_y - 0.5],
        color="#d7301f", alpha=0.85)
ax.text(meta_hi + 0.05, diam_y, f"随机效应合并 = {meta_re:+.3f} [{meta_lo:+.3f},{meta_hi:+.3f}]\nI²=87.4%，P=0.733",
        va="center", fontsize=8, color="#d7301f")
ax.set_xlim(min(ok.ci_lo.min(), meta_lo) - 0.1, ok.S_c.max() + 2.6)
ax.set_ylim(diam_y - 1, len(ok))
ax.set_xlabel("癌种级补偿强度 S_c（HMS基因 β3 中位数，95%CI为基因层bootstrap）")
ax.set_title("O2 · 交互系数森林图（30癌种 + DL随机效应合并；*=置换FDR≤0.05）", fontsize=11)
save(fig, "O2_forest_S_c")

# ---------- O4 补偿基因排名 ----------
fig, ax = plt.subplots(figsize=(9, 5))
dd = df.sort_values("comp_ratio", ascending=False, na_position="last")
labels = [f"{r.cancer}" for r in dd.itertuples()]
vals = [0 if pd.isna(v) else v for v in dd.comp_ratio]
colors = ["#d7301f" if v > 0 else ("#bdbdbd" if pd.isna(v) else "#74a9cf") for v in dd.comp_ratio]
ax.bar(range(len(dd)), vals, color=colors)
for i, (v, c) in enumerate(zip(dd.comp_ratio, dd.compensated_genes)):
    if c > 0:
        ax.text(i, (v or 0) + 0.005, f"{c}", ha="center", fontsize=8)
    if pd.isna(v):
        ax.text(i, 0.003, "NA", ha="center", fontsize=7, color="#636363")
ax.set_xticks(range(len(dd))); ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=8)
ax.set_ylabel("补偿基因占HMS基因比例")
ax.set_title("O4 · 补偿基因数与比例的癌种排名（红=≥1补偿基因，灰=NA：HMS为0/样本不足）", fontsize=11)
save(fig, "O4_compensated_rank")

# ---------- O3 象限散点 ----------
ok2 = df.dropna(subset=["S_c"]).sort_values("S_c", ascending=False).reset_index(drop=True)
picks = [ok2.iloc[0].cancer, ok2.iloc[len(ok2) // 2].cancer, ok2.iloc[-1].cancer]
for c in ["COAD", "LUAD", "UCEC"]:
    if c not in picks:
        picks.append(c)
logrec(step="O3_picks", picks=picks, rule="S_c排名第1/中位/末位 + COAD/LUAD/UCEC（方案冻结）")
fig, axes = plt.subplots(len(picks), 2, figsize=(9, 2.6 * len(picks)), sharex=False)
for r, cancer in enumerate(picks):
    d = load_cancer(cancer, log=lambda *a: None)
    hms = pd.read_csv(os.path.join(TAB, f"{cancer}_HMS_genes.tsv"), sep="\t")
    ic = pd.read_csv(os.path.join(TAB, f"{cancer}_interaction_per_gene.tsv"), sep="\t")
    if not len(ic):
        for cc in range(2):
            axes[r, cc].text(0.5, 0.5, f"{cancer}：无可用HMS基因", ha="center")
        continue
    sc_row = pd.read_csv(os.path.join(TAB, f"{cancer}_cancer_level_S_c.tsv"), sep="\t").iloc[0]
    ic2 = ic.copy()
    ic2["dist"] = (ic2.beta3 - sc_row.S_c).abs()
    gene = ic2.sort_values("dist").iloc[0].gene     # β3最接近S_c的代表基因
    paired = d["paired"]
    z = d["z"][paired].values
    hi = z >= np.median(z)
    Mv = d["M"].loc[gene, paired].values.astype(float)
    Yv = d["Y"].loc[gene, paired].values.astype(float)
    b3 = ic.set_index("gene").loc[gene, "beta3"]
    for cc, (mask, ttl) in enumerate([(hi, "m6A高"), (~hi, "m6A低")]):
        ax = axes[r, cc]
        m = mask & ~np.isnan(Mv)
        ax.scatter(Mv[m], Yv[m], s=6, alpha=0.4, color="#2c7fb8" if cc == 0 else "#cb181d")
        if m.sum() > 10:
            cf = np.polyfit(Mv[m], Yv[m], 1)
            xs = np.linspace(np.nanmin(Mv[m]), np.nanmax(Mv[m]), 10)
            ax.plot(xs, cf[0] * xs + cf[1], color="black", lw=1)
        ax.set_title(f"{cancer} · {gene} · {ttl}（S_c={sc_row.S_c:+.3f}, β3={b3:+.3f}）", fontsize=8)
        if r == len(picks) - 1:
            ax.set_xlabel("启动子甲基化 M")
        if cc == 0:
            ax.set_ylabel("log2TPM")
fig.suptitle("O3 · 5mC×表达四象限散点示例（代表基因=β3最接近该癌种S_c者；选位=S_c第1/中位/末位+COAD/LUAD/UCEC）", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.97])
save(fig, "O3_quadrant_examples")

# ---------- O6 H3 对比热图 ----------
h3 = pd.read_csv(os.path.join(TAB, "O6_H3_subscores.tsv"), sep="\t")
h3 = h3.merge(df[["cancer", "organ"]], on="cancer")
h3["organ"] = pd.Categorical(h3.organ, organ_order, ordered=True)
h3 = h3.sort_values(["organ", "S_main"], ascending=[True, False])
mat = h3[["S_main", "S_stability", "S_translation", "S_degradation"]].values
fig, ax = plt.subplots(figsize=(6, 10))
im = ax.imshow(np.clip(mat, -0.6, 0.6), aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
for i in range(len(h3)):
    for j, coln in enumerate(["S_main", "S_stability", "S_translation", "S_degradation"]):
        v = mat[i, j]
        ax.text(j, i, "NA" if pd.isna(v) else f"{v:+.2f}", ha="center", va="center", fontsize=6.5)
ax.set_xticks(range(4))
ax.set_xticklabels(["主评分(16基因)", "稳定型\nIGF2BP1/2/3", "翻译型\nYTHDF1+3", "降解型\nYTHDF2+YTHDC2"], fontsize=8)
ax.set_yticks(range(len(h3)))
ax.set_yticklabels(h3.cancer, fontsize=7)
fig.colorbar(im, ax=ax, shrink=0.5, label="S_c")
ax.set_title("O6 · 方向性亚评分替换主评分的 S_c 对比\n配对Wilcoxon（稳定vs降解）：W+=343，单侧P=0.0115 → H3支持", fontsize=10)
save(fig, "O6_H3_subscores")

logrec(step="done", elapsed_s=round(time.time() - t0, 1))
