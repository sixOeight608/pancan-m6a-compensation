# -*- coding: utf-8 -*-
"""pancan_11_H3.py — O6：IGF2BP vs YTHDF 分层（H3）
以方向性亚评分（稳定/翻译/降解）替换主评分重跑模块C的 S_c（点估计，同模块C模型与样本）；
H3判定：稳定型 vs 降解型 配对Wilcoxon（方案§6）。
输出 results/pancan/tables/O6_H3_subscores.tsv；日志 logs/pancan_11_log.jsonl
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pancan_mod_common import load_cancer, ROOT, BASE
from pancan_07_moduleC import solve_all, norm_sf  # 复用模块C内核

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_11_log.jsonl")
C33 = ["ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP",
       "LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM",
       "STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"]

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
open(LOG, "w").close()
rows = []
for cancer in C33:
    sc_file = os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv")
    sc = pd.read_csv(sc_file, sep="\t").iloc[0]
    if pd.isna(sc.S_c):
        rows.append({"cancer": cancer, "S_main": np.nan, "S_stability": np.nan,
                     "S_translation": np.nan, "S_degradation": np.nan})
        continue
    d = load_cancer(cancer, log=lambda *a: None)
    hms = pd.read_csv(os.path.join(OUT, f"{cancer}_HMS_genes.tsv"), sep="\t")
    hms_genes = hms.loc[hms.HMS, "gene"].tolist()
    paired = d["paired"]; n = len(paired)
    Pv = d["purity"][paired].values.astype(float)
    M = d["M"].loc[hms_genes, paired].values.astype(float)
    Y = d["Y"].loc[hms_genes, paired].values.astype(float)
    from pancan_mod_common import sym2ens_map
    Cfull = d["cnv"]
    Crow = np.full((len(hms_genes), n), np.nan)
    cc = {c: j for j, c in enumerate(Cfull.columns)}
    ci = np.array([cc.get(s, -1) for s in paired])
    for i, g in enumerate(hms_genes):
        if g in Cfull.index and (ci >= 0).any():
            Crow[i, ci >= 0] = Cfull.loc[g].values[ci[ci >= 0]]
    W = ~(np.isnan(M) | np.isnan(Y) | np.isnan(Crow))
    inc = W.sum(axis=1) >= 30
    Wf = W[inc]
    Mw = np.where(Wf, M[inc], 0.0); Yw = np.where(Wf, Y[inc], 0.0)
    Cw = np.where(Wf, Crow[inc], 0.0)
    M2w = Mw * Mw; MCw = Mw * Cw; MYw = Mw * Yw
    WP = Wf * Pv[None, :]
    static = {"n": Wf.sum(1), "sM": Mw.sum(1), "sM2": (Mw * Mw).sum(1),
              "sP": WP.sum(1), "sP2": (WP * Pv[None, :]).sum(1), "sMP": (Mw * Pv[None, :]).sum(1),
              "sC": Cw.sum(1), "sC2": (Cw * Cw).sum(1), "sMC": (Mw * Cw).sum(1),
              "sPC": (Cw * Pv[None, :]).sum(1),
              "sy": Yw.sum(1), "sMy": (Mw * Yw).sum(1),
              "sPy": (Yw * Pv[None, :]).sum(1), "sCy": (Cw * Yw).sum(1)}
    scores = pd.read_csv(os.path.join(BASE, f"{cancer}_m6a_scores.tsv"), sep="\t").set_index("sample")
    row = {"cancer": cancer}
    for name, col in [("S_main", "ssgsea_main_z"), ("S_stability", "sub_stability_z"),
                      ("S_translation", "sub_translation_z"), ("S_degradation", "sub_degradation_z")]:
        zs = scores.loc[paired, col].values.astype(float)
        zs = (zs - zs.mean()) / zs.std(ddof=1)          # 配对样本内z标准化
        beta, _ = solve_all(static, zs, Wf, Mw, M2w, Cw, MCw, MYw, Yw, Pv)
        row[name] = float(np.median(beta[:, 3]))
    rows.append(row)
    logrec(step="H3_cancer", cancer=cancer, **{k: round(v, 4) for k, v in row.items() if k != "cancer"})

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "O6_H3_subscores.tsv"), sep="\t", index=False)

# 配对 Wilcoxon（稳定 − 降解，非NA癌种；单侧"稳定>降解"）
sub = df.dropna(subset=["S_stability", "S_degradation"])
dif = (sub.S_stability - sub.S_degradation).values
nz = dif[dif != 0]
ranks = pd.Series(np.abs(nz)).rank().values
Wplus = float(ranks[nz > 0].sum())
nn = len(nz)
#  tie 校正的正态近似
tie = pd.Series(np.abs(nz)).value_counts()
tc = float((tie ** 3 - tie).sum())
var = nn * (nn + 1) * (2 * nn + 1) / 24.0 - tc / 48.0
z_w = (Wplus - nn * (nn + 1) / 4.0) / np.sqrt(var)
p_one = norm_sf(z_w)           # P(Z>z)：W+大→稳定>降解→p小
logrec(step="H3_wilcoxon", n_cancers=nn, median_stab=round(float(sub.S_stability.median()), 4),
       median_degr=round(float(sub.S_degradation.median()), 4),
       Wplus=Wplus, z=round(float(z_w), 3), p_one_sided=round(float(p_one), 5),
       frac_stab_gt_degr=round(float((dif > 0).mean()), 3))
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
