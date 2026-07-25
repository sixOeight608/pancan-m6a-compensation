# -*- coding: utf-8 -*-
"""pancan_09_meta.py — 33癌种 S_c meta 合并 + H2 meta 回归 + 机器摘要 + O0质控流程表
- S_c 的 SE：对模块C基因 β3 做 2,000 次基因层 bootstrap（种子42），SE=sd，CI=百分位
- DL 随机效应（33癌种全量；敏感性：剔除LAML——方案§1.4特殊标记）
- H2：S_c ~ 癌种平均启动子甲基化（HMS基因肿瘤中位M的均值），WLS 权重=1/SE²
- 置换p的33癌种BH-FDR
输出 results/pancan/tables/meta_S_c.tsv、pancan_summary.csv、O0_qc_flow.tsv；日志 logs/pancan_09_log.jsonl
"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "pancan", "tables")
BASE = os.path.join(ROOT, "data", "processed", "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_09_log.jsonl")
C33 = ["ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP",
       "LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM",
       "STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"]
ORGAN = {"COAD":"消化道","READ":"消化道","ESCA":"消化道","STAD":"消化道","LIHC":"消化道",
         "LUAD":"肺","LUSC":"肺","MESO":"肺(代理)","UCEC":"妇科","OV":"妇科","UCS":"妇科",
         "BRCA":"乳腺","KIRC":"泌尿","KIRP":"泌尿","KICH":"泌尿","BLCA":"泌尿","PRAD":"泌尿",
         "HNSC":"头颈","THCA":"内分泌","THYM":"胸腺","ACC":"内分泌","PCPG":"神经内分泌",
         "GBM":"神经","LGG":"神经","SKCM":"皮肤","SARC":"软组织","PAAD":"消化道","CHOL":"消化道",
         "TGCT":"生殖","CESC":"妇科","DLBC":"血液","LAML":"血液","UVM":"眼"}
TIER = {**{c: "Tier-1" for c in ["BLCA","BRCA","COAD","ESCA","HNSC","KICH","KIRC","KIRP","LIHC",
                                 "LUAD","LUSC","PRAD","READ","STAD","THCA","UCEC","CHOL"]},
        **{c: "Tier-1b" for c in ["CESC","GBM","PAAD","PCPG","SKCM"]},
        **{c: "Tier-2" for c in ["ACC","DLBC","LGG","MESO","OV","SARC","TGCT","UCS"]},
        "THYM": "Tier-2w", "UVM": "Tier-2w", "LAML": "特殊标记(血液)"}

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
open(LOG, "w").close()

def norm_sf(z):
    from math import erfc, sqrt
    return 0.5 * erfc(float(z) / sqrt(2.0))

def dl_meta(d, v):
    d = np.asarray(d, float); v = np.asarray(v, float)
    k = len(d); w = 1.0 / v
    d_fe = float((w * d).sum() / w.sum())
    Q = float((w * (d - d_fe) ** 2).sum())
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - (k - 1)) / c) if c > 0 else 0.0
    wr = 1.0 / (v + tau2)
    d_re = float((wr * d).sum() / wr.sum())
    se = float(np.sqrt(1.0 / wr.sum()))
    I2 = max(0.0, (Q - (k - 1)) / Q * 100) if Q > 0 else 0.0
    return {"k": k, "d_fe": d_fe, "d_re": d_re, "se": se,
            "ci": [d_re - 1.96 * se, d_re + 1.96 * se], "p": 2 * norm_sf(abs(d_re / se)),
            "Q": Q, "I2": I2, "tau2": tau2}

rows, boots = [], {}
rng = np.random.default_rng(42)
for c in C33:
    sc = pd.read_csv(os.path.join(OUT, f"{c}_cancer_level_S_c.tsv"), sep="\t").iloc[0]
    ic = pd.read_csv(os.path.join(OUT, f"{c}_interaction_per_gene.tsv"), sep="\t")
    comp = pd.read_csv(os.path.join(OUT, f"{c}_compensated_genes.tsv"), sep="\t")
    hms_t = pd.read_csv(os.path.join(OUT, f"{c}_HMS_genes.tsv"), sep="\t")
    b3 = ic["beta3"].dropna().values if len(ic) else np.array([])
    se_c, lo, hi = np.nan, np.nan, np.nan
    if len(b3) >= 1:
        idx = rng.integers(0, len(b3), (2000, len(b3)))
        bm = np.median(b3[idx], axis=1)
        se_c = float(bm.std(ddof=1))
        lo, hi = float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))
        boots[c] = se_c
    hms_n = int(sc.hms_genes)
    methyl_bg = float(hms_t.loc[hms_t.HMS, "medM_tumor"].mean()) if hms_n else np.nan
    rows.append({"cancer": c, "organ": ORGAN[c], "tier": TIER[c],
                 "hms_genes": hms_n, "genes_in_moduleC": int(sc.genes_in_moduleC),
                 "S_c": sc.S_c, "S_c_se_boot": se_c, "ci_lo": lo, "ci_hi": hi,
                 "frac_beta3_pos": sc.frac_beta3_pos, "perm_p": sc.perm_p,
                 "methyl_bg": methyl_bg,
                 "compensated_genes": int(comp.compensated.sum()) if len(comp) else 0})
df = pd.DataFrame(rows)
# 补偿比例
df["comp_ratio"] = np.where(df.hms_genes > 0, df.compensated_genes / df.hms_genes, np.nan)
# 置换p BH-FDR（对非NA）
valid = df.perm_p.notna()
p = df.loc[valid, "perm_p"].values
order = np.argsort(p); q = np.empty(len(p)); prev = 1.0
for i in range(len(p) - 1, -1, -1):
    k = order[i]; prev = min(prev, p[k] * len(p) / (i + 1)); q[k] = prev
df.loc[valid, "perm_fdr"] = np.minimum(q, 1.0)

# meta（S_c 非NA癌种）
ok = df.S_c.notna() & df.S_c_se_boot.notna() & (df.S_c_se_boot > 0)
met = dl_meta(df.loc[ok, "S_c"], df.loc[ok, "S_c_se_boot"] ** 2)
ok2 = ok & (df.cancer != "LAML")
met_sens = dl_meta(df.loc[ok2, "S_c"], df.loc[ok2, "S_c_se_boot"] ** 2)
logrec(step="meta_all", **{k: (round(v, 5) if isinstance(v, float) else v) for k, v in met.items()})
logrec(step="meta_sens_excl_LAML", **{k: (round(v, 5) if isinstance(v, float) else v) for k, v in met_sens.items()})

# H2 meta 回归（WLS, 权重=1/SE²）
h2ok = ok & df.methyl_bg.notna()
x = df.loc[h2ok, "methyl_bg"].values
y = df.loc[h2ok, "S_c"].values
w = 1.0 / df.loc[h2ok, "S_c_se_boot"].values ** 2
X = np.column_stack([np.ones(len(x)), x])
XtW = X.T * w[None, :]
beta = np.linalg.solve(XtW @ X, XtW @ y)
resid = y - X @ beta
sig2 = (w * resid ** 2).sum() / max(1, len(x) - 2)
covb = sig2 * np.linalg.inv(XtW @ X)
slope, se_slope = beta[1], np.sqrt(covb[1, 1])
z_slope = slope / se_slope
p_slope = 2 * norm_sf(abs(z_slope))
logrec(step="H2_meta_regression", k=int(h2ok.sum()), slope=round(float(slope), 5),
       se=round(float(se_slope), 5), z=round(float(z_slope), 3),
       p=round(float(p_slope), 5), intercept=round(float(beta[0]), 5))

df.to_csv(os.path.join(OUT, "meta_S_c.tsv"), sep="\t", index=False)

# O0 质控流程表
sc_counts = pd.read_csv(os.path.join(ROOT, "data", "freeze", "sample_counts.tsv"), sep="\t")
o0 = []
for c in C33:
    scnt = sc_counts[sc_counts.cancer == c].iloc[0]
    summ = df[df.cancer == c].iloc[0]
    gtex_n = 0
    gf = os.path.join(BASE, f"GTEx_{c}_expr_log2tpm.tsv")
    if os.path.exists(gf):
        gtex_n = len(pd.read_csv(gf, sep="\t", nrows=0).columns) - 1
    o0.append({"cancer": c, "organ": ORGAN[c], "tier": TIER[c],
               "tcga_tumor_toil": int(scnt.tcga_tumor_b01_03),
               "tcga_adjacent_toil": int(scnt.tcga_adjacent_b11),
               "gtex_n": gtex_n,
               "paired_tumor": int(pd.read_csv(os.path.join(OUT, f"{c}_HMS_genes.tsv"), sep="\t").n_pairs.max()) if summ.hms_genes > 0 else np.nan,
               "hms_genes": int(summ.hms_genes),
               "genes_in_moduleC": int(summ.genes_in_moduleC),
               "compensated_genes": int(summ.compensated_genes)})
pd.DataFrame(o0).to_csv(os.path.join(OUT, "O0_qc_flow.tsv"), sep="\t", index=False)

# 机器摘要
summ = df[["cancer", "organ", "tier", "hms_genes", "genes_in_moduleC", "S_c", "S_c_se_boot",
           "ci_lo", "ci_hi", "frac_beta3_pos", "perm_p", "perm_fdr",
           "compensated_genes", "comp_ratio", "methyl_bg"]].copy()
summ.to_csv(os.path.join(ROOT, "results", "pancan", "pancan_summary.csv"), index=False)
logrec(step="done", cancers_with_Sc=int(ok.sum()), total_comp=int(df.compensated_genes.sum()),
       cancers_with_comp=int((df.compensated_genes > 0).sum()),
       elapsed_s=round(time.time() - t0, 1))
