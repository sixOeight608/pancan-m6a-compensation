# -*- coding: utf-8 -*-
"""pancan_05_moduleA.py — 模块A：HMS基因筛选（方案§3模块A + §1.4正常对照分级，v2 完整分级实现）
用法: python pancan_05_moduleA.py COAD LIHC ...
判据（写死）：A1 肿瘤M中位≥0.3；A2 ΔM≥0.2；A3 Spearman ρ≤−0.2且BH-FDR≤0.05（单侧负向）；
A4 正常组中位TPM≥1；A5 肿瘤≥50%样本TPM>0.1；配对样本≥30。
正常对照（§1.4分级，执行层忠实实现，见日志）：
- A2的M参照只能用TCGA癌旁（GTEx无甲基化数据）：
  癌旁(甲基化矩阵内)≥10 → 癌旁（Tier-1）；0<n<10 → 癌旁+标记"低癌旁数"（Tier-1b）；
  n=0 → Tier-2w回退：肿瘤M下四分位作组内参照，标记"参照降级"。
- A4的表达参照按方案Tier表：Tier-1=癌旁；Tier-1b=癌旁+GTEx；Tier-2/LAML=GTEx；
  UVM（无癌旁无GTEx）→ A4不可评估，HMS=0并标记。
输出 results/pancan/tables/{C}_HMS_genes.tsv（含参照标记列）；日志 logs/pancan_05_log.jsonl
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import t_sf
from pancan_mod_common import load_cancer, ROOT, BASE

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_05_log.jsonl")
os.makedirs(OUT, exist_ok=True)

# 方案§1.4 Tier 表（冻结；THYM 因 GTEx 无胸腺按冻结日志差异记录归入 Tier-2w）
TIER = {**{c: "T1" for c in ["BLCA","BRCA","COAD","ESCA","HNSC","KICH","KIRC","KIRP","LIHC",
                             "LUAD","LUSC","PRAD","READ","STAD","THCA","UCEC","CHOL"]},
        **{c: "T1b" for c in ["CESC","GBM","PAAD","PCPG","SKCM"]},
        **{c: "T2" for c in ["ACC","DLBC","LGG","MESO","OV","SARC","TGCT","UCS","LAML"]},
        "THYM": "T2w", "UVM": "T2w"}

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

def _ranks(a):
    order = np.argsort(a, kind="stable")
    r = np.empty(len(a)); sa = a[order]; i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and sa[j + 1] == sa[i]:
            j += 1
        r[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r

def spearman_one_sided_neg(x, y):
    m = ~(np.isnan(x) | np.isnan(y))
    n = int(m.sum())
    if n < 30:
        return np.nan, np.nan, n
    rx, ry = _ranks(x[m]), _ranks(y[m])
    rx = rx - rx.mean(); ry = ry - ry.mean()
    den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    if den == 0:
        return np.nan, np.nan, n
    r = max(-0.999999, min(0.999999, float((rx * ry).sum() / den)))
    t = r * np.sqrt((n - 2) / (1 - r * r))
    p_neg = t_sf(t, n - 2) if t < 0 else (1.0 - t_sf(t, n - 2))
    return r, p_neg, n

def bh_fdr(p):
    p = np.asarray(p, float); n = len(p)
    order = np.argsort(p); q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        k = order[i]; prev = min(prev, p[k] * n / (i + 1)); q[k] = prev
    return np.minimum(q, 1.0)

for cancer in sys.argv[1:]:
    t0 = time.time()
    d = load_cancer(cancer)
    paired = d["paired"]
    normal_adj = d["adj_methyl"]   # A2：甲基化矩阵内癌旁
    adj_expr = d["adj_expr"]        # A4：表达癌旁池
    tier = TIER[cancer]
    if len(paired) < 30:
        logrec(step="moduleA", cancer=cancer, tier=tier, skip="配对样本<30", n=len(paired))
        pd.DataFrame(columns=["gene","medM_tumor","medM_normal","deltaM","rho","p_neg","fdr",
                              "n_pairs","medTPM_normal_log2p1","A1","A2","A3","A4","A5","HMS"]).to_csv(
            os.path.join(OUT, f"{cancer}_HMS_genes.tsv"), sep="\t", index=False)
        continue
    genes = [g for g in d["M"].index if g in d["Y"].index]
    Mt = d["M"].loc[genes, paired].values
    Yt = d["Y"].loc[genes, paired].values

    # ---- A2 的 M 正常参照（仅 TCGA 癌旁；n=0 时 Tier-2w 回退） ----
    n_adj_m = len(normal_adj)
    if n_adj_m >= 1:
        Mn = d["M"].loc[genes, normal_adj].values
        with np.errstate(all="ignore"):
            med_n = np.nanmedian(Mn, axis=1)
        m_ref = f"adjacent(n={n_adj_m})" + ("" if n_adj_m >= 10 else ",低癌旁数")
    else:
        with np.errstate(all="ignore"):
            med_n = np.nanpercentile(Mt, 25, axis=1)   # Tier-2w 组内参照
        m_ref = "tumor_Q25(参照降级)"
    # ---- A4 的表达正常参照（按 Tier） ----
    gtex_file = os.path.join(BASE, f"GTEx_{cancer}_expr_log2tpm.tsv")
    expr_pool, e_ref = [], ""
    if tier == "T1":
        expr_pool = [("adj", adj_expr)]
        e_ref = f"adjacent(n={len(adj_expr)})"
    elif tier == "T1b":
        expr_pool = [("adj", adj_expr)]
        if os.path.exists(gtex_file):
            expr_pool.append(("gtex", None))
        e_ref = f"adjacent(n={n_adj_m})+GTEx"
    elif tier == "T2":
        if os.path.exists(gtex_file):
            expr_pool = [("gtex", None)]
        e_ref = "GTEx"
    else:  # T2w
        expr_pool = [("adj", adj_expr)] if adj_expr else []
        e_ref = f"adjacent(n={n_adj_m})" if n_adj_m else "无表达正常参照"
    Yn_parts = []
    for kind, cols in expr_pool:
        if kind == "adj" and cols:
            Yn_parts.append(d["Yn"].loc[genes, [s for s in cols if s in d["Yn"].columns]].values)
        elif kind == "gtex":
            G = pd.read_csv(gtex_file, sep="\t", index_col=0)
            g_ann = pd.read_csv(os.path.join(ROOT, "data", "processed", "gencode_v22_genes.tsv"), sep="\t")
            e2s = dict(zip(g_ann.ensembl, g_ann.symbol))
            G.index = G.index.to_series().str.split(".").str[0].map(e2s)
            G = G[G.index.notna()]
            G = G[~G.index.duplicated(keep="first")]
            gg = [g for g in genes if g in G.index]
            sub = G.loc[gg].reindex(genes).values if len(gg) == len(genes) else \
                  G.reindex(genes).values
            Yn_parts.append(sub)
    if Yn_parts:
        Yn = np.concatenate(Yn_parts, axis=1)
        with np.errstate(all="ignore"):
            med_yn = np.nanmedian(Yn, axis=1)
    else:
        med_yn = np.full(len(genes), np.nan)

    with np.errstate(all="ignore"):
        med_t = np.nanmedian(Mt, axis=1)
    a1 = med_t >= 0.3
    a2 = (med_t - med_n) >= 0.2
    a4 = med_yn >= 1.0
    a5 = np.nanmean(Yt > np.log2(1.1), axis=1) >= 0.5
    pre = a1 & a2 & a4 & a5
    rho = np.full(len(genes), np.nan); p = np.full(len(genes), np.nan); nobs = np.zeros(len(genes), int)
    for i in np.where(pre)[0]:
        r, pp, n = spearman_one_sided_neg(Mt[i], Yt[i])
        rho[i], p[i], nobs[i] = r, pp, n
    testable = ~np.isnan(p)
    fdr = np.full(len(genes), np.nan)
    fdr[testable] = bh_fdr(p[testable])
    a3 = (rho <= -0.2) & (fdr <= 0.05)
    hms = a1 & a2 & a3 & a4 & a5
    out = pd.DataFrame({"gene": genes, "medM_tumor": med_t, "medM_normal": med_n,
                        "deltaM": med_t - med_n, "rho": rho, "p_neg": p, "fdr": fdr,
                        "n_pairs": nobs, "medTPM_normal_log2p1": med_yn,
                        "A1": a1, "A2": a2, "A3": a3, "A4": a4, "A5": a5, "HMS": hms})
    out.to_csv(os.path.join(OUT, f"{cancer}_HMS_genes.tsv"), sep="\t", index=False)
    logrec(step="moduleA", cancer=cancer, tier=tier, m_ref=m_ref, e_ref=e_ref,
           genes_tested=len(genes), paired=len(paired),
           pass_A1=int(a1.sum()), pass_A1A2=int((a1 & a2).sum()), pass_pre=int(pre.sum()),
           testable_A3=int(testable.sum()), HMS=int(hms.sum()),
           elapsed_s=round(time.time() - t0, 1))
