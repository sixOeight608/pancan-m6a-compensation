# -*- coding: utf-8 -*-
"""pancan_07_moduleC.py — 模块C：交互检验（方案§3模块C）
log2TPM = α + β1·M + β2·m6A + β3·M×m6A + β4·purity + β5·CNV + ε
向量化充分统计量 + 批量6×6求解；HC3稳健SE；β3单侧p（H1:β3>0）；癌种内BH-FDR；
S_c=β3中位数；10,000次置换（打乱m6A标签，种子42，单侧）。
完整样本要求 n_g≥30（NaN逐基因掩码）。
输出 results/pancan/tables/{C}_interaction_per_gene.tsv 与 {C}_cancer_level_S_c.tsv
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import norm_sf
from pancan_mod_common import load_cancer, ROOT, sym2ens_map

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_07_log.jsonl")
NPERM = 10000

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

def bh_fdr(p):
    p = np.asarray(p, float); n = len(p)
    order = np.argsort(p); q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        k = order[i]; prev = min(prev, p[k] * n / (i + 1)); q[k] = prev
    return np.minimum(q, 1.0)

def solve_all(static, z, W, Mw, M2w, Cw, MCw, MYw, Yw, Pv):
    """给定 z（n,），组装全部基因的 X'X / X'y 并批量求解 β。返回 β (G,6)"""
    z2 = z * z
    WP = W * Pv[None, :]
    s_z   = W @ z
    s_z2  = W @ z2
    s_Mz  = Mw @ z
    s_Mz2 = Mw @ z2
    s_M2z = M2w @ z
    s_M2z2= M2w @ z2
    s_zP  = WP @ z
    s_MzP = (Mw * Pv[None, :]) @ z
    s_zC  = Cw @ z
    s_MzC = MCw @ z
    s_zy  = Yw @ z
    s_Mzy = MYw @ z
    G = W.shape[0]
    XX = np.zeros((G, 6, 6))
    st = static
    XX[:, 0, 0] = st["n"];  XX[:, 0, 1] = XX[:, 1, 0] = st["sM"];  XX[:, 1, 1] = st["sM2"]
    XX[:, 0, 2] = XX[:, 2, 0] = s_z;   XX[:, 1, 2] = XX[:, 2, 1] = s_Mz;  XX[:, 2, 2] = s_z2
    XX[:, 0, 3] = XX[:, 3, 0] = s_Mz;  XX[:, 1, 3] = XX[:, 3, 1] = s_M2z
    XX[:, 2, 3] = XX[:, 3, 2] = s_Mz2; XX[:, 3, 3] = s_M2z2
    XX[:, 0, 4] = XX[:, 4, 0] = st["sP"];  XX[:, 1, 4] = XX[:, 4, 1] = st["sMP"]
    XX[:, 2, 4] = XX[:, 4, 2] = s_zP;      XX[:, 3, 4] = XX[:, 4, 3] = s_MzP; XX[:, 4, 4] = st["sP2"]
    XX[:, 0, 5] = XX[:, 5, 0] = st["sC"];  XX[:, 1, 5] = XX[:, 5, 1] = st["sMC"]
    XX[:, 2, 5] = XX[:, 5, 2] = s_zC;      XX[:, 3, 5] = XX[:, 5, 3] = s_MzC
    XX[:, 4, 5] = XX[:, 5, 4] = st["sPC"]; XX[:, 5, 5] = st["sC2"]
    Xy = np.stack([st["sy"], st["sMy"], s_zy, s_Mzy, st["sPy"], st["sCy"]], axis=1)
    beta = np.linalg.solve(XX, Xy[..., None])[..., 0]
    return beta, XX

for cancer in sys.argv[1:]:
    t0 = time.time()
    d = load_cancer(cancer)
    hms_path = os.path.join(OUT, f"{cancer}_HMS_genes.tsv")
    if not os.path.exists(hms_path):
        logrec(step="moduleC", cancer=cancer, skip="无HMS文件（模块A跳过）")
        pd.DataFrame([{"cancer": cancer, "hms_genes": 0, "genes_in_moduleC": 0,
                       "S_c": np.nan, "perm_p": np.nan, "n_perm": 0,
                       "frac_beta3_pos": np.nan, "n_fdr01": 0}]).to_csv(
            os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv"), sep="\t", index=False)
        continue
    hms = pd.read_csv(hms_path, sep="\t")
    hms_genes = hms.loc[hms.HMS, "gene"].tolist()
    if len(hms_genes) == 0:
        logrec(step="moduleC", cancer=cancer, skip="HMS=0")
        pd.DataFrame(columns=["gene","n_complete","beta3","se3_hc3","ci_lo","ci_hi","z","p_one_sided","fdr"]).to_csv(
            os.path.join(OUT, f"{cancer}_interaction_per_gene.tsv"), sep="\t", index=False)
        pd.DataFrame([{"cancer": cancer, "hms_genes": 0, "genes_in_moduleC": 0,
                       "S_c": np.nan, "perm_p": np.nan, "n_perm": 0,
                       "frac_beta3_pos": np.nan, "n_fdr01": 0}]).to_csv(
            os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv"), sep="\t", index=False)
        continue
    paired = d["paired"]; n = len(paired)
    z = d["z"][paired].values.astype(np.float64)
    Pv = d["purity"][paired].values.astype(np.float64)
    M = d["M"].loc[hms_genes, paired].values.astype(np.float64)
    Y = d["Y"].loc[hms_genes, paired].values.astype(np.float64)
    s2e = sym2ens_map()
    Cfull = d["cnv"]
    Crow = np.full((len(hms_genes), n), np.nan)
    cnv_cols = {c: j for j, c in enumerate(Cfull.columns)}
    col_idx = np.array([cnv_cols.get(s, -1) for s in paired])
    for i, g in enumerate(hms_genes):
        if g in Cfull.index and (col_idx >= 0).any():
            vals = Cfull.loc[g].values[col_idx[col_idx >= 0]]
            Crow[i, col_idx >= 0] = vals
    W = ~(np.isnan(M) | np.isnan(Y) | np.isnan(Crow))
    ng = W.sum(axis=1)
    inc = ng >= 30
    G = int(inc.sum())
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
    genes_inc = [g for g, k in zip(hms_genes, inc) if k]

    # 观测 β 与 HC3
    beta, XX = solve_all(static, z, Wf, Mw, M2w, Cw, MCw, MYw, Yw, Pv)
    XXinv = np.linalg.inv(XX)
    X = np.zeros((G, n, 6))
    X[:, :, 0] = 1.0; X[:, :, 1] = np.where(Wf, M[inc], 0.0); X[:, :, 2] = z[None, :] * Wf
    X[:, :, 3] = (np.where(Wf, M[inc], 0.0)) * (z[None, :]); X[:, :, 4] = WP
    X[:, :, 5] = Cw
    pred = np.einsum("gnk,gk->gn", X, beta)
    e = (Yw - pred) * Wf
    h = np.einsum("gnk,gkl,gnl->gn", X, XXinv, X)
    omh = np.clip(1.0 - h, 1e-3, None)
    w = (e * e) / (omh * omh) * Wf
    meat = np.einsum("gni,gn,gnj->gij", X, w, X)
    cov = XXinv @ meat @ XXinv
    se3 = np.sqrt(np.maximum(cov[:, 3, 3], 0))
    b3 = beta[:, 3]
    zstat = np.divide(b3, se3, out=np.full(G, np.nan), where=se3 > 0)
    p_one = np.array([norm_sf(v) if np.isfinite(v) else np.nan for v in zstat])
    fdr = bh_fdr(np.nan_to_num(p_one, nan=1.0))
    ci_lo, ci_hi = b3 - 1.96 * se3, b3 + 1.96 * se3
    Sc = float(np.median(b3))

    # 置换
    rng = np.random.default_rng(42)
    cnt = 0
    for b in range(NPERM):
        zp = rng.permutation(z)
        bp, _ = solve_all(static, zp, Wf, Mw, M2w, Cw, MCw, MYw, Yw, Pv)
        if np.median(bp[:, 3]) >= Sc:
            cnt += 1
    p_sc = (1 + cnt) / (NPERM + 1)

    out = pd.DataFrame({"gene": genes_inc, "n_complete": ng[inc], "beta3": b3,
                        "se3_hc3": se3, "ci_lo": ci_lo, "ci_hi": ci_hi,
                        "z": zstat, "p_one_sided": p_one, "fdr": fdr})
    out.to_csv(os.path.join(OUT, f"{cancer}_interaction_per_gene.tsv"), sep="\t", index=False)
    sc_row = pd.DataFrame([{"cancer": cancer, "hms_genes": len(hms_genes),
                            "genes_in_moduleC": G, "S_c": Sc, "perm_p": p_sc,
                            "n_perm": NPERM, "frac_beta3_pos": float((b3 > 0).mean()),
                            "n_fdr01": int((fdr <= 0.10).sum())}])
    sc_row.to_csv(os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv"), sep="\t", index=False)
    logrec(step="moduleC", cancer=cancer, hms=len(hms_genes), genes_in_C=G,
           S_c=round(Sc, 4), perm_p=round(p_sc, 5),
           frac_beta3_pos=round(float((b3 > 0).mean()), 3),
           n_fdr01=int((fdr <= 0.10).sum()), elapsed_s=round(time.time() - t0, 1))
