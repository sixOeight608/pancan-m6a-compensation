# -*- coding: utf-8 -*-
"""pancan_15_decomposition.py — 附录C修订#5：阶段1/阶段2分歧的 post-hoc 分解检验（exploratory）
用法:
  python pancan_15_decomposition.py Da COAD ...   （D-a 数据源检验，12癌种）
  python pancan_15_decomposition.py Db COAD ...   （D-b/D-c m6A轴分解+基因集，30癌种）
  python pancan_15_decomposition.py combine       （汇总表+判定行）
D-a：Toil TPM+泛癌甲基化复跑阶段1式基因级象限分析（OLS y~M+纯度；指标A=残差中位数、
    指标C=调整后平均表达；5mC按基因M均值中位数分高低；m6A=Atlas strict；Wilcoxon+10,000置换+d；交互检验）
D-b：log2TPM ~ M + z + L + M×z + M×L + purity + CNV（z=ssGSEA主评分，L=Atlas strict标签），
    HMS集与全基因集各跑一次；置换：z标签1,000次（β_M×z零分布）、基因标签1,000次（β_M×L零分布；
    全基因集零分布用2,000基因随机子集估计，种子42，探索性口径）
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import mannwhitney_p, t_p_two_sided, ols_hc3
from pancan_mod_common import load_cancer, ROOT, BASE

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_15_log.jsonl")
SEED = 42

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

m6a = pd.read_csv(os.path.join(ROOT, "data", "processed", "m6a_gene_sets.tsv"),
                  sep="\t", usecols=["gene_name", "m6a_strict"])
STRICT = set(m6a.loc[m6a.m6a_strict == 1, "gene_name"])

def cohend(a, b):
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    na, nb = len(a), len(b)
    if na < 3 or nb < 3:
        return np.nan
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    return (a.mean() - b.mean()) / sp if sp > 0 else np.nan

# ================= D-a =================
def run_da(cancer):
    t0 = time.time()
    d = load_cancer(cancer, log=lambda *a: None)
    paired = d["paired"]
    genes = [g for g in d["M"].index if g in d["Y"].index]
    M = d["M"].loc[genes, paired].values.astype(float)
    Y = d["Y"].loc[genes, paired].values.astype(float)
    P = d["purity"][paired].values.astype(float)
    n = len(paired)
    W = ~(np.isnan(M) | np.isnan(Y))
    ng = W.sum(1)
    ok = ng >= 30
    genes = [g for g, k in zip(genes, ok) if k]
    M, Y, W = M[ok], Y[ok], W[ok]
    G = len(genes)
    Mw = np.where(W, M, 0.0); Yw = np.where(W, Y, 0.0)
    WP = W * P[None, :]
    st = {"n": W.sum(1), "sM": Mw.sum(1), "sM2": (Mw * Mw).sum(1),
          "sP": WP.sum(1), "sP2": (WP * P).sum(1) if False else (WP * P[None, :]).sum(1),
          "sMP": (Mw * P[None, :]).sum(1),
          "sy": Yw.sum(1), "sMy": (Mw * Yw).sum(1), "sPy": (Yw * P[None, :]).sum(1),
          "sy2": (Yw * Yw).sum(1)}
    XX = np.zeros((G, 3, 3))
    XX[:, 0, 0] = st["n"]; XX[:, 0, 1] = XX[:, 1, 0] = st["sM"]; XX[:, 1, 1] = st["sM2"]
    XX[:, 0, 2] = XX[:, 2, 0] = st["sP"]; XX[:, 1, 2] = XX[:, 2, 1] = st["sMP"]; XX[:, 2, 2] = st["sP2"]
    Xy = np.stack([st["sy"], st["sMy"], st["sPy"]], axis=1)
    beta = (np.linalg.pinv(XX) @ Xy[..., None])[..., 0]
    # 残差与指标
    E = np.where(W, Y - (beta[:, [0]] + beta[:, [1]] * M + beta[:, [2]] * P[None, :]), np.nan)
    with np.errstate(all="ignore"):
        indA = np.nanmedian(E, axis=1)
        meanM = np.nanmean(M, axis=1)
        meanY = np.nanmean(Y, axis=1)
    indC = meanY - beta[:, 1] * meanM - beta[:, 2] * P.mean()
    high = meanM >= np.median(meanM)
    L = np.array([g in STRICT for g in genes])
    rng = np.random.default_rng(SEED)
    res = {"cancer": cancer, "paired": n, "genes": G}
    for tag, ind in [("A", indA), ("C", indC)]:
        sel = high
        a, b = ind[sel & L], ind[sel & ~L]
        res[f"d_{tag}"] = cohend(a, b)
        res[f"wilcox_p_{tag}"] = mannwhitney_p(a, b) if len(a) > 2 and len(b) > 2 else np.nan
        obs = np.median(a) - np.median(b)
        pool = ind[sel]
        npos = int(L[sel].sum())
        cnt = 0
        for _ in range(10000):
            pm = rng.permutation(pool)
            if abs(np.median(pm[:npos]) - np.median(pm[npos:])) >= abs(obs):
                cnt += 1
        res[f"perm_p_{tag}"] = (1 + cnt) / 10001
        # 交互：指标 ~ m6A × high（全基因）
        X = np.column_stack([np.ones(G), L.astype(float), high.astype(float), (L & high).astype(float)])
        b_, se_, p_ = ols_hc3(ind, X)
        res[f"inter_beta_{tag}"] = float(b_[3]); res[f"inter_p_{tag}"] = float(p_[3])
    logrec(step="Da", **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()},
           elapsed_s=round(time.time() - t0, 1))
    return res

# ================= D-b / D-c =================
def solve8(st, z, L, prods):
    """8列模型 [1,M,z,L,Mz,ML,P,C]；L=基因标签(G,), prods=(Mw,M2w,Cw,MCw,MYw,Yw,WP)"""
    Mw, M2w, Cw, MCw, MYw, Yw, WP = prods
    z2 = z * z
    G = len(L)
    W = st["W"]
    s_z = W @ z; s_z2 = W @ z2
    s_Mz = Mw @ z; s_Mz2 = Mw @ z2; s_M2z = M2w @ z; s_M2z2 = M2w @ z2
    s_zP = WP @ z; s_MzP = (Mw * st["Pv"][None, :]) @ z
    s_zC = Cw @ z; s_MzC = MCw @ z
    s_zy = Yw @ z; s_Mzy = MYw @ z
    XX = np.zeros((G, 8, 8))
    n_, sM, sM2 = st["n"], st["sM"], st["sM2"]
    sP, sP2, sMP = st["sP"], st["sP2"], st["sMP"]
    sC, sC2, sMC, sPC = st["sC"], st["sC2"], st["sMC"], st["sPC"]
    sy, sMy, sPy, sCy = st["sy"], st["sMy"], st["sPy"], st["sCy"]
    def setx(i, j, v):
        XX[:, i, j] = v; XX[:, j, i] = v
    XX[:, 0, 0] = n_
    setx(0, 1, sM); setx(0, 2, s_z); setx(0, 3, n_ * L); setx(0, 4, s_Mz)
    setx(0, 5, L * sM); setx(0, 6, sP); setx(0, 7, sC)
    XX[:, 1, 1] = sM2
    setx(1, 2, s_Mz); setx(1, 3, L * sM); setx(1, 4, s_M2z); setx(1, 5, L * sM2)
    setx(1, 6, sMP); setx(1, 7, sMC)
    XX[:, 2, 2] = s_z2
    setx(2, 3, L * s_z); setx(2, 4, s_Mz2); setx(2, 5, L * s_Mz); setx(2, 6, s_zP); setx(2, 7, s_zC)
    XX[:, 3, 3] = n_ * L
    setx(3, 4, L * s_Mz); setx(3, 5, L * sM); setx(3, 6, L * sP); setx(3, 7, L * sC)
    XX[:, 4, 4] = s_M2z2
    setx(4, 5, L * s_M2z); setx(4, 6, s_MzP); setx(4, 7, s_MzC)
    XX[:, 5, 5] = L * sM2
    setx(5, 6, L * sMP); setx(5, 7, L * sMC)
    XX[:, 6, 6] = sP2; setx(6, 7, sPC); XX[:, 7, 7] = sC2
    Xy = np.stack([sy, sMy, s_zy, L * sy, s_Mzy, L * sMy, sPy, sCy], axis=1)
    return (np.linalg.pinv(XX) @ Xy[..., None])[..., 0]

def run_db(cancer):
    t0 = time.time()
    d = load_cancer(cancer, log=lambda *a: None)
    hms = pd.read_csv(os.path.join(OUT, f"{cancer}_HMS_genes.tsv"), sep="\t")
    hms_genes = hms.loc[hms.HMS, "gene"].tolist()
    paired = d["paired"]; n = len(paired)
    Pv = d["purity"][paired].values.astype(float)
    scores = pd.read_csv(os.path.join(BASE, f"{cancer}_m6a_scores.tsv"), sep="\t").set_index("sample")
    z = scores.loc[paired, "ssgsea_main_z"].values.astype(float)
    z = (z - z.mean()) / z.std(ddof=1)
    genes_all = [g for g in d["M"].index if g in d["Y"].index]
    Mall = d["M"].loc[genes_all, paired].values.astype(float)
    Yall = d["Y"].loc[genes_all, paired].values.astype(float)
    Cfull = d["cnv"]
    cc = {c: j for j, c in enumerate(Cfull.columns)}
    ci = np.array([cc.get(s, -1) for s in paired])
    Call = np.full((len(genes_all), n), np.nan)
    cidx = np.array([g in Cfull.index for g in genes_all])
    if cidx.sum() and (ci >= 0).any():
        rws = np.where(cidx)[0]; cls = np.where(ci >= 0)[0]
        Call[np.ix_(rws, cls)] = Cfull.loc[[g for g in genes_all if g in Cfull.index]].values[:, ci[cls]]
    L_all = np.array([g in STRICT for g in genes_all], float)
    gidx = {g: i for i, g in enumerate(genes_all)}
    rng = np.random.default_rng(SEED)
    out = {"cancer": cancer, "paired": n}

    def block(genes, tag, perm_sub=None):
        gi = np.array([gidx[g] for g in genes])
        M, Y, C, L = Mall[gi], Yall[gi], Call[gi], L_all[gi]
        W = ~(np.isnan(M) | np.isnan(Y) | np.isnan(C))
        inc = W.sum(1) >= 30
        M, Y, C, L, W = M[inc], Y[inc], C[inc], L[inc], W[inc]
        Mw = np.where(W, M, 0.0); Yw = np.where(W, Y, 0.0); Cw = np.where(W, C, 0.0)
        WP = W * Pv[None, :]
        st = {"W": W, "Pv": Pv, "n": W.sum(1), "sM": Mw.sum(1), "sM2": (Mw * Mw).sum(1),
              "sP": WP.sum(1), "sP2": (WP * Pv[None, :]).sum(1), "sMP": (Mw * Pv[None, :]).sum(1),
              "sC": Cw.sum(1), "sC2": (Cw * Cw).sum(1), "sMC": (Mw * Cw).sum(1),
              "sPC": (Cw * Pv[None, :]).sum(1),
              "sy": Yw.sum(1), "sMy": (Mw * Yw).sum(1),
              "sPy": (Yw * Pv[None, :]).sum(1), "sCy": (Cw * Yw).sum(1)}
        prods = (Mw, Mw * Mw, Cw, Mw * Cw, Mw * Yw, Yw, WP)
        beta = solve8(st, z, L, prods)
        b_mz, b_ml = beta[:, 4], beta[:, 5]
        med_mz, med_ml = float(np.median(b_mz)), float(np.median(b_ml))
        # z 置换（β_M×z 零分布）
        cnt = 0
        for _ in range(1000):
            bp = solve8(st, rng.permutation(z), L, prods)
            if np.median(bp[:, 4]) >= med_mz:
                cnt += 1
        p_mz = (1 + cnt) / 1001
        # 标签置换（β_M×L 零分布；可选子集已在调用方处理）
        cnt = 0
        for _ in range(1000):
            bp = solve8(st, z, rng.permutation(L), prods)
            if np.median(bp[:, 5]) >= med_ml:
                cnt += 1
        p_ml = (1 + cnt) / 1001
        out[f"{tag}_n"] = int(inc.sum())
        out[f"{tag}_med_bMz"] = med_mz; out[f"{tag}_p_bMz"] = p_mz
        out[f"{tag}_med_bML"] = med_ml; out[f"{tag}_p_bML"] = p_ml
        out[f"{tag}_fracpos_bMz"] = float((b_mz > 0).mean())
        out[f"{tag}_fracpos_bML"] = float((b_ml > 0).mean())

    block(hms_genes, "hms")
    # 全基因：零分布用 2,000 基因随机子集（探索性口径，已登记于日志）
    sub_idx = rng.choice(len(genes_all), min(2000, len(genes_all)), replace=False)
    block([genes_all[i] for i in sub_idx], "all", perm_sub=True)
    logrec(step="Db", **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()},
           note="全基因集置换零分布基于2000基因随机子集(种子42)",
           elapsed_s=round(time.time() - t0, 1))
    return out

# ================= main =================
mode = sys.argv[1]
if mode == "Da":
    rows = [run_da(c) for c in sys.argv[2:]]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f"_Da_{sys.argv[2]}.tsv" if len(sys.argv) == 3 else "_Da_partial.tsv"),
                              sep="\t", index=False, mode="a" if os.path.exists(os.path.join(OUT, "_Da_partial.tsv")) else "w",
                              header=not os.path.exists(os.path.join(OUT, "_Da_partial.tsv")))
elif mode == "Db":
    rows = [run_db(c) for c in sys.argv[2:]]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "_Db_partial.tsv"),
                              sep="\t", index=False, mode="a" if os.path.exists(os.path.join(OUT, "_Db_partial.tsv")) else "w",
                              header=not os.path.exists(os.path.join(OUT, "_Db_partial.tsv")))
elif mode == "combine":
    pass
