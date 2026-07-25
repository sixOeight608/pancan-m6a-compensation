# -*- coding: utf-8 -*-
"""pancan_12_sensitivity.py — 方案§4 敏感性网格 S1–S10（用法: 癌种清单作参数，逐癌种输出部分结果）
每癌种装载一次，计算各网格点的 S_c（β3中位数）、1,000次置换p（敏感性口径，主分析为10,000）、
bootstrap SE(1,000次)；S2 复用HMS表存储的rho/fdr；S9 输出十分位分层与匹配对照。
输出 results/pancan/tables/_sens_{CANCER}.tsv（长表）与 _sens9_{CANCER}.tsv
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import norm_sf
from pancan_mod_common import load_cancer, ROOT, BASE, sym2ens_map

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_12_log.jsonl")
NPERM_SENS = 1000
NBOOT = 1000

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)


def solve_all_p(st, z, W, Mw, M2w, Cw, MCw, MYw, Yw, Pv):
    """6参数模型 [1,M,z,Mz,P,C]，pinv 稳健求解"""
    z2 = z * z
    WP = W * Pv[None, :]
    s_z, s_z2 = W @ z, W @ z2
    s_Mz, s_Mz2 = Mw @ z, Mw @ z2
    s_M2z, s_M2z2 = M2w @ z, M2w @ z2
    s_zP, s_MzP = WP @ z, (Mw * Pv[None, :]) @ z
    s_zC, s_MzC = Cw @ z, MCw @ z
    s_zy, s_Mzy = Yw @ z, MYw @ z
    G = W.shape[0]
    XX = np.zeros((G, 6, 6))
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
    return (np.linalg.pinv(XX) @ Xy[..., None])[..., 0]

def solve5(static, z, W, Mw, M2w, Cw, MCw, MYw, Yw):
    """无纯度项的5参数模型 [1,M,z,Mz,C]"""
    z2 = z * z
    s_z, s_z2 = W @ z, W @ z2
    s_Mz, s_Mz2 = Mw @ z, Mw @ z2
    s_M2z, s_M2z2 = M2w @ z, M2w @ z2
    s_zC, s_MzC = Cw @ z, MCw @ z
    s_zy, s_Mzy = Yw @ z, MYw @ z
    G = W.shape[0]
    XX = np.zeros((G, 5, 5))
    XX[:, 0, 0] = static["n"]; XX[:, 0, 1] = XX[:, 1, 0] = static["sM"]; XX[:, 1, 1] = static["sM2"]
    XX[:, 0, 2] = XX[:, 2, 0] = s_z; XX[:, 1, 2] = XX[:, 2, 1] = s_Mz; XX[:, 2, 2] = s_z2
    XX[:, 0, 3] = XX[:, 3, 0] = s_Mz; XX[:, 1, 3] = XX[:, 3, 1] = s_M2z
    XX[:, 2, 3] = XX[:, 3, 2] = s_Mz2; XX[:, 3, 3] = s_M2z2
    XX[:, 0, 4] = XX[:, 4, 0] = static["sC"]; XX[:, 1, 4] = XX[:, 4, 1] = static["sMC"]
    XX[:, 2, 4] = XX[:, 4, 2] = s_zC; XX[:, 3, 4] = XX[:, 4, 3] = s_MzC; XX[:, 4, 4] = static["sC2"]
    Xy = np.stack([static["sy"], static["sMy"], s_zy, s_Mzy, static["sCy"]], axis=1)
    return (np.linalg.pinv(XX) @ Xy[..., None])[..., 0]

def make_static(W, Mv, Yv, Cv, Pv=None):
    """由掩码W与矩阵构造静态充分统计量（Pv=None→5参数）"""
    Mw = np.where(W, Mv, 0.0); Yw = np.where(W, Yv, 0.0); Cw = np.where(W, Cv, 0.0)
    st = {"n": W.sum(1), "sM": Mw.sum(1), "sM2": (Mw * Mw).sum(1),
          "sC": Cw.sum(1), "sC2": (Cw * Cw).sum(1), "sMC": (Mw * Cw).sum(1),
          "sy": Yw.sum(1), "sMy": (Mw * Yw).sum(1), "sCy": (Cw * Yw).sum(1)}
    mats = (Mw, Mw * Mw, Cw, Mw * Cw, Mw * Yw, Yw)
    if Pv is not None:
        Pv = np.nan_to_num(Pv)          # NaN样本已由W掩码，乘法前清零防NaN传播
        WP = W * Pv[None, :]
        st.update({"sP": WP.sum(1), "sP2": (WP * Pv[None, :]).sum(1),
                   "sMP": (Mw * Pv[None, :]).sum(1), "sPC": (Cw * Pv[None, :]).sum(1),
                   "sPy": (Yw * Pv[None, :]).sum(1)})
    return st, mats

def run_point(rng, z, st, mats, W, Pv=None):
    """单网格点：S_c + 1k置换p + bootstrap SE。Pv=None→5参数"""
    Mw, M2w, Cw, MCw, MYw, Yw = mats
    solver = (lambda zz: solve_all_p(st, zz, W, Mw, M2w, Cw, MCw, MYw, Yw, Pv)[:, 3]) if Pv is not None \
        else (lambda zz: solve5(st, zz, W, Mw, M2w, Cw, MCw, MYw, Yw)[:, 3])
    b3 = solver(z)
    b3 = b3[np.isfinite(b3)]
    G = len(b3)
    if G == 0:
        return dict(S_c=np.nan, se=np.nan, frac_pos=np.nan, perm_p=np.nan, n_genes=0)
    Sc = float(np.median(b3))
    cnt = 0
    for _ in range(NPERM_SENS):
        if np.median(solver(rng.permutation(z))) >= Sc:
            cnt += 1
    idx = rng.integers(0, G, (NBOOT, G))
    se = float(np.median(b3[idx], axis=1).std(ddof=1)) if G > 1 else np.nan
    return dict(S_c=Sc, se=se, frac_pos=float((b3 > 0).mean()),
                perm_p=(1 + cnt) / (NPERM_SENS + 1), n_genes=G)

t00 = time.time()
for cancer in sys.argv[1:]:
    t0 = time.time()
    sc_file = os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv")
    sc = pd.read_csv(sc_file, sep="\t").iloc[0]
    if pd.isna(sc.S_c):
        logrec(step="sens_cancer", cancer=cancer, skip="主分析S_c为NA")
        continue
    d = load_cancer(cancer, log=lambda *a: None)
    hms = pd.read_csv(os.path.join(OUT, f"{cancer}_HMS_genes.tsv"), sep="\t")
    paired = d["paired"]; n = len(paired)
    Pv_cpe = d["purity"][paired].values.astype(float)
    pur = pd.read_csv(os.path.join(BASE, "purity_33ca.tsv"), sep="\t")
    abs_map = pur.set_index("sample")["ABSOLUTE"]
    Pv_abs = np.array([abs_map.get(s, np.nan) for s in paired], float)
    abs_ok = ~np.isnan(Pv_abs)
    # 基因集与矩阵（全部15,200个被检基因，S2/S9需要非HMS基因）
    genes_all = [g for g in d["M"].index if g in d["Y"].index]
    Mall = d["M"].loc[genes_all, paired].values.astype(float)
    Yall = d["Y"].loc[genes_all, paired].values.astype(float)
    Cfull = d["cnv"]
    cc = {c: j for j, c in enumerate(Cfull.columns)}
    ci = np.array([cc.get(s, -1) for s in paired])
    Call = np.full((len(genes_all), n), np.nan)
    cidx = np.array([g in Cfull.index for g in genes_all])
    if cidx.sum() and (ci >= 0).any():
        rws = np.where(cidx)[0]
        cls = np.where(ci >= 0)[0]
        Call[np.ix_(rws, cls)] = Cfull.loc[[g for g in genes_all if g in Cfull.index]].values[:, ci[cls]]
    # z 变体
    scores = pd.read_csv(os.path.join(BASE, f"{cancer}_m6a_scores.tsv"), sep="\t").set_index("sample")
    z_main = scores.loc[paired, "ssgsea_main_z"].values.astype(float)
    def znorm(v):
        return (v - v.mean()) / v.std(ddof=1)
    z_main = znorm(z_main)
    # 16基因表达 → PC1 / 均值z / 18基因
    g16 = ["METTL3","METTL14","WTAP","RBM15","ZC3H13","KIAA1429","YTHDF1","YTHDF2","YTHDF3",
           "YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3","HNRNPC","HNRNPA2B1"]
    Ye = d["Y"]
    E = np.array([Ye.loc[g, paired].values.astype(float) if g in Ye.index else np.full(n, np.nan) for g in g16 + ["FTO", "ALKBH5"]])
    Ez = (E - np.nanmean(E, 1, keepdims=True)) / np.nanstd(E, 1, ddof=1, keepdims=True)
    z_meanz = znorm(np.nanmean(Ez[:16], axis=0))
    X = Ez[:16].T
    X = X[~np.isnan(X).any(axis=1)]
    U, S, Vt = np.linalg.svd(X - X.mean(0), full_matrices=False)
    pc1 = np.full(n, np.nan)
    pc1[~np.isnan(Ez[:16]).any(axis=0)] = (X - X.mean(0)) @ Vt[0]
    if np.corrcoef(pc1[~np.isnan(pc1)], z_meanz[~np.isnan(pc1)])[0, 1] < 0:
        pc1 = -pc1
    z_pc1 = znorm(pc1)
    z_18 = znorm(np.nanmean(np.vstack([Ez[:16], -Ez[16:]]), axis=0))
    # HMS 集合（主与S2变体）
    hms_main = hms.loc[hms.HMS, "gene"].tolist()
    def hms_set(rho_thr):
        return hms.loc[hms.A1 & hms.A2 & hms.A4 & hms.A5 & (hms.rho <= rho_thr) & (hms.fdr <= 0.05), "gene"].tolist()
    gidx = {g: i for i, g in enumerate(genes_all)}
    rng = np.random.default_rng(42)

    def point(genes, z, M_thr=None, W_extra=None, Pv="cpe", model6=True):
        gi = np.array([gidx[g] for g in genes])
        Mv = Mall[gi] if M_thr is None else (Mall[gi] >= M_thr).astype(float)
        Yv, Cv = Yall[gi], Call[gi]
        W = ~(np.isnan(Mall[gi]) | np.isnan(Yv) | np.isnan(Cv))
        if W_extra is not None:
            W &= W_extra
        Pvv = Pv_cpe if Pv == "cpe" else (np.nan_to_num(Pv_abs) if Pv == "abs" else None)
        if Pv == "abs":
            W &= abs_ok[None, :]
        inc = W.sum(1) >= 30
        if inc.sum() == 0:
            return dict(S_c=np.nan, se=np.nan, frac_pos=np.nan, perm_p=np.nan, n_genes=0)
        W2 = W[inc]
        st, mats = make_static(W2, Mv[inc], Yv[inc], Cv[inc], Pvv if model6 else None)
        return run_point(rng, z, st, mats, W2, Pvv if model6 else None)

    rows = []
    # 主（一致性核对）
    r = point(hms_main, z_main); rows.append(("S_main", "主分析", "16基因ssGSEA/连续M/CPE/中位数", r))
    # S1 二分化M变体（模块B象限见S1B）
    for thr in [0.25, 0.3, 0.4]:
        r = point(hms_main, z_main, M_thr=thr)
        rows.append((f"S1_M{thr}", "S1", f"模块C二分化M≥{thr}", r))
    # S1B 象限（模块B）：Q1−Q2中位数（描述性）
    for thr in [0.25, 0.3, 0.4]:
        gi = np.array([gidx[g] for g in hms_main])
        Mv, Yv = Mall[gi], Yall[gi]
        hi = z_main >= np.median(z_main)
        mhi = Mv >= thr
        e1 = np.where(mhi & hi[None, :], Yv, np.nan)
        e2 = np.where(mhi & ~hi[None, :], Yv, np.nan)
        with np.errstate(all="ignore"):
            dq = np.nanmedian(np.nanmean(e1, 1) - np.nanmean(e2, 1))
        rows.append((f"S1B_Q{thr}", "S1", f"模块B象限Q1−Q2中位数(thr={thr})",
                     dict(S_c=dq, se=np.nan, frac_pos=np.nan, perm_p=np.nan, n_genes=len(hms_main))))
    # S2
    for thr, tag in [(-0.15, "r015"), (-0.3, "r030")]:
        r = point(hms_set(thr), z_main)
        rows.append((f"S2_{tag}", "S2", f"模块A ρ≤{thr}", r))
    # S3 上下三分位
    lo33, hi67 = np.percentile(z_main, [33.333, 66.667])
    Wt = ((z_main <= lo33) | (z_main >= hi67))[None, :]
    r = point(hms_main, z_main, W_extra=Wt)
    rows.append(("S3_tertile", "S3", "m6A上/下三分位", r))
    # S4
    r = point(hms_main, np.nan_to_num(z_pc1)); rows.append(("S4_PC1", "S4", "PC1评分", r))
    r = point(hms_main, z_meanz); rows.append(("S4_meanz", "S4", "均值z评分", r))
    # S5 剔除扩增样本
    r = point(hms_main, z_main, W_extra=(Call[np.array([gidx[g] for g in hms_main])] <= 0))
    rows.append(("S5_noamp", "S5", "剔除GISTIC>0样本", r))
    # S6
    r = point(hms_main, z_main, Pv="none", model6=False); rows.append(("S6_nopurity", "S6", "无纯度项", r))
    r = point(hms_main, z_main, Pv="abs"); rows.append(("S6_absolute", "S6", "ABSOLUTE纯度", r))
    # S10
    r = point(hms_main, z_18); rows.append(("S10_18gene", "S10", "18基因eraser取负均值z", r))
    out = pd.DataFrame([{"cancer": cancer, "grid": g, "dim": dm, "desc": ds, **r} for g, dm, ds, r in rows])
    out.to_csv(os.path.join(OUT, f"_sens_{cancer}.tsv"), sep="\t", index=False)
    # S9：十分位分层 + 匹配对照
    gi = np.array([gidx[g] for g in hms_main])
    W = ~(np.isnan(Mall[gi]) | np.isnan(Yall[gi]) | np.isnan(Call[gi]))
    inc = W.sum(1) >= 30
    s9rows = []
    if inc.sum() >= 5:
        st, mats = make_static(W[inc], Mall[gi][inc], Yall[gi][inc], Call[gi][inc], Pv_cpe)
        b3 = solve_all_p(st, z_main, W[inc], *mats, Pv_cpe)[:, 3]
        genes_inc = [g for g, k in zip(hms_main, inc) if k]
        med_yn = hms.set_index("gene").loc[genes_inc, "medTPM_normal_log2p1"].values
        dec = pd.qcut(pd.Series(med_yn).rank(method="first"), 10, labels=False)
        for dd in range(10):
            if (dec == dd).sum() >= 3:
                s9rows.append({"cancer": cancer, "stratum": f"decile_{dd+1}",
                               "n_genes": int((dec == dd).sum()),
                               "S_c": float(np.median(b3[dec == dd]))})
        # 匹配对照：A1通过但非HMS的基因，按长度+外显子数1:1匹配
        cov = pd.read_csv(os.path.join(ROOT, "data", "processed", "gencode_v22_gene_covariates.tsv"), sep="\t")
        cov = cov.drop_duplicates("symbol").set_index("symbol")
        ctrl_cand = hms.loc[hms.A1 & ~hms.HMS & hms.gene.isin(cov.index), "gene"].tolist()
        hms_cov = cov.loc[[g for g in genes_inc if g in cov.index]]
        tgt = np.log10(hms_cov.max_tx_len.values), hms_cov.n_exon_longest.values
        ctrl_cov = cov.loc[ctrl_cand]
        used = set(); ctrl_genes = []
        zt = [(tgt[0] - tgt[0].mean()) / tgt[0].std(), (tgt[1] - tgt[1].mean()) / max(tgt[1].std(), 1e-9)]
        zc = [(np.log10(ctrl_cov.max_tx_len.values) - tgt[0].mean()) / tgt[0].std(),
              (ctrl_cov.n_exon_longest.values - tgt[1].mean()) / max(tgt[1].std(), 1e-9)]
        for k in range(len(genes_inc)):
            dist = (zc[0] - zt[0][k]) ** 2 + (zc[1] - zt[1][k]) ** 2
            order = np.argsort(dist)
            for j in order:
                if ctrl_cand[j] not in used:
                    used.add(ctrl_cand[j]); ctrl_genes.append(ctrl_cand[j]); break
        if len(ctrl_genes) >= 5:
            r = point(ctrl_genes, z_main)
            s9rows.append({"cancer": cancer, "stratum": "matched_control",
                           "n_genes": len(ctrl_genes), "S_c": r["S_c"]})
        s9rows.append({"cancer": cancer, "stratum": "HMS_all",
                       "n_genes": int(inc.sum()), "S_c": float(np.median(b3))})
    pd.DataFrame(s9rows).to_csv(os.path.join(OUT, f"_sens9_{cancer}.tsv"), sep="\t", index=False)
    logrec(step="sens_cancer", cancer=cancer, points=len(rows), elapsed_s=round(time.time() - t0, 1))
logrec(step="done", elapsed_s=round(time.time() - t00, 1))
