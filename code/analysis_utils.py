#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""analysis_utils.py — 05/06 共享: 数据加载、残差模型重建、组间/配对检验"""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import mannwhitney_p, norm_sf

ROOT = r"D:\DNARNAme\任务001"
PROC = os.path.join(ROOT, "data", "processed")
TAB = os.path.join(ROOT, "results", "tables")

# ---------------- m6A lookup ----------------
def load_m6a():
    df = pd.read_csv(os.path.join(PROC, "m6a_gene_sets.tsv"), sep="\t")
    df["gene_upper"] = df.gene_name.str.upper()
    rows = {}
    for i, name in enumerate(df.gene_upper):
        for tok in str(name).split("|"):
            tok = tok.strip()
            if tok in ("", "-"):
                continue
            if tok not in rows or df.m6a_strict.iloc[i] > df.m6a_strict.iloc[rows[tok]]:
                rows[tok] = i
    return df, rows

# ---------------- 效应量/检验 ----------------
def cohens_d(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    if na < 3 or nb < 3:
        return np.nan
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    return (a.mean() - b.mean()) / sp if sp > 0 else np.nan

def boot_d_ci(a, b, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    ia = rng.integers(0, na, (n_boot, na)); ib = rng.integers(0, nb, (n_boot, nb))
    A, B = a[ia], b[ib]
    sp = np.sqrt(((na - 1) * A.var(axis=1, ddof=1) + (nb - 1) * B.var(axis=1, ddof=1)) / (na + nb - 2))
    d = np.where(sp > 1e-12, (A.mean(axis=1) - B.mean(axis=1)) / np.maximum(sp, 1e-12), np.nan)
    d = d[~np.isnan(d)]
    if len(d) < 50:
        return np.nan, np.nan
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))

def perm_p(v, lab, n_perm=10000, seed=42):
    v = np.asarray(v, float); lab = np.asarray(lab, bool)
    if lab.sum() < 5 or (~lab).sum() < 5:
        return np.nan, np.nan
    obs = np.median(v[lab]) - np.median(v[~lab])
    n = len(v); cnt = 0; B = 2000
    rng = np.random.default_rng(seed)
    for _ in range(0, n_perm, B):
        b = min(B, n_perm - _)
        idx = np.argsort(rng.random((b, n)), axis=1)
        P = v[idx]
        stat = np.median(P[:, lab], axis=1) - np.median(P[:, ~lab], axis=1)
        cnt += int((np.abs(stat) >= abs(obs) - 1e-15).sum())
    return (cnt + 1) / (n_perm + 1), obs

def compare_groups(v, lab, n_perm=10000):
    """非配对: m6A+(lab=True) vs m6A- 全套统计量"""
    v = np.asarray(v, float); lab = np.asarray(lab, bool)
    a, b = v[lab], v[~lab]
    a = a[~np.isnan(a)]; b = b[~np.isnan(b)]
    wp, _ = mannwhitney_p(a, b)
    pp, mdiff = perm_p(v[~np.isnan(v)], lab[~np.isnan(v)], n_perm)
    d = cohens_d(a, b)
    lo, hi = boot_d_ci(a, b)
    return {"n_pos": len(a), "n_neg": len(b),
            "median_pos": float(np.median(a)), "median_neg": float(np.median(b)),
            "median_diff": float(mdiff), "cohens_d": float(d),
            "d_ci_lo": lo, "d_ci_hi": hi, "wilcoxon_p": wp, "perm_p": pp}

def signed_rank_p(d):
    """Wilcoxon 符号秩 (正态近似+打结校正, 双侧)"""
    d = np.asarray(d, float); d = d[d != 0]
    n = len(d)
    if n < 10:
        return np.nan
    r = np.argsort(np.argsort(np.abs(d))) + 1.0
    # 平均秩(打结)
    ad = np.abs(d)
    order = np.argsort(ad, kind="mergesort")
    ranks = np.empty(n); ranks[order] = np.arange(1, n + 1)
    sv = ad[order]; i = 0; tie = 0.0
    while i < n:
        j = i
        while j + 1 < n and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + 1 + j + 1) / 2.0
            t = j - i + 1; tie += t ** 3 - t
        i = j + 1
    W = ranks[d > 0].sum()
    mu = n * (n + 1) / 4.0
    sigma = np.sqrt((n * (n + 1) * (2 * n + 1) - tie / 2.0) / 24.0)
    z = (W - mu) / sigma
    return min(1.0, 2.0 * norm_sf(abs(z)))

def signflip_perm_p(d, n_perm=10000, seed=42):
    d = np.asarray(d, float)
    d = d[~np.isnan(d)]
    n = len(d)
    if n < 10:
        return np.nan
    obs = np.median(d)
    rng = np.random.default_rng(seed)
    cnt = 0; B = 2000
    for _ in range(0, n_perm, B):
        b = min(B, n_perm - _)
        signs = rng.choice([-1.0, 1.0], size=(b, n))
        stat = np.median(signs * d[None, :], axis=1)
        cnt += int((np.abs(stat) >= abs(obs) - 1e-15).sum())
    return (cnt + 1) / (n_perm + 1)

def paired_compare(diffs, n_perm=10000):
    d = np.asarray(diffs, float); d = d[~np.isnan(d)]
    n = len(d)
    dz = d.mean() / d.std(ddof=1) if d.std(ddof=1) > 0 else np.nan
    rng = np.random.default_rng(42)
    ib = rng.integers(0, n, (1000, n))
    D = d[ib]
    sd = D.std(axis=1, ddof=1)
    z = np.where(sd > 1e-12, D.mean(axis=1) / np.maximum(sd, 1e-12), np.nan)
    z = z[~np.isnan(z)]
    return {"n_pairs": n, "median_paired_diff": float(np.median(d)),
            "cohens_dz": float(dz),
            "dz_ci_lo": float(np.percentile(z, 2.5)), "dz_ci_hi": float(np.percentile(z, 97.5)),
            "signed_rank_p": signed_rank_p(d), "signflip_perm_p": signflip_perm_p(d, n_perm)}

def bh_fdr(p):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]; n = len(pv)
    order = np.argsort(pv)
    q = pv[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty(n); res[order] = np.minimum(q, 1.0)
    out[ok] = res
    return out

# ---------------- 癌种数据与残差模型 ----------------
class CancerData:
    def __init__(self, cancer):
        self.cancer = cancer
        self.matched = pd.read_csv(os.path.join(PROC, f"{cancer}_samples_matched.tsv"), sep="\t")
        for col in ["CPE", "ABSOLUTE", "ESTIMATE", "LUMP", "IHC"]:
            self.matched[col] = pd.to_numeric(self.matched[col], errors="coerce")
        self.matched["gender_bin"] = self.matched["gender"].str.lower().map({"male": 1.0, "female": 0.0})
        self.matched["stage_ord"] = self.matched["stage_main"].map({"I": 1.0, "II": 2.0, "III": 3.0, "IV": 4.0})
        self.prom = pd.read_csv(os.path.join(PROC, f"{cancer}_methyl_promoter.tsv"), sep="\t", index_col=0)
        self.body = pd.read_csv(os.path.join(PROC, f"{cancer}_methyl_body.tsv"), sep="\t", index_col=0)
        expr = pd.read_csv(os.path.join(PROC, f"{cancer}_expr_log2fpkm.tsv"), sep="\t", index_col=0)
        self.symbols = expr["symbol"]
        eu = expr.drop(columns=["symbol"])
        eu.index = self.symbols.str.upper()
        self.expr_u = eu[~eu.index.duplicated(keep="first")]

    def residual_model(self, sample_mask=None, methyl="promoter"):
        """重建 OLS 残差模型。sample_mask: bool array on self.matched; methyl: promoter|body"""
        cc = self.matched if sample_mask is None else self.matched[sample_mask]
        use_stage = cc["stage_ord"].notna().mean() >= 0.90
        use_gender = cc["gender_bin"].notna().mean() >= 0.90
        req = ["CPE"] + (["gender_bin"] if use_gender else []) + (["stage_ord"] if use_stage else [])
        cc = cc.dropna(subset=req)
        ms, es = list(cc["sample"]), list(cc["expr_sample"])
        cols = [np.ones(len(cc)), cc["CPE"].to_numpy(dtype=float)]
        if use_gender:
            cols.append(cc["gender_bin"].to_numpy(dtype=float))
        if use_stage:
            cols.append(cc["stage_ord"].to_numpy(dtype=float))
        C = np.column_stack(cols)
        keepc = [0] + [j for j in range(1, C.shape[1]) if np.nanvar(C[:, j]) > 0]
        C = C[:, keepc]
        k = C.shape[1]
        Mm = self.prom if methyl == "promoter" else self.body
        genes = sorted(set(Mm.index) & set(self.expr_u.index))
        M = Mm.loc[genes, ms].to_numpy(dtype=np.float64)
        Y = self.expr_u.loc[genes, es].to_numpy(dtype=np.float64)
        vm, vy = np.nanvar(M, axis=1), np.nanvar(Y, axis=1)
        n_ok = (~np.isnan(M)).sum(axis=1)
        keep = (vm > 0) & (vy > 0) & (n_ok >= 30)
        genes_k = [g for g, kk in zip(genes, keep) if kk]
        M, Y = M[keep], Y[keep]
        def imp(A):
            m = np.isnan(A)
            if m.any():
                rm = np.nanmean(A, axis=1, keepdims=True)
                A = np.where(m, np.broadcast_to(rm, A.shape), A)
            return A
        Mi, Yi = imp(M), imp(Y)
        CtC_inv = np.linalg.inv(C.T @ C)
        Mr = (Mi.T - C @ (CtC_inv @ (C.T @ Mi.T))).T
        Yr = (Yi.T - C @ (CtC_inv @ (C.T @ Yi.T))).T
        beta = (Mr * Yr).sum(axis=1) / (Mr * Mr).sum(axis=1)
        Eps = Yr - beta[:, None] * Mr
        gamma = (CtC_inv @ (C.T @ (Yi - beta[:, None] * Mi).T)).T
        cbar = C.mean(axis=0)
        out = pd.DataFrame({
            "gene": genes_k,
            "n_samples": len(cc),
            "beta_methyl": beta,
            "median_residual": np.median(Eps, axis=1),
            "mean_expr_adj": gamma[:, 0] + beta * np.nanmean(M, axis=1) + (gamma[:, 1:] * cbar[1:]).sum(axis=1),
            "methyl_mean": np.nanmean(M, axis=1),
            "mean_log2fpkm": np.nanmean(Y, axis=1),
        })
        return out, {"n_samples_used": len(cc), "n_genes": len(genes_k),
                     "use_stage": use_stage, "use_gender": use_gender}

    def reader_expr(self, genes_list):
        """每样本指定基因的平均 log2FPKM (matched 样本)"""
        avail = [g for g in genes_list if g in self.expr_u.index]
        if not avail:
            return None, []
        sub = self.expr_u.loc[avail]
        cols = [c for c in self.matched["expr_sample"] if c in sub.columns]
        m = sub[cols].mean(axis=0)
        return m, avail
