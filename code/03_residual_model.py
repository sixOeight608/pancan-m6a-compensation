#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
03_residual_model.py — 表达残差模型（每癌种每基因 OLS，Frisch–Waugh 向量化）
模型: log2FPKM ~ 启动子甲基化 + CPE纯度 + 性别 + 分期(有序1-4)
协变量纳入规则: 该协变量在匹配队列覆盖率>=90%才纳入；纳入后按complete-case剔除缺失样本；
               覆盖率<90%则整体剔除该协变量并在日志说明。
输出: results/tables/{CANCER}_gene_model.tsv
随机种子 42。
"""
import os, json, time, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import t_p_two_sided

np.random.seed(42)
ROOT = r"D:\DNARNAme\任务001"
PROC = os.path.join(ROOT, "data", "processed")
TAB = os.path.join(ROOT, "results", "tables")
LOGJ = os.path.join(ROOT, "logs", "03_log.jsonl")
os.makedirs(TAB, exist_ok=True)

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False))

def run_cancer(cancer):
    t0 = time.time()
    # ---- load
    matched = pd.read_csv(os.path.join(PROC, f"{cancer}_samples_matched.tsv"), sep="\t")
    prom = pd.read_csv(os.path.join(PROC, f"{cancer}_methyl_promoter.tsv"), sep="\t", index_col=0)
    body = pd.read_csv(os.path.join(PROC, f"{cancer}_methyl_body.tsv"), sep="\t", index_col=0)
    expr = pd.read_csv(os.path.join(PROC, f"{cancer}_expr_log2fpkm.tsv"), sep="\t", index_col=0)
    symbols = expr["symbol"]
    expr = expr.drop(columns=["symbol"])

    # ---- covariate inclusion rule (>=90% coverage)
    matched = matched.copy()
    for col in ["CPE", "ABSOLUTE", "ESTIMATE", "LUMP", "IHC"]:
        matched[col] = pd.to_numeric(matched[col], errors="coerce")
    matched["gender_bin"] = matched["gender"].str.lower().map({"male": 1.0, "female": 0.0})
    cov_rule = {}
    use_stage = matched["stage_main"].notna().mean() >= 0.90
    use_gender = matched["gender_bin"].notna().mean() >= 0.90
    cov_rule["stage"] = "纳入(覆盖率%.1f%%)" % (100 * matched["stage_main"].notna().mean()) if use_stage \
        else "整体剔除(覆盖率仅%.1f%%<90%%)" % (100 * matched["stage_main"].notna().mean())
    cov_rule["gender"] = "纳入(覆盖率%.1f%%)" % (100 * matched["gender_bin"].notna().mean()) if use_gender \
        else "整体剔除(覆盖率仅%.1f%%<90%%)" % (100 * matched["gender_bin"].notna().mean())
    stage_map = {"I": 1.0, "II": 2.0, "III": 3.0, "IV": 4.0}
    matched["stage_ord"] = matched["stage_main"].map(stage_map)

    # ---- complete-case samples
    req = ["CPE"]
    if use_gender:
        req.append("gender_bin")
    if use_stage:
        req.append("stage_ord")
    cc = matched.dropna(subset=req)
    n_matched, n_cc = len(matched), len(cc)

    ms = list(cc["sample"])        # 甲基化条码(16字符)
    es = list(cc["expr_sample"])   # 表达条码
    # 设计矩阵: [1, purity, (gender), (stage)]
    cols = [np.ones(n_cc), pd.to_numeric(cc["CPE"], errors="coerce").to_numpy(dtype=float)]
    cnames = ["intercept", "purity"]
    if use_gender:
        cols.append(pd.to_numeric(cc["gender_bin"], errors="coerce").to_numpy(dtype=float)); cnames.append("gender")
    if use_stage:
        cols.append(pd.to_numeric(cc["stage_ord"], errors="coerce").to_numpy(dtype=float)); cnames.append("stage")
    C = np.column_stack(cols)                      # n × k
    # 共线性保护: 方差为0的协变量剔除 (如UCEC全女性)
    keep_cols = [0] + [j for j in range(1, len(cnames)) if np.nanvar(C[:, j]) > 0]
    dropped_degenerate = [cnames[j] for j in range(1, len(cnames)) if j not in keep_cols]
    if dropped_degenerate:
        C = C[:, keep_cols]
        cnames = [cnames[j] for j in keep_cols]
    k = C.shape[1]

    # ---- common genes
    genes = sorted(set(prom.index) & set(symbols.str.upper()))
    sym_upper = symbols.str.upper()
    expr_idx = pd.Index(sym_upper)
    # 表达矩阵按 symbol.upper 对齐 (注意重复symbol: 取第一个)
    expr_u = expr.copy(); expr_u.index = expr_idx
    expr_u = expr_u[~expr_u.index.duplicated(keep="first")]
    n_dup_sym = int(expr_u.index.duplicated().sum()) + int((symbols.str.upper().duplicated()).sum()) - int(expr_u.index.duplicated().sum())
    genes = [g for g in genes if g in expr_u.index]
    n_genes = len(genes)

    M = prom.loc[genes, ms].to_numpy(dtype=np.float64)     # g × n 启动子甲基化
    Y = expr_u.loc[genes, es].to_numpy(dtype=np.float64)   # g × n 表达
    body_mean = body.reindex(genes)[ms].mean(axis=1).to_numpy()
    prom_mean = np.nanmean(M, axis=1)
    raw_mean = np.nanmean(Y, axis=1)

    # ---- gene filter: 方差为0 / 有效样本<30
    var_m = np.nanvar(M, axis=1)
    var_y = np.nanvar(Y, axis=1)
    n_ok = (~np.isnan(M)).sum(axis=1)
    keep = (var_m > 0) & (var_y > 0) & (n_ok >= 30)
    n_drop = int((~keep).sum())
    genes_k = [g for g, kk in zip(genes, keep) if kk]
    M, Y = M[keep], Y[keep]
    prom_mean, body_mean, raw_mean = prom_mean[keep], body_mean[keep], raw_mean[keep]

    # ---- Frisch–Waugh: 对 C 残差化
    # 处理 M/Y 中潜在 NaN: 用列(样本)级 complete —— 甲基化矩阵 NaN 极少; 简单用 nan 插补为基因均值
    def impute_row_nan(A):
        m = np.isnan(A)
        if m.any():
            rmean = np.nanmean(A, axis=1, keepdims=True)
            A = np.where(m, np.broadcast_to(rmean, A.shape), A)
        return A
    Mi, Yi = impute_row_nan(M), impute_row_nan(Y)
    n_imputed = int(np.isnan(M).sum()) + int(np.isnan(Y).sum())

    CtC_inv = np.linalg.inv(C.T @ C)
    Hm = C @ (CtC_inv @ (C.T @ Mi.T))          # g × n 拟合部分
    Hy = C @ (CtC_inv @ (C.T @ Yi.T))
    Mr = (Mi.T - Hm).T                          # g × n
    Yr = (Yi.T - Hy).T
    denom = (Mr * Mr).sum(axis=1)
    beta = (Mr * Yr).sum(axis=1) / denom        # 指标B
    Eps = Yr - beta[:, None] * Mr               # 残差 g × n
    dof = n_cc - k - 1
    sigma2 = (Eps * Eps).sum(axis=1) / dof
    se_beta = np.sqrt(sigma2 / denom)
    tstat = beta / se_beta
    p_beta = np.array([t_p_two_sided(t, dof) for t in tstat])
    med_resid = np.median(Eps, axis=1)          # 指标A
    # γ (协变量系数) 与截距: 对 y - beta*m 回归 C
    gamma = (CtC_inv @ (C.T @ (Yi - beta[:, None] * Mi).T)).T   # g × k
    intercept = gamma[:, 0]
    cbar = C.mean(axis=0)                        # [1, purity_bar, ...]
    mean_expr_adj = intercept + beta * prom_mean + (gamma[:, 1:] * cbar[1:]).sum(axis=1)  # 指标C

    out = pd.DataFrame({
        "gene": genes_k,
        "n_samples": n_cc,
        "intercept": intercept,
        "beta_methyl": beta,
        "se_beta": se_beta,
        "p_beta": p_beta,
        "median_residual": med_resid,
        "mean_expr_adj": mean_expr_adj,
        "promoter_methyl_mean": prom_mean,
        "body_methyl_mean": body_mean,
        "mean_log2fpkm": raw_mean,
    })
    out.to_csv(os.path.join(TAB, f"{cancer}_gene_model.tsv"), sep="\t", index=False)
    logrec(step="03_residual_model", cancer=cancer,
           matched_samples=n_matched, complete_case_samples=n_cc,
           covariates="+".join(cnames), stage_rule=cov_rule["stage"], gender_rule=cov_rule["gender"],
           dropped_degenerate_covariates=dropped_degenerate,
           genes_common=n_genes, genes_dropped_zero_var_or_lt30=n_drop,
           genes_out=len(genes_k), nan_cells_imputed_to_gene_mean=n_imputed,
           note="指标C在数学上≈原始均值(OLS过均值点恒等式)，仍按模型公式计算",
           elapsed_s=round(time.time() - t0, 1))

if __name__ == "__main__":
    for c in ([sys.argv[1]] if len(sys.argv) > 1 else ["COAD", "READ", "UCEC"]):
        run_cancer(c)
