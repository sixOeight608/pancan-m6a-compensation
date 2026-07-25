#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
04_quadrant_stats.py — 四象限划分与核心统计检验
- 5mC high/low: 启动子甲基化均值 中位数(主) / Q1Q3 / 40-60分位(敏感性)
- m6A 定义: strict(主) / loose / tissue-specific (COAD,READ→colorectal; UCEC→endometrial)
- 主检验: 5mC-high象限内 m6A+ vs m6A−, 指标A/B/C, Wilcoxon + 10000次置换
- 交互检验: 指标 ~ m6A * methyl_high (OLS + HC3)
- FDR: 主家族(strict×median, 3癌种×3指标) BH 校正
输出: results/tables/main_tests.tsv, interaction_tests.tsv, results/figures/*.png
随机种子 42。
"""
import os, json, time, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import mannwhitney_p, ols_hc3

np.random.seed(42)
ROOT = r"D:\DNARNAme\任务001"
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
PROC = os.path.join(ROOT, "data", "processed")
LOGJ = os.path.join(ROOT, "logs", "04_log.jsonl")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

CANCERS = ["COAD", "READ", "UCEC"]
TISSUE_COL = {"COAD": "m6a_tissue_colorectal", "READ": "m6a_tissue_colorectal", "UCEC": "m6a_tissue_endometrial",
              "LUAD": "m6a_tissue_lung", "LUSC": "m6a_tissue_lung", "ESCA": "m6a_tissue_esophagus",
              "LIHC": "m6a_tissue_liver"}
# 无组织特异集的癌种: 组织集列不存在, 用 loose(全人源并集) 作为第三口径并在日志注明
NO_TISSUE = {"STAD", "BRCA", "KIRC", "HNSC", "BLCA"}
METRICS = {"A": "median_residual", "B": "beta_methyl", "C": "mean_expr_adj"}
N_PERM, N_BOOT = 10000, 1000

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False))

# ---------------- m6A lookup ----------------
def load_m6a():
    df = pd.read_csv(os.path.join(PROC, "m6a_gene_sets.tsv"), sep="\t")
    df["gene_upper"] = df.gene_name.str.upper()
    # token 展开: "-|-|-|AGAP11" -> AGAP11 等所有token
    rows = {}
    for i, name in enumerate(df.gene_upper):
        for tok in str(name).split("|"):
            tok = tok.strip()
            if tok in ("", "-"):
                continue
            if tok not in rows:
                rows[tok] = i
            else:
                # 冲突时保留 m6A 证据更强的行 (strict>loose)
                j = rows[tok]
                if df.m6a_strict.iloc[i] > df.m6a_strict.iloc[j]:
                    rows[tok] = i
    return df, rows

# ---------------- 检验 ----------------
def cohens_d(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    return (a.mean() - b.mean()) / sp if sp > 0 else np.nan

def perm_p(v, lab, n_perm=N_PERM):
    """双侧置换 p, stat=median(v[lab])-median(v[~lab]); 向量化分批"""
    v = np.asarray(v, float); lab = np.asarray(lab, bool)
    np_ = int(lab.sum()); nm = int((~lab).sum())
    if np_ < 5 or nm < 5:
        return np.nan
    obs = np.median(v[lab]) - np.median(v[~lab])
    mask = lab
    n = len(v)
    cnt = 0
    B = 2000
    rng = np.random.default_rng(42)
    for _ in range(0, n_perm, B):
        b = min(B, n_perm - _)
        idx = np.argsort(rng.random((b, n)), axis=1)
        P = v[idx]
        stat = np.median(P[:, mask], axis=1) - np.median(P[:, ~mask], axis=1)
        cnt += int((np.abs(stat) >= abs(obs) - 1e-15).sum())
    return (cnt + 1) / (n_perm + 1), obs

def boot_d_ci(a, b, n_boot=N_BOOT):
    rng = np.random.default_rng(42)
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    ia = rng.integers(0, na, (n_boot, na))
    ib = rng.integers(0, nb, (n_boot, nb))
    A, B = a[ia], b[ib]
    sp = np.sqrt(((na - 1) * A.var(axis=1, ddof=1) + (nb - 1) * B.var(axis=1, ddof=1)) / (na + nb - 2))
    d = np.where(sp > 0, (A.mean(axis=1) - B.mean(axis=1)) / np.maximum(sp, 1e-12), np.nan)
    d = d[~np.isnan(d)]
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))

def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out

# ---------------- 主流程 ----------------
def main():
    t0 = time.time()
    cancers = sys.argv[1:] if len(sys.argv) > 1 else CANCERS
    append_mode = cancers != CANCERS
    m6a_df, m6a_rows = load_m6a()
    main_rows, inter_rows = [], []
    for cancer in cancers:
        gm = pd.read_csv(os.path.join(TAB, f"{cancer}_gene_model.tsv"), sep="\t")
        gm["gene_upper"] = gm.gene.str.upper()
        idx = gm.gene_upper.map(m6a_rows)
        n_matched = int(idx.notna().sum())
        logrec(step="04_m6a_merge", cancer=cancer, genes=len(gm), m6a_matched=n_matched,
               match_rate=round(n_matched / len(gm), 4), m6a_unmatched=int(idx.isna().sum()))
        gm = gm.loc[idx.notna()].copy()
        m6sub = m6a_df.iloc[idx[idx.notna()].astype(int).to_numpy()].reset_index(drop=True)
        gm["m6a_strict"] = m6sub.m6a_strict.to_numpy()
        gm["m6a_loose"] = m6sub.m6a_loose.to_numpy()
        mdefs_median = ["strict", "loose"]
        if cancer in TISSUE_COL:
            gm["m6a_tissue"] = m6sub[TISSUE_COL[cancer]].to_numpy()
            mdefs_median.append("tissue")
        elif cancer in NO_TISSUE:
            logrec(step="04_tissue_fallback", cancer=cancer,
                   note=f"{cancer} 无组织特异 m6A 集（colorectal/endometrial/lung/esophagus/liver 之外的癌种），第三口径省略；loose(全人源并集) 即为最宽口径")

        x = gm.promoter_methyl_mean.to_numpy()
        th_defs = {
            "median": (x >= np.median(x), x < np.median(x)),
            "Q1Q3": (x >= np.percentile(x, 75), x < np.percentile(x, 25)),
            "P40_60": (x >= np.percentile(x, 60), x < np.percentile(x, 40)),
        }
        for th_name, (hi, lo) in th_defs.items():
            for mdef in (mdefs_median if th_name == "median" else ["strict"]):
                lab_all = gm[f"m6a_{mdef}"].to_numpy() == 1
                for mk, mcol in METRICS.items():
                    v = gm[mcol].to_numpy()
                    vh, lh = v[hi], lab_all[hi]
                    a, b = vh[lh], vh[~lh]
                    wp, _ = mannwhitney_p(a, b)
                    pp, obs_diff = perm_p(vh, lh)
                    d = cohens_d(a, b)
                    ci = boot_d_ci(a, b)
                    main_rows.append({
                        "cancer": cancer, "threshold": th_name, "m6a_def": mdef, "metric": mk,
                        "n_high": int(hi.sum()), "n_m6a_pos": int(lh.sum()), "n_m6a_neg": int((~lh).sum()),
                        "median_pos": float(np.median(a)), "median_neg": float(np.median(b)),
                        "median_diff": float(obs_diff), "cohens_d": float(d),
                        "d_ci_lo": ci[0], "d_ci_hi": ci[1],
                        "wilcoxon_p": wp, "perm_p": pp,
                    })
                # 交互检验 (仅 median 阈值, 每 m6A 定义 × 指标)
                if th_name == "median":
                    for mk, mcol in METRICS.items():
                        sub = gm[[mcol]].copy()
                        sub["m6a"] = lab_all.astype(float)
                        sub["hi"] = hi.astype(float)
                        sub["inter"] = sub.m6a * sub.hi
                        X = np.column_stack([np.ones(len(sub)), sub.m6a, sub.hi, sub.inter])
                        b_, se_, p_ = ols_hc3(sub[mcol].to_numpy(), X)
                        inter_rows.append({
                            "cancer": cancer, "m6a_def": mdef, "metric": mk,
                            "beta_m6a": b_[1], "p_m6a": p_[1],
                            "beta_high": b_[2], "p_high": p_[2],
                            "beta_interaction": b_[3], "se_interaction": se_[3], "p_interaction": p_[3],
                        })
        logrec(step="04_tests_done", cancer=cancer, elapsed_s=round(time.time() - t0, 1))

    mt_new = pd.DataFrame(main_rows)
    # FDR: 主家族 strict × median（每癌种×3指标）；追加模式下新批次独立校正，不改写既有癌种的 FDR
    prim = (mt_new.threshold == "median") & (mt_new.m6a_def == "strict")
    mt_new["fdr_primary_family"] = np.nan
    mt_new.loc[prim, "fdr_primary_family"] = bh_fdr(mt_new.loc[prim, "perm_p"].to_numpy())
    mt_new["fdr_all_tests"] = bh_fdr(mt_new.perm_p.to_numpy())
    it_new = pd.DataFrame(inter_rows)
    it_new["fdr_interaction_strict"] = np.nan
    s = it_new.m6a_def == "strict"
    it_new.loc[s, "fdr_interaction_strict"] = bh_fdr(it_new.loc[s, "p_interaction"].to_numpy())
    mt_path = os.path.join(TAB, "main_tests.tsv")
    it_path = os.path.join(TAB, "interaction_tests.tsv")
    if append_mode and os.path.exists(mt_path):
        mt_old = pd.read_csv(mt_path, sep="\t")
        mt_old = mt_old[~mt_old.cancer.isin(cancers)]
        mt = pd.concat([mt_old, mt_new], ignore_index=True)
    else:
        mt = mt_new
    if append_mode and os.path.exists(it_path):
        it_old = pd.read_csv(it_path, sep="\t")
        it_old = it_old[~it_old.cancer.isin(cancers)]
        it = pd.concat([it_old, it_new], ignore_index=True)
    else:
        it = it_new
    mt.to_csv(mt_path, sep="\t", index=False)
    it.to_csv(it_path, sep="\t", index=False)
    logrec(step="04_fdr", cancers=cancers, append_mode=append_mode,
           primary_family=f"strict×median, {int(prim.sum())} tests(本批次)", all_tests_new=len(mt_new),
           total_rows_main=len(mt), total_rows_interaction=len(it),
           note=("ESCA: tissue_esophagus 集仅 2 个 meRIP 条件，组织特异口径覆盖浅；同时报告 loose（全人源并集）口径作为主要参照"
                 if "ESCA" in cancers else None),
           elapsed_s=round(time.time() - t0, 1))
    make_figures(cancers)

# ---------------- 图 ----------------
def _kde(v, grid):
    v = np.asarray(v, float)
    v = v[~np.isnan(v)]
    n = len(v)
    if n < 3:
        return np.zeros_like(grid)
    sd = v.std(ddof=1) or 1e-6
    bw = 1.06 * sd * n ** (-0.2)
    z = (grid[:, None] - v[None, :]) / bw
    k = np.exp(-0.5 * z * z).sum(axis=1) / (n * bw * np.sqrt(2 * np.pi))
    return k

def make_figures(cancers=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if cancers is None:
        cancers = CANCERS
    m6a_df, m6a_rows = load_m6a()
    for cancer in cancers:
        gm = pd.read_csv(os.path.join(TAB, f"{cancer}_gene_model.tsv"), sep="\t")
        gm["gene_upper"] = gm.gene.str.upper()
        idx = gm.gene_upper.map(m6a_rows)
        gm = gm.loc[idx.notna()].copy()
        m6sub = m6a_df.iloc[idx[idx.notna()].astype(int).to_numpy()].reset_index(drop=True)
        lab = (m6sub.m6a_strict.to_numpy() == 1)
        x = gm.promoter_methyl_mean.to_numpy()
        med = np.median(x)
        hi = x >= med
        # --- scatter
        fig, ax = plt.subplots(figsize=(7, 6))
        ax.scatter(x[~lab], gm.mean_log2fpkm[~lab], s=6, alpha=0.35, c="#888888", label=f"m6A- (n={(~lab).sum()})")
        ax.scatter(x[lab], gm.mean_log2fpkm[lab], s=6, alpha=0.45, c="#d62728", label=f"m6A+ strict (n={lab.sum()})")
        ax.axvline(med, ls="--", c="k", lw=1)
        ax.set_xlabel("Promoter methylation (mean beta)")
        ax.set_ylabel("Mean log2(FPKM+1)")
        ax.set_title(f"{cancer}: 5mC x expression, colored by m6A")
        ax.legend(markerscale=3, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, f"{cancer}_quadrant_scatter.png"), dpi=300)
        plt.close(fig)
        # --- violin (四象限 指标A)
        groups = [("5mC-high\nm6A+", gm.median_residual[hi & lab]),
                  ("5mC-high\nm6A-", gm.median_residual[hi & ~lab]),
                  ("5mC-low\nm6A+", gm.median_residual[~hi & lab]),
                  ("5mC-low\nm6A-", gm.median_residual[~hi & ~lab])]
        fig, ax = plt.subplots(figsize=(7, 6))
        colors = ["#d62728", "#f0a3a3", "#1f77b4", "#a6c8e0"]
        for i, (name, vals) in enumerate(groups):
            vals = vals.to_numpy()
            grid = np.linspace(vals.min(), vals.max(), 200)
            k = _kde(vals, grid)
            k = k / k.max() * 0.35
            ax.fill_betweenx(grid, i - k, i + k, color=colors[i], alpha=0.6)
            q1, q2, q3 = np.percentile(vals, [25, 50, 75])
            ax.plot([i - 0.08, i + 0.08], [q2, q2], c="k", lw=2)
            ax.add_patch(plt.Rectangle((i - 0.08, q1), 0.16, q3 - q1, fill=False, ec="k"))
            ax.text(i, vals.min(), f"n={len(vals)}", ha="center", va="top", fontsize=8)
        ax.set_xticks(range(4))
        ax.set_xticklabels([g[0] for g in groups], fontsize=9)
        ax.set_ylabel("Metric A: median residual")
        ax.set_title(f"{cancer}: expression residual by quadrant")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, f"{cancer}_residual_violin.png"), dpi=300)
        plt.close(fig)
    logrec(step="04_figures", files=[f"{c}_quadrant_scatter.png" for c in cancers] +
                                    [f"{c}_residual_violin.png" for c in cancers])

if __name__ == "__main__":
    main()
