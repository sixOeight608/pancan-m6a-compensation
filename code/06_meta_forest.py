#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
06_meta_forest.py — 多癌种 meta 分析 (固定效应 + DerSimonian–Laird 随机效应)
效应量: Cohen's d (5mC-high象限 m6A+ vs m6A-, strict, 中位数阈值), 指标A/C
方差: (n1+n2)/(n1*n2) + d^2/(2(n1+n2))
输出: results/tables/meta_analysis.tsv, results/figures/meta_forest.png, logs/06_log.jsonl
"""
import os, json, time, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import norm_sf

np.random.seed(42)
ROOT = r"D:\DNARNAme\任务001"
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
LOGJ = os.path.join(ROOT, "logs", "06_log.jsonl")
os.makedirs(FIG, exist_ok=True)

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False))

def z_p(z):
    return min(1.0, 2.0 * norm_sf(abs(z)))

def meta_dl(d, v):
    """返回 dict: 固定/随机 汇总"""
    d = np.asarray(d, float); v = np.asarray(v, float)
    k = len(d)
    w = 1.0 / v
    d_fe = float((w * d).sum() / w.sum())
    v_fe = float(1.0 / w.sum())
    Q = float((w * (d - d_fe) ** 2).sum())
    dfq = k - 1
    c = w.sum() - (w ** 2).sum() / w.sum()
    if k < 2 or c <= 0:
        tau2, I2 = 0.0, 0.0
    else:
        tau2 = max(0.0, (Q - dfq) / c)
        I2 = max(0.0, (Q - dfq) / Q) * 100 if Q > 0 else 0.0
    wr = 1.0 / (v + tau2)
    d_re = float((wr * d).sum() / wr.sum())
    v_re = float(1.0 / wr.sum())
    return {"k": k, "d_fe": d_fe, "fe_lo": d_fe - 1.96 * np.sqrt(v_fe), "fe_hi": d_fe + 1.96 * np.sqrt(v_fe),
            "p_fe": z_p(d_fe / np.sqrt(v_fe)),
            "d_re": d_re, "re_lo": d_re - 1.96 * np.sqrt(v_re), "re_hi": d_re + 1.96 * np.sqrt(v_re),
            "p_re": z_p(d_re / np.sqrt(v_re)),
            "Q": Q, "Q_df": dfq, "tau2": tau2, "I2_pct": I2,
            "w_fe": (w / w.sum() * 100).tolist(), "w_re": (wr / wr.sum() * 100).tolist()}

GROUPS = {"GI(COAD/READ/ESCA)": ["COAD", "READ", "ESCA"],
          "Lung(LUAD/LUSC)": ["LUAD", "LUSC"],
          "Gyn(UCEC)": ["UCEC"]}

def main():
    t0 = time.time()
    mt = pd.read_csv(os.path.join(TAB, "main_tests.tsv"), sep="\t")

    def prep(mdef):
        prim = mt[(mt.threshold == "median") & (mt.m6a_def == mdef) & (mt.metric.isin(["A", "C"]))].copy()
        n1, n2 = prim.n_m6a_pos.to_numpy(float), prim.n_m6a_neg.to_numpy(float)
        prim["var_d"] = (n1 + n2) / (n1 * n2) + prim.cohens_d ** 2 / (2 * (n1 + n2))
        return prim

    def emit(rows, sub, res, setname, metric):
        for j, (_, r) in enumerate(sub.iterrows()):
            rows.append({"set": setname, "metric": metric, "cancer": r.cancer,
                         "n_pos": r.n_m6a_pos, "n_neg": r.n_m6a_neg,
                         "cohens_d": r.cohens_d, "var_d": r.var_d,
                         "ci_lo": r.d_ci_lo, "ci_hi": r.d_ci_hi,
                         "w_fe_pct": res["w_fe"][j], "w_re_pct": res["w_re"][j]})
        rows.append({"set": setname, "metric": metric, "cancer": "FIXED-EFFECT",
                     "cohens_d": res["d_fe"], "ci_lo": res["fe_lo"], "ci_hi": res["fe_hi"], "p": res["p_fe"]})
        rows.append({"set": setname, "metric": metric, "cancer": "RANDOM-EFFECTS (DL)",
                     "cohens_d": res["d_re"], "ci_lo": res["re_lo"], "ci_hi": res["re_hi"], "p": res["p_re"],
                     "Q": res["Q"], "Q_df": res["Q_df"], "tau2": res["tau2"], "I2_pct": res["I2_pct"]})

    rows = []
    panels = {}
    # ---------- 主分析: strict × 6癌种 ----------
    prim = prep("strict")
    for metric in ("A", "C"):
        sub = prim[prim.metric == metric].sort_values("cancer").reset_index(drop=True)
        res = meta_dl(sub.cohens_d.to_numpy(), sub.var_d.to_numpy())
        panels[metric] = (sub, res)
        emit(rows, sub, res, "main_strict_6ca", metric)
        logrec(step="meta", set="main_strict_6ca", metric=metric, k=res["k"],
               d_fe=round(res["d_fe"], 4), p_fe=res["p_fe"],
               d_re=round(res["d_re"], 4), re_ci=[round(res["re_lo"], 4), round(res["re_hi"], 4)],
               p_re=res["p_re"], Q=round(res["Q"], 3), I2_pct=round(res["I2_pct"], 1),
               tau2=round(res["tau2"], 5))
        # ---------- 亚组: 器官系统 ----------
        q_within = 0.0
        for gname, members in GROUPS.items():
            gsub = sub[sub.cancer.isin(members)].reset_index(drop=True)
            gres = meta_dl(gsub.cohens_d.to_numpy(), gsub.var_d.to_numpy())
            emit(rows, gsub, gres, f"subgroup_strict|{gname}", metric)
            q_within += gres["Q"]
            logrec(step="meta_subgroup", metric=metric, group=gname, k=gres["k"],
                   d_re=round(gres["d_re"], 4),
                   re_ci=[round(gres["re_lo"], 4), round(gres["re_hi"], 4)],
                   p_re=gres["p_re"], Q=round(gres["Q"], 3), I2_pct=round(gres["I2_pct"], 1))
        q_between = res["Q"] - q_within
        df_between = len(GROUPS) - 1
        p_between = float(np.exp(-q_between / 2)) if df_between == 2 else np.nan  # chi2(df=2) sf 闭式
        rows.append({"set": "subgroup_strict", "metric": metric, "cancer": "BETWEEN-GROUP",
                     "Q": q_between, "Q_df": df_between, "p": p_between})
        logrec(step="meta_subgroup_between", metric=metric, Q_between=round(q_between, 3),
               Q_df=df_between, p_between=p_between,
               note="Q_between = Q_total - ΣQ_within（固定效应权重），df=2 时 χ² 生存函数为闭式 exp(-x/2)")
    # ---------- 敏感性: 组织特异 m6A 口径 ----------
    prim_t = prep("tissue")
    for metric in ("A", "C"):
        sub = prim_t[prim_t.metric == metric].sort_values("cancer").reset_index(drop=True)
        res = meta_dl(sub.cohens_d.to_numpy(), sub.var_d.to_numpy())
        emit(rows, sub, res, "sensitivity_tissue_6ca", metric)
        logrec(step="meta", set="sensitivity_tissue_6ca", metric=metric, k=res["k"],
               d_re=round(res["d_re"], 4), re_ci=[round(res["re_lo"], 4), round(res["re_hi"], 4)],
               p_re=res["p_re"], Q=round(res["Q"], 3), I2_pct=round(res["I2_pct"], 1),
               tau2=round(res["tau2"], 5),
               note="tissue口径: COAD/READ→colorectal, LUAD/LUSC→lung, ESCA→esophagus(仅2 meRIP条件,覆盖浅), UCEC→endometrial")
    pd.DataFrame(rows).to_csv(os.path.join(TAB, "meta_analysis.tsv"), sep="\t", index=False)
    make_fig(panels)
    logrec(step="done", elapsed_s=round(time.time() - t0, 1))

def make_fig(panels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    for ax, (metric, (sub, res)) in zip(axes, panels.items()):
        n_rows = len(sub) + 2
        ys = list(range(len(sub), 0, -1))
        ax.axvline(0, ls="--", c="grey", lw=0.8)
        for y, (_, r) in zip(ys, sub.iterrows()):
            w = res["w_re"][list(sub.index).index(_)]
            ms = 4 + w / 6
            ax.plot([r.d_ci_lo, r.d_ci_hi], [y, y], color="#333333", lw=1.5)
            ax.plot(r.cohens_d, y, "s", color="#1f77b4", ms=ms)
            ax.text(-0.62, y, f"{r.cancer}", ha="right", va="center", fontsize=9)
            ax.text(1.02, y, f"{r.cohens_d:.3f} [{r.d_ci_lo:.3f}, {r.d_ci_hi:.3f}]  n={int(r.n_m6a_pos + r.n_m6a_neg)}  w_RE={w:.1f}%",
                    ha="left", va="center", fontsize=8)
        # 菱形: 固定 y=0.4, 随机 y=-0.7
        for y0, d_, lo, hi, col, lab in ((0.4, res["d_fe"], res["fe_lo"], res["fe_hi"], "#2ca02c", "Fixed-effect"),
                                         (-0.7, res["d_re"], res["re_lo"], res["re_hi"], "#d62728", "Random-effects (DL)")):
            ax.add_patch(Polygon([[lo, y0], [d_, y0 + 0.28], [hi, y0], [d_, y0 - 0.28]],
                                 closed=True, color=col, alpha=0.85))
            ax.text(-0.62, y0, lab, ha="right", va="center", fontsize=9, fontweight="bold")
            ax.text(1.02, y0, f"{d_:.3f} [{lo:.3f}, {hi:.3f}]", ha="left", va="center", fontsize=8, fontweight="bold")
        ax.text(-0.62, len(sub) + 0.8, "Cancer", ha="right", fontsize=9, fontweight="bold")
        ax.text(1.02, len(sub) + 0.8, "d [95%CI]", ha="left", fontsize=9, fontweight="bold")
        ax.set_xlim(-0.7, 1.9)
        ax.set_ylim(-1.4, len(sub) + 1.4)
        ax.set_yticks([])
        ax.set_xlabel("Cohen's d (m6A+ vs m6A-, 5mC-high)")
        ax.set_title(f"Metric {metric}: Q={res['Q']:.2f} (df={res['Q_df']}), I2={res['I2_pct']:.1f}%, tau2={res['tau2']:.4f}",
                     fontsize=9)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    fig.suptitle("Meta-analysis across cancers (strict m6A, median split)", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(FIG, "meta_forest.png"), dpi=300)
    plt.close(fig)
    logrec(step="figure", file="meta_forest.png")

if __name__ == "__main__":
    main()
