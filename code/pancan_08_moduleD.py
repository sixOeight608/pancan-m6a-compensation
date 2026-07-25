# -*- coding: utf-8 -*-
"""pancan_08_moduleD.py — 模块D：补偿基因判据 D1–D5（方案§3模块D）
D1 HMS基因；D2 模块C β3>0 且基因级单侧BH-FDR≤0.10；
D3 基础模型(log2TPM~M+purity+CNV)残差在m6A高样本均值>0，单侧置换p≤0.05（1,000次，种子42）；
D4 m6A-Atlas strict 证据；D5 ≥70%肿瘤样本 CNV(ASCAT阈值化)≤0（非NA样本为分母）。
输出 results/pancan/tables/{C}_compensated_genes.tsv 与 results/pancan/pilot_summary.csv
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pancan_mod_common import load_cancer, ROOT

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_08_log.jsonl")

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

m6a = pd.read_csv(os.path.join(ROOT, "data", "processed", "m6a_gene_sets.tsv"),
                  sep="\t", usecols=["gene_name", "m6a_strict"])
strict = set(m6a.loc[m6a.m6a_strict == 1, "gene_name"])

summary = []
for cancer in sys.argv[1:]:
    t0 = time.time()
    d = load_cancer(cancer)
    ic = pd.read_csv(os.path.join(OUT, f"{cancer}_interaction_per_gene.tsv"), sep="\t")
    sc_row = pd.read_csv(os.path.join(OUT, f"{cancer}_cancer_level_S_c.tsv"), sep="\t").iloc[0]
    if len(ic) == 0:
        cols = ["gene","beta3","fdr","D2","D3_resid_mean_m6ahi","D3_perm_p","D3",
                "D4_m6a_strict","D5_cnv_nonamp_70pct","compensated"]
        pd.DataFrame(columns=cols).to_csv(
            os.path.join(OUT, f"{cancer}_compensated_genes.tsv"), sep="\t", index=False)
        summary.append({"cancer": cancer, "hms_genes": 0, "genes_in_moduleC": 0,
                        "S_c": np.nan, "perm_p": np.nan, "frac_beta3_pos": np.nan,
                        "compensated_genes": 0, "comp_list": ""})
        logrec(step="moduleD", cancer=cancer, skip="模块C无基因", compensated=0)
        continue
    paired = d["paired"]; n = len(paired)
    z = d["z"][paired].values
    Pv = d["purity"][paired].values
    hi = z >= np.median(z)
    rng = np.random.default_rng(42)
    rows = []
    for _, r in ic.iterrows():
        g = r["gene"]
        Mv = d["M"].loc[g, paired].values.astype(float)
        Yv = d["Y"].loc[g, paired].values.astype(float)
        if g in d["cnv"].index:
            cc = {c: j for j, c in enumerate(d["cnv"].columns)}
            Cv = np.array([d["cnv"].loc[g].values[cc[s]] if s in cc else np.nan for s in paired])
        else:
            Cv = np.full(n, np.nan)
        ok = ~(np.isnan(Mv) | np.isnan(Yv) | np.isnan(Cv))
        # D3：基础模型残差
        X = np.column_stack([np.ones(ok.sum()), Mv[ok], Pv[ok], Cv[ok]])
        beta, *_ = np.linalg.lstsq(X, Yv[ok], rcond=None)
        resid = Yv[ok] - X @ beta
        hi_ok = hi[ok]
        if hi_ok.sum() < 10 or (~hi_ok).sum() < 10:
            d3_mean, d3_p = np.nan, np.nan
        else:
            d3_mean = float(resid[hi_ok].mean())
            cnt = 0
            for b in range(1000):
                hp = rng.permutation(hi_ok)
                if resid[hp].mean() >= d3_mean:
                    cnt += 1
            d3_p = (1 + cnt) / 1001.0
        # D5
        cnv_ok = ~np.isnan(Cv)
        d5 = bool((Cv[cnv_ok] <= 0).mean() >= 0.7) if cnv_ok.sum() >= 20 else False
        d2 = bool(r["beta3"] > 0 and r["fdr"] <= 0.10)
        d3ok = bool(np.isfinite(d3_p) and d3_mean > 0 and d3_p <= 0.05)
        d4 = g in strict
        comp = d2 and d3ok and d4 and d5      # D1 已保证（moduleC 只含HMS）
        rows.append({"gene": g, "beta3": r["beta3"], "fdr": r["fdr"], "D2": d2,
                     "D3_resid_mean_m6ahi": d3_mean, "D3_perm_p": d3_p, "D3": d3ok,
                     "D4_m6a_strict": d4, "D5_cnv_nonamp_70pct": d5, "compensated": comp})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, f"{cancer}_compensated_genes.tsv"), sep="\t", index=False)
    ncomp = int(out.compensated.sum())
    summary.append({"cancer": cancer, "hms_genes": int(sc_row.hms_genes),
                    "genes_in_moduleC": int(sc_row.genes_in_moduleC),
                    "S_c": sc_row.S_c, "perm_p": sc_row.perm_p,
                    "frac_beta3_pos": sc_row.frac_beta3_pos,
                    "compensated_genes": ncomp,
                    "comp_list": ",".join(out.loc[out.compensated, "gene"])})
    logrec(step="moduleD", cancer=cancer, hms=int(sc_row.hms_genes),
           D2=int(out.D2.sum()), D3=int(out.D3.sum()), D4=int(out.D4_m6a_strict.sum()),
           D5=int(out.D5_cnv_nonamp_70pct.sum()), compensated=ncomp,
           elapsed_s=round(time.time() - t0, 1))

pd.DataFrame(summary).to_csv(os.path.join(ROOT, "results", "pancan", "pilot_summary.csv"),
                             index=False)
logrec(step="done", summary={r["cancer"]: r["compensated_genes"] for r in summary})
