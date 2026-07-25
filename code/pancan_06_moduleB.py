# -*- coding: utf-8 -*-
"""pancan_06_moduleB.py — 模块B：四象限划分（基因×样本单位，方案§3模块B）
5mC高 ⇔ M_g,s ≥ 0.3；m6A高 ⇔ 样本ssGSEA主评分z ≥ 该癌种中位数（配对肿瘤样本内）。
输出 results/pancan/tables/{C}_quadrant_counts.tsv（每基因Q1–Q4计数 + Q1−Q2平均表达差）
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pancan_mod_common import load_cancer, ROOT

OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_06_log.jsonl")

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

for cancer in sys.argv[1:]:
    t0 = time.time()
    d = load_cancer(cancer)
    hms_path = os.path.join(OUT, f"{cancer}_HMS_genes.tsv")
    if not os.path.exists(hms_path):
        logrec(step="moduleB", cancer=cancer, skip="无HMS文件（模块A跳过）")
        continue
    hms = pd.read_csv(hms_path, sep="\t")
    hms_genes = hms.loc[hms.HMS, "gene"].tolist()
    if len(hms_genes) == 0:
        logrec(step="moduleB", cancer=cancer, skip="HMS=0")
        pd.DataFrame(columns=["gene","Q1_5mChi_m6Ahi","Q2_5mChi_m6Alo","Q3_5mClo_m6Ahi","Q4_5mClo_m6Alo","Q1minusQ2_log2tpm"]).to_csv(
            os.path.join(OUT, f"{cancer}_quadrant_counts.tsv"), sep="\t", index=False)
        continue
    paired = d["paired"]
    z = d["z"][paired]
    zmed = float(z.median())
    m6a_hi = (z >= zmed).values                      # 样本级
    M = d["M"].loc[hms_genes, paired].values
    Y = d["Y"].loc[hms_genes, paired].values
    rows = []
    for i, g in enumerate(hms_genes):
        m_hi = M[i] >= 0.3
        valid = ~np.isnan(M[i])
        q1 = int((m_hi & m6a_hi & valid).sum())
        q2 = int((m_hi & ~m6a_hi & valid).sum())
        q3 = int((~m_hi & m6a_hi & valid).sum())
        q4 = int((~m_hi & ~m6a_hi & valid).sum())
        e1 = Y[i][m_hi & m6a_hi & valid]
        e2 = Y[i][m_hi & ~m6a_hi & valid]
        d12 = float(np.nanmean(e1) - np.nanmean(e2)) if len(e1) and len(e2) else np.nan
        rows.append((g, q1, q2, q3, q4, d12))
    out = pd.DataFrame(rows, columns=["gene", "Q1_5mChi_m6Ahi", "Q2_5mChi_m6Alo",
                                      "Q3_5mClo_m6Ahi", "Q4_5mClo_m6Alo", "Q1minusQ2_log2tpm"])
    out.to_csv(os.path.join(OUT, f"{cancer}_quadrant_counts.tsv"), sep="\t", index=False)
    logrec(step="moduleB", cancer=cancer, hms_genes=len(hms_genes), z_median=round(zmed, 4),
           total_Q=[int(out.Q1_5mChi_m6Ahi.sum()), int(out.Q2_5mChi_m6Alo.sum()),
                    int(out.Q3_5mClo_m6Ahi.sum()), int(out.Q4_5mClo_m6Alo.sum())],
           median_Q1minusQ2=round(float(out.Q1minusQ2_log2tpm.median()), 4),
           frac_genes_Q1gtQ2=round(float((out.Q1minusQ2_log2tpm > 0).mean()), 4),
           elapsed_s=round(time.time() - t0, 1))
