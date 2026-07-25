#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
07_candidates.py — Top50 候选基因清单
入选: ≥2癌种同时满足 ①5mC-high ②m6A strict+ ③指标A在 5mC-high&m6A+ 集合前10%
抑癌基因标注: TSGene 2.0 (https://bioinfo.uth.edu/TSGene/Human_TSGs.txt, 1217 TSGs, 2026-07-22下载)
输出: results/tables/top50_candidates.tsv, logs/07_log.jsonl
"""
import os, json, time, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analysis_utils import ROOT, PROC, TAB, load_m6a

np.random.seed(42)
LOGJ = os.path.join(ROOT, "logs", "07_log.jsonl")
M6A_MACHINERY = ["METTL3", "METTL14", "METTL16", "WTAP", "VIRMA", "KIAA1429", "RBM15", "RBM15B",
                 "ZC3H13", "ALKBH5", "FTO", "IGF2BP1", "IGF2BP2", "IGF2BP3",
                 "YTHDF1", "YTHDF2", "YTHDF3", "YTHDC1", "YTHDC2", "HNRNPA2B1"]

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False))

def main():
    t0 = time.time()
    m6a_df, m6a_rows = load_m6a()
    tsg = pd.read_csv(os.path.join(ROOT, "data", "raw", "TSGene2_Human_TSGs.txt"), sep="\t", dtype=str)
    tsg_sym = set(tsg.GeneSymbol.str.upper())
    tsg_desc = dict(zip(tsg.GeneSymbol.str.upper(), tsg.Description))
    logrec(step="tsg_source", source="TSGene 2.0 Human_TSGs.txt (bioinfo.uth.edu)",
           n_tsg=len(tsg_sym), note="在线获取成功，未经COSMIC CGC二次核对")

    per_cancer = {}
    CANCERS = ("COAD", "READ", "UCEC", "LUAD", "LUSC", "ESCA")
    for cancer in CANCERS:
        gm = pd.read_csv(os.path.join(TAB, f"{cancer}_gene_model.tsv"), sep="\t")
        gm["gene_upper"] = gm.gene.str.upper()
        idx = gm.gene_upper.map(m6a_rows)
        gm = gm.loc[idx.notna()].copy().reset_index(drop=True)
        m6sub = m6a_df.iloc[idx[idx.notna()].astype(int).to_numpy()].reset_index(drop=True)
        lab = m6sub.m6a_strict.to_numpy() == 1
        hi = gm.promoter_methyl_mean.to_numpy() >= np.median(gm.promoter_methyl_mean)
        sel = hi & lab
        thr90 = np.quantile(gm.median_residual[sel], 0.90)
        picked = gm.loc[sel & (gm.median_residual >= thr90), ["gene_upper", "promoter_methyl_mean",
                                                              "median_residual", "mean_expr_adj",
                                                              "mean_log2fpkm"]].copy()
        picked["cancer"] = cancer
        per_cancer[cancer] = picked
        logrec(step="pick", cancer=cancer, quadrant_n=int(sel.sum()),
               top10pct_thr=round(float(thr90), 5), picked=len(picked))

    allp = pd.concat(per_cancer.values())
    cnt = allp.groupby("gene_upper").size()
    cand = cnt[cnt >= 2].sort_values(ascending=False)
    meanres = allp.groupby("gene_upper").median_residual.mean()
    # 排序: 癌种数降序 -> 平均残差降序
    order = sorted(cand.index, key=lambda g: (-cand[g], -meanres[g]))
    top = order[:50]
    logrec(step="candidates", ge2_cancers=len(cand), top_n=len(top),
           n_3cancers=int((cnt >= 3).sum()), n_6cancers=int((cnt >= 6).sum()))

    def build_row(g):
        r = {"gene": g, "n_cancers": int(cnt[g]),
             "cancers": "/".join(c for c in CANCERS if (per_cancer[c].gene_upper == g).any()),
             "mean_median_residual": float(meanres[g])}
        for c in CANCERS:
            sub = per_cancer[c][per_cancer[c].gene_upper == g]
            if len(sub):
                s = sub.iloc[0]
                r[f"{c}_promoter_methyl"] = float(s.promoter_methyl_mean)
                r[f"{c}_median_residual"] = float(s.median_residual)
                r[f"{c}_mean_expr_adj"] = float(s.mean_expr_adj)
                r[f"{c}_mean_log2fpkm"] = float(s.mean_log2fpkm)
            else:
                for k in ("promoter_methyl", "median_residual", "mean_expr_adj", "mean_log2fpkm"):
                    r[f"{c}_{k}"] = np.nan
        i = m6a_rows.get(g)
        if i is not None:
            m = m6a_df.iloc[i]
            r["n_sb_sites"] = int(m.n_sb_sites)
            r["sb_regions"] = m.sb_regions
            r["in_colorectal_set"] = int(m.m6a_tissue_colorectal)
            r["in_liver_set"] = int(m.m6a_tissue_liver)
            r["in_endometrial_set"] = int(m.m6a_tissue_endometrial)
            r["in_lung_set"] = int(m.m6a_tissue_lung)
            r["in_esophagus_set"] = int(m.m6a_tissue_esophagus)
        r["is_TSG_TSGene2"] = int(g in tsg_sym)
        r["function_note"] = tsg_desc.get(g, "")
        r["is_m6a_machinery"] = int(g in M6A_MACHINERY)
        return r

    # 全量 ≥2 癌种入选基因
    all_out = pd.DataFrame([build_row(g) for g in order])
    all_out["function_note"] = all_out.function_note.fillna("")
    all_out.to_csv(os.path.join(TAB, "candidates_6ca_all.tsv"), sep="\t", index=False)
    # Top50
    out = all_out.iloc[:50].copy()
    out.to_csv(os.path.join(TAB, "top50_candidates.tsv"), sep="\t", index=False)
    logrec(step="top50", n_tsg=int(out.is_TSG_TSGene2.sum()),
           tsg_genes=list(out.loc[out.is_TSG_TSGene2 == 1, "gene"]),
           machinery_in=list(out.loc[out.is_m6a_machinery == 1, "gene"]),
           top10=list(out.gene.head(10)),
           all_candidates_file="candidates_6ca_all.tsv",
           note="非TSG基因功能简述未逐个核对（功能注释来源: TSGene Description/常识，需GeneCards核实）",
           elapsed_s=round(time.time() - t0, 1))

if __name__ == "__main__":
    main()
