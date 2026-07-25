# -*- coding: utf-8 -*-
"""pancan_mod_common.py — 模块A–D共享数据装载（符号基因为公共键）"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
PROC = os.path.join(ROOT, "data", "processed")

_sym2ens = None
def sym2ens_map():
    global _sym2ens
    if _sym2ens is None:
        g = pd.read_csv(os.path.join(PROC, "gencode_v22_genes.tsv"), sep="\t")
        m = {}
        for e, s in zip(g.ensembl, g.symbol):
            m.setdefault(s, e)
        _sym2ens = m
    return _sym2ens

def load_cancer(c, log=print):
    """返回 dict：M（肿瘤，符号×样本）、Mn（癌旁）、Y/Yn（log2TPM，符号×样本）、
    purity、cnv（符号×样本）、m6a z（样本Series）、tumor_paired、normal_samples"""
    # 甲基化
    M = pd.read_csv(os.path.join(BASE, f"{c}_methyl_promoter.tsv"), sep="\t", index_col=0)
    ann = pd.read_csv(os.path.join(BASE, f"{c}_methyl_samples.tsv"), sep="\t")
    ann["bcode"] = ann["bcode"].astype(str).str.zfill(2)   # "01" 被pandas读成int的修正
    tum_cols = ann.loc[ann.bcode.isin(["01", "03"]), "sample"].tolist()
    adj_cols = ann.loc[ann.bcode == "11", "sample"].tolist()
    tum_cols = [s for s in tum_cols if s in M.columns]
    adj_cols = [s for s in adj_cols if s in M.columns]
    # 表达
    Ye = pd.read_csv(os.path.join(BASE, f"{c}_tumor_expr_log2tpm.tsv"), sep="\t", index_col=0)
    g = pd.read_csv(os.path.join(PROC, "gencode_v22_genes.tsv"), sep="\t")
    ens2sym = dict(zip(g.ensembl, g.symbol))
    Ye.index = Ye.index.to_series().str.split(".").str[0].map(ens2sym)
    Ye = Ye[Ye.index.notna()]
    Ye = Ye[~Ye.index.duplicated(keep="first")]
    Yna = pd.read_csv(os.path.join(BASE, f"{c}_adjacent_expr_log2tpm.tsv"), sep="\t", index_col=0)
    Yna.index = Yna.index.to_series().str.split(".").str[0].map(ens2sym)
    Yna = Yna[Yna.index.notna()]
    Yna = Yna[~Yna.index.duplicated(keep="first")]
    # 纯度（方案§1.5：CPE为主、ABSOLUTE为备——ESCA/STAD/DLBC/LAML等用ABSOLUTE替代值）
    pur = pd.read_csv(os.path.join(BASE, "purity_33ca.tsv"), sep="\t")
    pur = pur[pur.cancer == c].copy()
    pur["purity_use"] = pur["CPE"].fillna(pur["ABSOLUTE"])
    pur = pur.dropna(subset=["purity_use"])
    pser = pur.set_index("sample")["purity_use"]
    # m6A 评分
    sc = pd.read_csv(os.path.join(BASE, f"{c}_m6a_scores.tsv"), sep="\t")
    zser = sc.set_index("sample")["ssgsea_main_z"]
    # 配对样本：甲基化(01/03) ∩ 表达 ∩ 纯度CPE ∩ m6A评分
    paired = [s for s in tum_cols if s in Ye.columns and s in pser.index and s in zser.index]
    normal_m = [s for s in adj_cols if s in Yna.columns]
    # CNV（符号）
    cf = os.path.join(BASE, f"{c}_cnv.tsv")
    C = pd.read_csv(cf, sep="\t", index_col=0)
    C.index = C.index.map(lambda e: None if e not in ens2sym else ens2sym[e])
    C = C[C.index.notna()]
    C = C[~C.index.duplicated(keep="first")]
    adj_expr = [s for s in Yna.columns]
    log(f"[{c}] M={M.shape} 肿瘤列={len(tum_cols)} 癌旁列={len(adj_cols)} "
        f"Y={Ye.shape} 配对={len(paired)} 正常配对={len(normal_m)} CNV={C.shape}")
    return {"M": M, "Y": Ye, "Yn": Yna, "purity": pser, "z": zser,
            "cnv": C, "paired": paired, "normal": normal_m,
            "adj_methyl": adj_cols, "adj_expr": adj_expr}
