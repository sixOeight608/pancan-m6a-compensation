# -*- coding: utf-8 -*-
"""pancan_01c_convert.py — 表达子矩阵→蛋白编码过滤→尺度转换→npy（分半执行，argv[1]=half）"""
import json, os, sys, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
TSV = os.path.join(BASE, "_expr_selected.tsv")
half = int(sys.argv[1])  # 1 或 2
N1 = 30498               # 前半数据行数
t0 = time.time()

genes = pd.read_csv(os.path.join(ROOT, "data", "processed", "gencode_v22_genes.tsv"), sep="\t")
pc = set(genes.loc[genes.gene_type == "protein_coding", "ensembl"])

if half == 1:
    rdr = pd.read_csv(TSV, sep="\t", nrows=N1, chunksize=15000)
else:
    rdr = pd.read_csv(TSV, sep="\t", skiprows=range(1, N1 + 1), chunksize=15000)

parts, ens_parts = [], []
n_raw = 0
for ch in rdr:
    n_raw += len(ch)
    ens = ch["sample"].str.split(".").str[0]
    m = ens.isin(pc).values
    vals = ch.loc[m, ch.columns[1:]].values.astype(np.float32)
    vals = np.log2(np.power(2.0, vals, dtype=np.float64) + 0.999).astype(np.float32)
    parts.append(vals)
    ens_parts.append(ens[m].values)
mat = np.vstack(parts)
ens = np.concatenate(ens_parts)
hdr = pd.read_csv(TSV, sep="\t", nrows=0)
np.save(os.path.join(BASE, f"_expr_mat_half{half}.npy"), mat)
np.save(os.path.join(BASE, f"_expr_ens_half{half}.npy"), ens)
if half == 1:
    np.save(os.path.join(BASE, "_expr_cols.npy"), hdr.columns[1:].values)
print(json.dumps({"half": half, "genes_raw": n_raw, "genes_pc": int(mat.shape[0]),
                  "samples": int(mat.shape[1]), "elapsed_s": round(time.time() - t0, 1)}))
