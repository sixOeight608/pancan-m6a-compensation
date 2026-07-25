# -*- coding: utf-8 -*-
"""pancan_01d_split.py — 合并两半 npy → 按癌种/GTEx 分组写出 tsv → 与 sample_counts.tsv 核验"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_01b_log.jsonl")
t0 = time.time()

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

m1 = np.load(os.path.join(BASE, "_expr_mat_half1.npy"))
m2 = np.load(os.path.join(BASE, "_expr_mat_half2.npy"))
e1 = np.load(os.path.join(BASE, "_expr_ens_half1.npy"), allow_pickle=True)
e2 = np.load(os.path.join(BASE, "_expr_ens_half2.npy"), allow_pickle=True)
cols = np.load(os.path.join(BASE, "_expr_cols.npy"), allow_pickle=True)
mat = np.vstack([m1, m2]); ens = np.concatenate([e1, e2])
del m1, m2
df = pd.DataFrame(mat, index=ens, columns=cols)
df = df[~df.index.duplicated(keep="first")]
logrec(step="merge", genes=len(df), samples=len(df.columns))

selj = json.load(open(os.path.join(BASE, "_expr_selection.json")))
groups = selj["groups"]
written = {}
for gname, samples in groups.items():
    samples = [s for s in samples if s in df.columns]
    c = gname.replace("_tumor", "").replace("_adjacent", "").replace("GTEx_", "")
    dup = 0
    if gname.endswith("_tumor"):
        seen, keep = set(), []
        for s in sorted(samples):
            if s[:12] not in seen:
                seen.add(s[:12]); keep.append(s)
        dup = len(samples) - len(keep); samples = keep
    out = os.path.join(BASE, f"{gname}_expr_log2tpm.tsv" if not gname.startswith("GTEx") else f"{gname}_expr_log2tpm.tsv")
    df[samples].to_csv(out, sep="\t")
    written[gname] = [len(samples), dup, os.path.getsize(out)]
logrec(step="write", n_files=len(written))

sc = pd.read_csv(os.path.join(ROOT, "data", "freeze", "sample_counts.tsv"), sep="\t")
chk = []
for _, r in sc.iterrows():
    g = f"{r['cancer']}_tumor"
    got = written.get(g, [0])[0]
    chk.append({"cancer": r["cancer"], "expected": int(r["tcga_tumor_b01_03"]), "got": got,
                "match": got == int(r["tcga_tumor_b01_03"])})
mism = [c for c in chk if not c["match"]]
logrec(step="verify_sample_counts", total=sum(c["got"] for c in chk),
       expected=sum(c["expected"] for c in chk), mismatches=mism)
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
