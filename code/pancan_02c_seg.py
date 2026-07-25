# -*- coding: utf-8 -*-
"""pancan_02c_seg.py — 甲基化聚合：解析单个段文件（argv: seg=0..4），reduceat 快速累加
累加器 npy 在 data/processed/pancan/_acc_{kind}_{sum,cnt,probect}.npy（seg0 初始化）。"""
import json, os, sys, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
PROC = os.path.join(ROOT, "data", "processed")
LOG = os.path.join(ROOT, "logs", "pancan_02_log.jsonl")
SEG = int(sys.argv[1])
t0 = time.time()

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

if SEG == 0:
    open(LOG, "w").close()

# 探针→基因映射（剔除交叉反应）
xref = set(pd.read_csv(os.path.join(PROC, "chen2013_xreactive_probes.txt"), header=None)[0])
maps = {}
for kind in ["promoter", "body"]:
    m = pd.read_csv(os.path.join(PROC, f"probe2gene_{kind}.tsv"), sep="\t")
    m = m[~m.probe.isin(xref)]
    genes = sorted(m.gene.unique())
    gidx = {g: i for i, g in enumerate(genes)}
    maps[kind] = {"genes": genes, "probe2idx": {p: gidx[g] for p, g in zip(m.probe, m.gene)},
                  "n": len(genes)}

# 表头（样本列；24 个重复样本名取第一次出现，重复列加后缀并在 finalize 剔除）
hdr = open(os.path.join(BASE, "_methyl_header.txt")).read().rstrip("\n").split("\t")
NSAMP = len(hdr) - 1
if SEG == 0:
    seen, names, keepmask = set(), [], []
    for c in hdr[1:]:
        if c in seen:
            names.append(c + "__DUP")
            keepmask.append(False)
        else:
            seen.add(c)
            names.append(c)
            keepmask.append(True)
    np.save(os.path.join(BASE, "_methyl_colkeep.npy"), np.array(keepmask, bool))
    json.dump(names, open(os.path.join(BASE, "_methyl_colnames.json"), "w"))
    logrec(step="header_dedup", nsamp=NSAMP, dup_dropped=NSAMP - sum(keepmask))
hdr = ["sample"] + json.load(open(os.path.join(BASE, "_methyl_colnames.json")))

acc = {}
for kind in ["promoter", "body"]:
    n = maps[kind]["n"]
    fs = os.path.join(BASE, f"_acc_{kind}_sum.npy")
    fc = os.path.join(BASE, f"_acc_{kind}_cnt.npy")
    fp = os.path.join(BASE, f"_acc_{kind}_probect.npy")
    if SEG == 0:
        acc[kind] = [np.zeros((n, NSAMP), np.float32), np.zeros((n, NSAMP), np.uint8),
                     np.zeros(n, np.int32)]
    else:
        acc[kind] = [np.load(fs), np.load(fc), np.load(fp)]

stats = {"rows": 0, "drop_na20": 0, "unmapped": 0}
segfile = os.path.join(BASE, f"_methyl_seg_{SEG}")
rdr = pd.read_csv(segfile, sep="\t", header=None, names=hdr, chunksize=10000,
                  na_values=["", "NA", "NaN"], dtype={c: np.float32 for c in hdr[1:]})
for ch in rdr:
    probes = ch["sample"].values
    vals = ch.iloc[:, 1:].values.astype(np.float32)
    na = np.isnan(vals)
    keep = na.mean(axis=1) <= 0.2
    stats["rows"] += len(ch)
    stats["drop_na20"] += int((~keep).sum())
    v0 = np.where(na, 0, vals)
    cn = (~na).astype(np.uint8)
    for kind in ["promoter", "body"]:
        p2i = maps[kind]["probe2idx"]
        gi = np.array([p2i.get(p, -1) for p in probes], np.int32)
        m = keep & (gi >= 0)
        if kind == "promoter":
            stats["unmapped"] += int((keep & (gi < 0)).sum())
        if not m.any():
            continue
        gi_m = gi[m]
        order = np.argsort(gi_m, kind="stable")
        gi_s = gi_m[order]
        uniq, starts = np.unique(gi_s, return_index=True)
        acc[kind][0][uniq] += np.add.reduceat(v0[m][order], starts, axis=0)
        acc[kind][1][uniq] += np.add.reduceat(cn[m][order], starts, axis=0)
        acc[kind][2] += np.bincount(gi_m, minlength=maps[kind]["n"])
    del ch, vals, na, v0, cn
logrec(step="segment", seg=SEG, **stats, elapsed_s=round(time.time() - t0, 1))
for kind in ["promoter", "body"]:
    np.save(os.path.join(BASE, f"_acc_{kind}_sum.npy"), acc[kind][0])
    np.save(os.path.join(BASE, f"_acc_{kind}_cnt.npy"), acc[kind][1])
    np.save(os.path.join(BASE, f"_acc_{kind}_probect.npy"), acc[kind][2])
logrec(step="segment_saved", seg=SEG, elapsed_s=round(time.time() - t0, 1))
