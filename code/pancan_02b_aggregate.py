# -*- coding: utf-8 -*-
"""pancan_02b_aggregate.py — 泛癌甲基化 探针→基因 流式聚合（argv: seg=1..4，第4段后自动finalize）

方案 v1.1 §1.2 规则（与阶段1一致）：
- 探针→基因映射复用 data/processed/probe2gene_{promoter,body}.tsv（歧义探针已剔除）
- 剔除 Chen2013 交叉反应探针（29,233）
- 剔除全矩阵缺失>20%的探针；基因=其保留探针β均值（逐样本skipna）；保留探针数<2的基因剔除
- 输出按癌种拆分列：data/processed/pancan/{CANCER}_methyl_promoter.tsv / _methyl_body.tsv
  + {CANCER}_methyl_samples.tsv（样本→条码类型/癌种标注）
内存：sum(float32)+cnt(uint8) 两组累加器 ≈ 2.3GB，分段间以 npy 持久化。
"""
import json, os, sys, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
TSV = os.path.join(BASE, "_methyl_plain.tsv")
PROC = os.path.join(ROOT, "data", "processed")
LOG = os.path.join(ROOT, "logs", "pancan_02_log.jsonl")
SEG = int(sys.argv[1])
NSEG = 4
NROW = 396065                      # 数据行数（探针）
PER = (NROW + NSEG - 1) // NSEG    # 每段 99,017
R0, R1 = (SEG - 1) * PER, min(SEG * PER, NROW)

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
if SEG == 1:
    open(LOG, "w").close()

# ---- 探针→基因映射（剔除交叉反应探针） ----
xref = set(pd.read_csv(os.path.join(PROC, "chen2013_xreactive_probes.txt"), header=None)[0])
maps = {}
for kind in ["promoter", "body"]:
    m = pd.read_csv(os.path.join(PROC, f"probe2gene_{kind}.tsv"), sep="\t")
    m = m[~m.probe.isin(xref)]
    genes = sorted(m.gene.unique())
    gidx = {g: i for i, g in enumerate(genes)}
    maps[kind] = {"genes": genes, "probe2idx": {p: gidx[g] for p, g in zip(m.probe, m.gene)},
                  "n": len(genes)}
    logrec(step="map", kind=kind, probes=len(m), genes=len(genes))

# ---- 累加器（持久化） ----
acc = {}
for kind in ["promoter", "body"]:
    n = maps[kind]["n"]
    fsum = os.path.join(BASE, f"_acc_{kind}_sum.npy")
    fcnt = os.path.join(BASE, f"_acc_{kind}_cnt.npy")
    fpc  = os.path.join(BASE, f"_acc_{kind}_probect.npy")
    if SEG == 1:
        acc[kind] = [np.zeros((n, 9664), np.float32), np.zeros((n, 9664), np.uint8),
                     np.zeros(n, np.int32)]
    else:
        acc[kind] = [np.load(fsum), np.load(fcnt), np.load(fpc)]

# ---- 分段解析 ----
NCOL = 9664
stats = {"rows": 0, "probes_kept": 0, "probes_drop_na": 0, "probes_unmapped": 0}
rdr = pd.read_csv(TSV, sep="\t", skiprows=range(1, R0 + 1), nrows=R1 - R0,
                  chunksize=10000, na_values=["", "NA", "NaN"])
for ch in rdr:
    probes = ch["sample"].values
    vals = ch.iloc[:, 1:].values.astype(np.float32)
    na = np.isnan(vals)
    keep = na.mean(axis=1) <= 0.2
    stats["rows"] += len(ch)
    stats["probes_drop_na"] += int((~keep).sum())
    for kind in ["promoter", "body"]:
        p2i = maps[kind]["probe2idx"]
        gidx_arr = np.array([p2i.get(p, -1) for p in probes], np.int32)
        m = keep & (gidx_arr >= 0)
        stats["probes_unmapped"] += int((keep & (gidx_arr < 0)).sum()) if kind == "promoter" else 0
        if not m.any():
            continue
        gi = gidx_arr[m]
        v = vals[m]
        isn = np.isnan(v)
        np.add.at(acc[kind][0], gi, np.where(isn, 0, v))
        np.add.at(acc[kind][1], gi, (~isn).astype(np.uint8))
        acc[kind][2] += np.bincount(gi, minlength=maps[kind]["n"])
    del ch, vals, na
stats["probes_kept"] = stats["rows"] - stats["probes_drop_na"]
logrec(step="segment", seg=SEG, row_range=[R0, R1], **stats, elapsed_s=round(time.time() - t0, 1))

for kind in ["promoter", "body"]:
    np.save(os.path.join(BASE, f"_acc_{kind}_sum.npy"), acc[kind][0])
    np.save(os.path.join(BASE, f"_acc_{kind}_cnt.npy"), acc[kind][1])
    np.save(os.path.join(BASE, f"_acc_{kind}_probect.npy"), acc[kind][2])

# ---- 最后一段：finalize ----
if SEG == NSEG:
    ph = pd.read_csv(os.path.join(ROOT, "data", "raw", "pancan", "TcgaTargetGTEX_phenotype.txt.gz"),
                     sep="\t", encoding="latin1")
    DISEASE = {'Acute Myeloid Leukemia':'LAML','Adrenocortical Cancer':'ACC','Bladder Urothelial Carcinoma':'BLCA','Brain Lower Grade Glioma':'LGG','Breast Invasive Carcinoma':'BRCA','Cervical & Endocervical Cancer':'CESC','Cholangiocarcinoma':'CHOL','Colon Adenocarcinoma':'COAD','Diffuse Large B-Cell Lymphoma':'DLBC','Esophageal Carcinoma':'ESCA','Glioblastoma Multiforme':'GBM','Head & Neck Squamous Cell Carcinoma':'HNSC','Kidney Chromophobe':'KICH','Kidney Clear Cell Carcinoma':'KIRC','Kidney Papillary Cell Carcinoma':'KIRP','Liver Hepatocellular Carcinoma':'LIHC','Lung Adenocarcinoma':'LUAD','Lung Squamous Cell Carcinoma':'LUSC','Mesothelioma':'MESO','Ovarian Serous Cystadenocarcinoma':'OV','Pancreatic Adenocarcinoma':'PAAD','Pheochromocytoma & Paraganglioma':'PCPG','Prostate Adenocarcinoma':'PRAD','Rectum Adenocarcinoma':'READ','Sarcoma':'SARC','Skin Cutaneous Melanoma':'SKCM','Stomach Adenocarcinoma':'STAD','Testicular Germ Cell Tumor':'TGCT','Thymoma':'THYM','Thyroid Carcinoma':'THCA','Uterine Carcinosarcoma':'UCS','Uterine Corpus Endometrioid Carcinoma':'UCEC','Uveal Melanoma':'UVM'}
    ph = ph[ph._study == "TCGA"].copy()
    ph["cancer"] = ph["detailed_category"].map(DISEASE)
    samp2cancer = dict(zip(ph["sample"].str[:15], ph.cancer))
    hdr = pd.read_csv(TSV, sep="\t", nrows=0)
    samples = hdr.columns[1:].tolist()
    sc = pd.DataFrame({"sample": samples})
    sc["bcode"] = sc["sample"].str[13:15]
    sc["cancer"] = sc["sample"].str[:15].map(samp2cancer)
    logrec(step="sample_map", total=len(sc), unmatched=int(sc.cancer.isna().sum()),
           bcode_dist=sc.bcode.value_counts().to_dict())
    for kind in ["promoter", "body"]:
        s, c, pc_ = acc[kind]
        with np.errstate(invalid="ignore"):
            mean = np.where(c > 0, s / c, np.nan).astype(np.float32)
        keep_g = pc_ >= 2
        genes = [g for g, k in zip(maps[kind]["genes"], keep_g) if k]
        mean = mean[keep_g]
        dropped = int((~keep_g).sum())
        dfm = pd.DataFrame(mean, index=genes, columns=samples)
        out_summary = {}
        for cancer, sub in sc.groupby("cancer"):
            if pd.isna(cancer):
                continue
            cols = sub["sample"].tolist()
            dfm[cols].round(4).to_csv(os.path.join(BASE, f"{cancer}_methyl_{kind}.tsv"), sep="\t")
            out_summary[cancer] = len(cols)
        logrec(step="finalize", kind=kind, genes_out=len(genes), genes_dropped_lt2=dropped,
               cancers=len(out_summary), samples_per_cancer=out_summary,
               elapsed_s=round(time.time() - t0, 1))
    # 样本标注文件
    for cancer, sub in sc.groupby("cancer"):
        if pd.isna(cancer):
            continue
        sub.to_csv(os.path.join(BASE, f"{cancer}_methyl_samples.tsv"), sep="\t", index=False)
    logrec(step="done", elapsed_s=round(time.time() - t0, 1))
