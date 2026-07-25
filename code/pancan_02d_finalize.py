# -*- coding: utf-8 -*-
"""pancan_02d_finalize.py — 甲基化聚合 finalize：基因均值→<2探针基因剔除→按癌种拆分写盘"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
PROC = os.path.join(ROOT, "data", "processed")
LOG = os.path.join(ROOT, "logs", "pancan_02_log.jsonl")
t0 = time.time()

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

# 映射表（与 02c 同序）
xref = set(pd.read_csv(os.path.join(PROC, "chen2013_xreactive_probes.txt"), header=None)[0])
maps = {}
for kind in ["promoter", "body"]:
    m = pd.read_csv(os.path.join(PROC, f"probe2gene_{kind}.tsv"), sep="\t")
    m = m[~m.probe.isin(xref)]
    maps[kind] = sorted(m.gene.unique())

colnames = json.load(open(os.path.join(BASE, "_methyl_colnames.json")))
colkeep = np.load(os.path.join(BASE, "_methyl_colkeep.npy"))
samples = [c for c, k in zip(colnames, colkeep) if k]
logrec(step="columns", total=len(colnames), kept=len(samples), dup_dropped=int((~colkeep).sum()))

# 样本→癌种/条码类型
DISEASE = {'Acute Myeloid Leukemia':'LAML','Adrenocortical Cancer':'ACC','Bladder Urothelial Carcinoma':'BLCA','Brain Lower Grade Glioma':'LGG','Breast Invasive Carcinoma':'BRCA','Cervical & Endocervical Cancer':'CESC','Cholangiocarcinoma':'CHOL','Colon Adenocarcinoma':'COAD','Diffuse Large B-Cell Lymphoma':'DLBC','Esophageal Carcinoma':'ESCA','Glioblastoma Multiforme':'GBM','Head & Neck Squamous Cell Carcinoma':'HNSC','Kidney Chromophobe':'KICH','Kidney Clear Cell Carcinoma':'KIRC','Kidney Papillary Cell Carcinoma':'KIRP','Liver Hepatocellular Carcinoma':'LIHC','Lung Adenocarcinoma':'LUAD','Lung Squamous Cell Carcinoma':'LUSC','Mesothelioma':'MESO','Ovarian Serous Cystadenocarcinoma':'OV','Pancreatic Adenocarcinoma':'PAAD','Pheochromocytoma & Paraganglioma':'PCPG','Prostate Adenocarcinoma':'PRAD','Rectum Adenocarcinoma':'READ','Sarcoma':'SARC','Skin Cutaneous Melanoma':'SKCM','Stomach Adenocarcinoma':'STAD','Testicular Germ Cell Tumor':'TGCT','Thymoma':'THYM','Thyroid Carcinoma':'THCA','Uterine Carcinosarcoma':'UCS','Uterine Corpus Endometrioid Carcinoma':'UCEC','Uveal Melanoma':'UVM'}
ph = pd.read_csv(os.path.join(ROOT, "data", "raw", "pancan", "TcgaTargetGTEX_phenotype.txt.gz"),
                 sep="\t", encoding="latin1")
ph = ph[ph._study == "TCGA"].copy()
ph["cancer"] = ph["detailed_category"].map(DISEASE)
samp2cancer = dict(zip(ph["sample"].str[:15], ph.cancer))
sc = pd.DataFrame({"sample": samples})
sc["bcode"] = sc["sample"].str[13:15]
sc["cancer"] = sc["sample"].str[:15].map(samp2cancer)
logrec(step="sample_map", kept_samples=len(sc), unmatched=int(sc.cancer.isna().sum()),
       bcode_dist=sc.bcode.value_counts().to_dict())

for kind in ["promoter", "body"]:
    s = np.load(os.path.join(BASE, f"_acc_{kind}_sum.npy"))
    c = np.load(os.path.join(BASE, f"_acc_{kind}_cnt.npy"))
    pc_ = np.load(os.path.join(BASE, f"_acc_{kind}_probect.npy"))
    with np.errstate(invalid="ignore"):
        mean = np.where(c > 0, s / c, np.nan).astype(np.float32)
    del s, c
    keep_g = pc_ >= 2
    genes = [g for g, k in zip(maps[kind], keep_g) if k]
    mean = mean[keep_g][:, colkeep]
    dfm = pd.DataFrame(mean, index=genes, columns=samples)
    summ = {}
    for cancer, sub in sc.groupby("cancer"):
        if pd.isna(cancer):
            continue
        cols = sub["sample"].tolist()
        dfm[cols].round(4).to_csv(os.path.join(BASE, f"{cancer}_methyl_{kind}.tsv"), sep="\t")
        summ[cancer] = len(cols)
    logrec(step="finalize", kind=kind, genes_out=len(genes), genes_dropped_lt2=int((~keep_g).sum()),
           cancers=len(summ), samples_total=sum(summ.values()))
    del dfm, mean
# 样本标注
for cancer, sub in sc.groupby("cancer"):
    if pd.isna(cancer):
        continue
    sub.to_csv(os.path.join(BASE, f"{cancer}_methyl_samples.tsv"), sep="\t", index=False)
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
