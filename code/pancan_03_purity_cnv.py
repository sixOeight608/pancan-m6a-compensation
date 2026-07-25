# -*- coding: utf-8 -*-
"""pancan_03_purity_cnv.py — 任务3+4：纯度33癌种抽取 + CNV阈值化整合

纯度（方案§1.5）：Aran2015 CPE为主、ABSOLUTE为备；Aran缺失癌种用GDC ABSOLUTE总表补。
  输出 data/processed/pancan/purity_33ca.tsv（sample/cancer/CPE/ABSOLUTE/CPE来源/ABSOLUTE来源）
CNV（修订#3）：ASCAT整数拷贝 clip(CN-2,-2,2) → data/processed/pancan/{CANCER}_cnv.tsv
  （Ensembl去版本号，NA保留）
"""
import glob, json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_03_log.jsonl")
t0 = time.time()

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

open(LOG, "w").close()

# ---------- 任务3：纯度 ----------
aran = pd.read_csv(os.path.join(ROOT, "data", "processed", "TCGA_purity.tsv"), sep="\t")
aran["sample15"] = aran["sample"].str[:15]
absm = pd.read_csv(os.path.join(ROOT, "data", "raw", "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"),
                   sep="\t", usecols=["sample", "purity", "call status"])
absm["sample15"] = absm["sample"].str[:15]
abs_map = dict(zip(absm["sample15"], absm["purity"]))
C33 = ["ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP",
       "LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM",
       "STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"]
rows = []
for _, r in aran.iterrows():
    if r["cancer_type"] not in C33:
        continue
    rows.append({"sample": r["sample15"], "cancer": r["cancer_type"],
                 "CPE": r["CPE"], "ABSOLUTE": r["ABSOLUTE"] if pd.notna(r["ABSOLUTE"]) else np.nan,
                 "CPE_src": "Aran2015", "ABSOLUTE_src": "Aran2015" if pd.notna(r["ABSOLUTE"]) else ""})
pur = pd.DataFrame(rows).drop_duplicates("sample")
# GDC ABSOLUTE 补充（Aran无该样本或ABSOLUTE缺失）
have = set(pur["sample"])
add = []
for s15, p in abs_map.items():
    if s15 in have or pd.isna(p):
        continue
    add.append({"sample": s15, "cancer": None, "CPE": np.nan, "ABSOLUTE": p,
                "CPE_src": "", "ABSOLUTE_src": "GDC_PanCanAtlas_ABSOLUTE"})
add = pd.DataFrame(add)
# 补充行的癌种：从 Toil 表型映射
ph = pd.read_csv(os.path.join(ROOT, "data", "raw", "pancan", "TcgaTargetGTEX_phenotype.txt.gz"),
                 sep="\t", encoding="latin1")
DISEASE = {'Acute Myeloid Leukemia':'LAML','Adrenocortical Cancer':'ACC','Bladder Urothelial Carcinoma':'BLCA','Brain Lower Grade Glioma':'LGG','Breast Invasive Carcinoma':'BRCA','Cervical & Endocervical Cancer':'CESC','Cholangiocarcinoma':'CHOL','Colon Adenocarcinoma':'COAD','Diffuse Large B-Cell Lymphoma':'DLBC','Esophageal Carcinoma':'ESCA','Glioblastoma Multiforme':'GBM','Head & Neck Squamous Cell Carcinoma':'HNSC','Kidney Chromophobe':'KICH','Kidney Clear Cell Carcinoma':'KIRC','Kidney Papillary Cell Carcinoma':'KIRP','Liver Hepatocellular Carcinoma':'LIHC','Lung Adenocarcinoma':'LUAD','Lung Squamous Cell Carcinoma':'LUSC','Mesothelioma':'MESO','Ovarian Serous Cystadenocarcinoma':'OV','Pancreatic Adenocarcinoma':'PAAD','Pheochromocytoma & Paraganglioma':'PCPG','Prostate Adenocarcinoma':'PRAD','Rectum Adenocarcinoma':'READ','Sarcoma':'SARC','Skin Cutaneous Melanoma':'SKCM','Stomach Adenocarcinoma':'STAD','Testicular Germ Cell Tumor':'TGCT','Thymoma':'THYM','Thyroid Carcinoma':'THCA','Uterine Carcinosarcoma':'UCS','Uterine Corpus Endometrioid Carcinoma':'UCEC','Uveal Melanoma':'UVM'}
ph = ph[ph._study == "TCGA"].copy()
ph["cancer"] = ph["detailed_category"].map(DISEASE)
s2c = dict(zip(ph["sample"].str[:15], ph.cancer))
add["cancer"] = add["sample"].map(s2c)
add = add[add.cancer.isin(C33)]
# Aran有样本但ABSOLUTE缺失的，也用GDC表回填ABSOLUTE
mask = pur["ABSOLUTE"].isna() & pur["sample"].isin(abs_map)
pur.loc[mask, "ABSOLUTE"] = pur.loc[mask, "sample"].map(abs_map)
pur.loc[mask, "ABSOLUTE_src"] = "GDC_PanCanAtlas_ABSOLUTE"
pur = pd.concat([pur, add], ignore_index=True).drop_duplicates("sample")
pur.to_csv(os.path.join(BASE, "purity_33ca.tsv"), sep="\t", index=False)
stat = pur.groupby("cancer").agg(n=("sample", "size"),
                                 n_CPE=("CPE", lambda x: int(x.notna().sum())),
                                 n_ABS=("ABSOLUTE", lambda x: int(x.notna().sum())))
logrec(step="purity", rows=len(pur), per_cancer=stat.T.to_dict())

# ---------- 任务4：CNV ----------
for f in sorted(glob.glob(os.path.join(ROOT, "data", "raw", "pancan", "cnv", "*.gz"))):
    b = os.path.basename(f)
    cancer = b.split(".")[0].replace("TCGA-", "")
    src = "ascat-ngs" if "ascat-ngs" in b else "ascat3"
    df = pd.read_csv(f, sep="\t")
    df["ens"] = df["Ensembl_ID"].str.split(".").str[0]
    df = df.drop_duplicates("ens").set_index("ens").drop(columns=["Ensembl_ID"])
    vals = df.values.astype(np.float32)
    thr = np.clip(vals - 2.0, -2.0, 2.0)
    out = pd.DataFrame(thr, index=df.index, columns=[c[:15] for c in df.columns])
    out = out.loc[:, ~out.columns.duplicated()]
    out.to_csv(os.path.join(BASE, f"{cancer}_cnv.tsv"), sep="\t")
    logrec(step="cnv", cancer=cancer, source=src, genes=len(out), samples=len(out.columns),
           frac_amplified=round(float((thr > 0).mean()), 4))
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
