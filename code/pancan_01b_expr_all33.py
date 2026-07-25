# -*- coding: utf-8 -*-
"""pancan_01b_expr_all33.py — 泛癌表达预处理：全部 33 癌种 + 对应 GTEx 组织

预注册方案 v1.1 §1.3/§2（延续 pancan_01 的规则）：
- Toil 矩阵（log2(TPM+0.001)）→ log2(TPM+1)：log2(2^x + 0.999)
- 仅蛋白编码（GENCODE v22）；TARGET 剔除；同患者多 01 样本取第一个（排序后首个）
- GTEx 组织映射：与 data/freeze/sample_counts.tsv / freeze_log.md 中写明的映射一致
输出：data/processed/pancan/{CANCER}_tumor_expr_log2tpm.tsv / {CANCER}_adjacent_expr_log2tpm.tsv /
      GTEx_{CANCER}_expr_log2tpm.tsv；日志 logs/pancan_01b_log.jsonl
内存策略：chunksize=10000 行分块读取 + 每块即时尺度转换；单趟扫描。
"""
import gzip, json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "pancan")
PROC = os.path.join(ROOT, "data", "processed")
OUT = os.path.join(PROC, "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_01b_log.jsonl")
os.makedirs(OUT, exist_ok=True)

DISEASE = {'LAML':'Acute Myeloid Leukemia','ACC':'Adrenocortical Cancer','BLCA':'Bladder Urothelial Carcinoma',
'LGG':'Brain Lower Grade Glioma','BRCA':'Breast Invasive Carcinoma','CESC':'Cervical & Endocervical Cancer',
'CHOL':'Cholangiocarcinoma','COAD':'Colon Adenocarcinoma','DLBC':'Diffuse Large B-Cell Lymphoma',
'ESCA':'Esophageal Carcinoma','GBM':'Glioblastoma Multiforme','HNSC':'Head & Neck Squamous Cell Carcinoma',
'KICH':'Kidney Chromophobe','KIRC':'Kidney Clear Cell Carcinoma','KIRP':'Kidney Papillary Cell Carcinoma',
'LIHC':'Liver Hepatocellular Carcinoma','LUAD':'Lung Adenocarcinoma','LUSC':'Lung Squamous Cell Carcinoma',
'MESO':'Mesothelioma','OV':'Ovarian Serous Cystadenocarcinoma','PAAD':'Pancreatic Adenocarcinoma',
'PCPG':'Pheochromocytoma & Paraganglioma','PRAD':'Prostate Adenocarcinoma','READ':'Rectum Adenocarcinoma',
'SARC':'Sarcoma','SKCM':'Skin Cutaneous Melanoma','STAD':'Stomach Adenocarcinoma',
'TGCT':'Testicular Germ Cell Tumor','THYM':'Thymoma','THCA':'Thyroid Carcinoma',
'UCS':'Uterine Carcinosarcoma','UCEC':'Uterine Corpus Endometrioid Carcinoma','UVM':'Uveal Melanoma'}
CANCERS33 = list(DISEASE.keys())

# GTEx 组织映射（freeze_log/sample_counts 已定稿；空列表=GTEx 无对应组织）
GTEX_MAP = {
 'ACC':['Adrenal Gland'],'BLCA':['Bladder'],'BRCA':['Breast - Mammary Tissue'],
 'CESC':['Cervix - Ectocervix','Cervix - Endocervix'],'CHOL':[],
 'COAD':['Colon - Transverse','Colon - Sigmoid'],'DLBC':['Whole Blood'],
 'ESCA':['Esophagus - Mucosa'],'GBM':['Brain - Cortex'],
 'HNSC':['Minor Salivary Gland'],'KICH':['Kidney - Cortex'],'KIRC':['Kidney - Cortex'],
 'KIRP':['Kidney - Cortex'],'LAML':['Whole Blood'],'LGG':['Brain - Cortex'],
 'LIHC':['Liver'],'LUAD':['Lung'],'LUSC':['Lung'],'MESO':['Lung'],
 'OV':['Ovary'],'PAAD':['Pancreas'],'PCPG':['Adrenal Gland'],'PRAD':['Prostate'],
 'READ':['Colon - Sigmoid'],'SARC':['Muscle - Skeletal','Adipose - Subcutaneous'],
 'SKCM':['Skin - Sun Exposed (Lower Leg)','Skin - Not Sun Exposed (Suprapubic)'],
 'STAD':['Stomach'],'TGCT':['Testis'],'THCA':['Thyroid'],'THYM':[],
 'UCEC':['Uterus'],'UCS':['Uterus'],'UVM':[]}

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
open(LOG, "w").close()

# 1) 表型 → 目标样本
ph = pd.read_csv(os.path.join(RAW, "TcgaTargetGTEX_phenotype.txt.gz"), sep="\t", encoding="latin1")
ph = ph[ph["detailed_category"].notna()]
sel, groups = {}, []   # group -> (samples, outfile)
for c in CANCERS33:
    sub = ph[(ph._study == "TCGA") & (ph["detailed_category"] == DISEASE[c])]
    tum = sub[sub["sample"].str[13:15].isin(["01", "03"])]["sample"].tolist()
    adj = sub[sub["sample"].str[13:15] == "11"]["sample"].tolist()
    sel[f"{c}_tumor"] = tum; groups.append((f"{c}_tumor", os.path.join(OUT, f"{c}_tumor_expr_log2tpm.tsv")))
    sel[f"{c}_adjacent"] = adj; groups.append((f"{c}_adjacent", os.path.join(OUT, f"{c}_adjacent_expr_log2tpm.tsv")))
    if GTEX_MAP[c]:
        gt = ph[(ph._study == "GTEX") & (ph["primary disease or tissue"].isin(GTEX_MAP[c]))]["sample"].tolist()
        sel[f"GTEx_{c}"] = gt; groups.append((f"GTEx_{c}", os.path.join(OUT, f"GTEx_{c}_expr_log2tpm.tsv")))
logrec(step="phenotype_select", n_groups=len(groups),
       tumor={c: len(sel[f"{c}_tumor"]) for c in CANCERS33},
       adjacent={c: len(sel[f"{c}_adjacent"]) for c in CANCERS33})

# 2) 表头列定位
with gzip.open(os.path.join(RAW, "TcgaTargetGtex_rsem_gene_tpm.gz"), "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
want_set = {s for v in sel.values() for s in v}
usecols = [c for c in header if c == "sample" or c in want_set]
logrec(step="header", total_samples=len(header) - 1, selected=len(usecols) - 1,
       missing=sorted(want_set - set(usecols)))

# 3) 蛋白编码集合
genes = pd.read_csv(os.path.join(PROC, "gencode_v22_genes.tsv"), sep="\t")
pc = set(genes.loc[genes.gene_type == "protein_coding", "ensembl"])

# 4) 分块读取 + 尺度转换 + 蛋白编码过滤
chunks = []
n_raw = 0
for ch in pd.read_csv(os.path.join(RAW, "TcgaTargetGtex_rsem_gene_tpm.gz"),
                      sep="\t", usecols=usecols, chunksize=10000):
    n_raw += len(ch)
    ens = ch["sample"].str.split(".").str[0]
    m = ens.isin(pc).values
    vals = ch.loc[m, usecols[1:]].values.astype(np.float32)
    vals = np.log2(np.power(2.0, vals, dtype=np.float64) + 0.999).astype(np.float32)
    part = pd.DataFrame(vals, columns=usecols[1:])
    part.insert(0, "ensembl", ens[m].values)
    chunks.append(part)
logrec(step="read_convert", genes_raw=n_raw, chunks=len(chunks), elapsed_s=round(time.time() - t0, 1))
df = pd.concat(chunks, ignore_index=True)
df = df.drop_duplicates("ensembl").set_index("ensembl")
logrec(step="protein_coding_filter", genes_after=len(df))

# 5) 分组输出（肿瘤患者去重：排序后同患者取第一个）
written, tumor_counts = {}, {}
for gname, path in groups:
    samples = [s for s in sel[gname] if s in df.columns]
    dup = 0
    if gname.endswith("_tumor"):
        seen, keep = set(), []
        for s in sorted(samples):
            pid = s[:12]
            if pid not in seen:
                seen.add(pid); keep.append(s)
        dup = len(samples) - len(keep); samples = keep
        tumor_counts[gname.replace("_tumor", "")] = len(samples)
    df[samples].to_csv(path, sep="\t")
    written[gname] = [len(samples), dup, os.path.getsize(path)]
logrec(step="write", n_files=len(written), detail=written)
logrec(step="done", tumor_counts=tumor_counts, elapsed_s=round(time.time() - t0, 1))
