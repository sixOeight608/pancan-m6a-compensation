# -*- coding: utf-8 -*-
"""pancan_01_expr_preprocess.py — 泛癌表达预处理（任务4：3 个代表癌种 COAD/LIHC/LUAD 启动）

预注册方案 v1.1 §1.3/§2：
- Toil 矩阵 TcgaTargetGtex_rsem_gene_tpm.gz（已冻结，尺度核验=log2(TPM+0.001)）
- 统一转换为 log2(TPM+1)：TPM=2^x-0.001 → log2(TPM+1)=log2(2^x+0.999)
- 仅保留蛋白编码基因（GENCODE v22）；TARGET 剔除；同患者多 01 样本取第一个
输出：data/processed/pancan/{CANCER}_tumor_expr_log2tpm.tsv、{CANCER}_adjacent_expr_log2tpm.tsv、
      GTEx_{tissue}_expr_log2tpm.tsv；日志 logs/pancan_01_log.jsonl
随机种子 42（本步无随机过程）
"""
import gzip, json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "pancan")
PROC = os.path.join(ROOT, "data", "processed")
OUT = os.path.join(PROC, "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_01_log.jsonl")
os.makedirs(OUT, exist_ok=True)

CANCERS = ["COAD", "LIHC", "LUAD"]
DISEASE = {"COAD": "Colon Adenocarcinoma", "LIHC": "Liver Hepatocellular Carcinoma",
           "LUAD": "Lung Adenocarcinoma"}
GTEX_TISSUE = {"COAD": ["Colon - Transverse", "Colon - Sigmoid"],
               "LIHC": ["Liver"], "LUAD": ["Lung"]}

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
sel = {}   # group -> sample list
for c in CANCERS:
    sub = ph[(ph._study == "TCGA") & (ph["detailed_category"] == DISEASE[c])]
    tum = sub[sub["sample"].str[13:15] == "01"]["sample"].tolist()
    adj = sub[sub["sample"].str[13:15] == "11"]["sample"].tolist()
    sel[f"{c}_tumor"] = tum
    sel[f"{c}_adjacent"] = adj
    gt = ph[(ph._study == "GTEX") & (ph["primary disease or tissue"].isin(GTEX_TISSUE[c]))]
    sel[f"GTEx_{c}"] = gt["sample"].tolist()
logrec(step="phenotype_select", counts={k: len(v) for k, v in sel.items()})

# 2) 表头列定位
with gzip.open(os.path.join(RAW, "TcgaTargetGtex_rsem_gene_tpm.gz"), "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
want = ["sample"] + [s for v in sel.values() for s in v]
want_set = set(want)
usecols = [c for c in header if c in want_set]
missing = want_set - set(usecols)
logrec(step="header", total_samples=len(header) - 1, selected=len(usecols) - 1,
       missing=sorted(missing))

# 3) 读取目标列
df = pd.read_csv(os.path.join(RAW, "TcgaTargetGtex_rsem_gene_tpm.gz"),
                 sep="\t", usecols=usecols)
logrec(step="read", shape=list(df.shape), elapsed_s=round(time.time() - t0, 1))

# 4) 蛋白编码过滤（GENCODE v22；矩阵 ID 带版本号 → 去版本）
genes = pd.read_csv(os.path.join(PROC, "gencode_v22_genes.tsv"), sep="\t")
pc = set(genes.loc[genes.gene_type == "protein_coding", "ensembl"])
df["ensembl"] = df["sample"].str.split(".").str[0]
before = len(df)
df = df[df["ensembl"].isin(pc)].drop_duplicates("ensembl").set_index("ensembl").drop(columns=["sample"])
logrec(step="protein_coding_filter", genes_before=before, genes_after=len(df))

# 5) 尺度转换 log2(TPM+0.001) → log2(TPM+1)
mat = df.values.astype(np.float64)
mat = np.log2(np.power(2.0, mat) + 0.999)
df = pd.DataFrame(mat, index=df.index, columns=df.columns)
chk = float(df.values.min())
logrec(step="scale_convert", formula="log2(2^x+0.999)", min_after=round(chk, 4),
       note="原地板-9.9658→转换后≈0（log2(1.000)=0.0007）")

# 6) 患者去重 + 分组输出
written = {}
for c in CANCERS:
    for kind in ["tumor", "adjacent"]:
        samples = [s for s in sel[f"{c}_{kind}"] if s in df.columns]
        if kind == "tumor":
            seen, keep = set(), []
            for s in sorted(samples):          # 稳定顺序，同患者取第一个01
                pid = s[:12]
                if pid not in seen:
                    seen.add(pid); keep.append(s)
            dup = len(samples) - len(keep)
            samples = keep
        else:
            dup = 0
        out = df[samples]
        path = os.path.join(OUT, f"{c}_{kind}_expr_log2tpm.tsv")
        out.to_csv(path, sep="\t")
        written[f"{c}_{kind}"] = [len(samples), dup, os.path.getsize(path)]
    gsamples = [s for s in sel[f"GTEx_{c}"] if s in df.columns]
    gpath = os.path.join(OUT, f"GTEx_{c}_expr_log2tpm.tsv")
    df[gsamples].to_csv(gpath, sep="\t")
    written[f"GTEx_{c}"] = [len(gsamples), 0, os.path.getsize(gpath)]
logrec(step="write", files=written)
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
