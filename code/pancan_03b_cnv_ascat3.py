# -*- coding: utf-8 -*-
"""pancan_03b_cnv_ascat3.py — CNV整合 v2：33癌种统一用 gene-level_ascat3（SNP6-ASCAT，覆盖完整）
替代 03 版的 ascat-ngs（WXS-ASCAT，多癌种覆盖极差已记录）。clip(CN-2,-2,2)（修订#3公式）。
输出 data/processed/pancan/{CANCER}_cnv.tsv（覆盖旧文件）。"""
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

summ = {}
for f in sorted(glob.glob(os.path.join(ROOT, "data", "raw", "pancan", "cnv", "TCGA-*.gene-level_ascat3.tsv.gz"))):
    cancer = os.path.basename(f).split(".")[0].replace("TCGA-", "")
    df = pd.read_csv(f, sep="\t")
    df["ens"] = df["Ensembl_ID"].str.split(".").str[0]
    df = df.drop_duplicates("ens").set_index("ens").drop(columns=["Ensembl_ID"])
    thr = np.clip(df.values.astype(np.float32) - 2.0, -2.0, 2.0)
    out = pd.DataFrame(thr, index=df.index, columns=[c[:15] for c in df.columns])
    out = out.loc[:, ~out.columns.duplicated()]
    out.to_csv(os.path.join(BASE, f"{cancer}_cnv.tsv"), sep="\t")
    summ[cancer] = [len(out), len(out.columns), round(float((thr > 0).mean()), 4)]
logrec(step="cnv_v2_ascat3", cancers=len(summ),
       note="统一ascat3（SNP6-ASCAT）；替换ascat-ngs（WXS覆盖差：BLCA12/COAD23/UCEC7/THCA13/LUAD2例）",
       per_cancer={k: {"genes": v[0], "samples": v[1], "frac_amp": v[2]} for k, v in summ.items()})
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
