#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
02b · 构建"基因—m6A修饰"对应表（m6A-Atlas v2.0, 人源 hg38）

输入（data/raw/m6a/）：
  - m6A-Atlas2_hg38_CL_Tech.txt.gz      单碱基位点主表（427,760 位点）
  - m6A-Atlas2_MeRIP_peaks_*.txt        MeRIP 峰表（按细胞系/条件下载，41 个文件）
  - m6aatlas_merip_conditions_human.json MeRIP 条件元数据

输出（data/processed/）：
  - m6a_sites_singlebase.tsv   单碱基位点整理版（保留全部行）
  - m6a_gene_sets.tsv          每基因一行汇总（核心交付）

区域归类规则：
  "5'UTR/Exon" -> 5'UTR ; "3'UTR/Exon" -> 3'UTR ; "Exon" -> CDS ;
  "Intron" -> Intron ; 其余（Intergenic / 5'UTR/3'UTR/Exon 等）-> 其他
组织判定规则（对细胞系/组织名做大小写不敏感正则匹配）：
  colorectal : colon|rectum|colorectal|hct-?116|ht-?29|sw480|sw620|caco|dld-?1|lovo|rko|colo-?205|ls174t|hct-?8
  liver      : liver|hepatocyte|hepg2|huh-?7|hep3b|hcclm3|smmc-?7721|plc/prf|sk-?hep|mhcc|heparg
  endometrial: endometr|uter|ishikawa|hec-?1|rl95|an3ca|kle
"""
import gzip, json, re, sys, glob, os
import pandas as pd

RAW = "data/raw/m6a"
OUT = "data/processed"
os.makedirs(OUT, exist_ok=True)

# ---------- 区域归类 ----------
REGION_MAP = {
    "5'UTR/Exon": "5'UTR",
    "3'UTR/Exon": "3'UTR",
    "Exon": "CDS",
    "Intron": "Intron",
}
def map_region(raw):
    return REGION_MAP.get(raw, "其他")

# ---------- 组织判定 ----------
TISSUE_PATTERNS = {
    "colorectal": re.compile(r"colon|rectum|colorectal|hct-?116|ht-?29|sw480|sw620|caco|dld-?1|lovo|rko|colo-?205|ls174t|hct-?8", re.I),
    "liver": re.compile(r"liver|hepatocyte|hepg2|huh-?7|hep3b|hcclm3|smmc-?7721|plc/prf|sk-?hep|mhcc|heparg", re.I),
    "endometrial": re.compile(r"endometr|uter|ishikawa|hec-?1|rl95|an3ca|kle", re.I),
    "lung": re.compile(r"lung|a549|h1299|h1975|pc-?9|beas|h322|h6658|16hbe|calu|h460|h226|bronch", re.I),
    "esophagus": re.compile(r"esophag|kyse|ec109|ec9706|te-?1\b|oe33|oe19|heec|het-1a", re.I),
}
TISSUES = ["colorectal", "liver", "endometrial", "lung", "esophagus"]
def classify_tissue(cellline):
    hits = [t for t, p in TISSUE_PATTERNS.items() if p.search(cellline)]
    return hits  # 可能多命中（理论上不会），取全部

def norm_gene(g):
    if g is None:
        return ""
    g = str(g).strip()
    if g in ("", "-", ".", "NA"):
        return ""
    if re.fullmatch(r"[-|.]+", g):  # '-|-' 等占位符视为缺失
        return ""
    return g.upper()

# ============================================================
# 1. 单碱基位点主表
# ============================================================
print("== 读取单碱基位点主表 ...", flush=True)
sb = pd.read_csv(os.path.join(RAW, "m6A-Atlas2_hg38_CL_Tech.txt.gz"),
                 sep="\t", dtype=str, compression="gzip")
n_sb_rows = len(sb)
sb["gene_name"] = sb["Gene_Name"].map(norm_gene)
sb["region_category"] = sb["annotation"].map(map_region)
sb_empty_gene = int((sb["gene_name"] == "").sum())

sites_out = sb[["gene_name", "seqnames", "start", "annotation", "region_category",
                "Technique", "Cell_Line"]].rename(columns={
    "seqnames": "chr", "start": "pos", "annotation": "region_raw",
    "Technique": "techniques", "Cell_Line": "cell_lines"})
sites_out.to_csv(os.path.join(OUT, "m6a_sites_singlebase.tsv"), sep="\t", index=False)
print(f"   位点行数={n_sb_rows}, 空基因名行={sb_empty_gene}", flush=True)

# 单碱基层面：每基因聚合
sb_valid = sb[sb["gene_name"] != ""].copy()
def split_semi(s):
    return [x for x in str(s).split(";") if x and x != "-"]

agg = {}
for g, sub in sb_valid.groupby("gene_name", sort=False):
    techs, cls, regs = set(), set(), set()
    tissue_sb = {t: False for t in TISSUES}
    for t in sub["Technique"]:
        techs.update(split_semi(t))
    for c in sub["Cell_Line"]:
        for one in split_semi(c):
            cls.add(one)
            for thit in classify_tissue(one):
                tissue_sb[thit] = True
    regs.update(sub["region_category"])
    agg[g] = {
        "n_sb_sites": len(sub),
        "n_sb_techniques": len(techs),
        "sb_regions": ";".join(sorted(regs)),
        "sb_celllines": ";".join(sorted(cls)[:20]),
        "sb_tissue": tissue_sb,
    }
# 单碱基细胞系 → 组织判定清单（写日志用）
all_sb_cl = sorted({c for s in sb_valid["Cell_Line"] for c in split_semi(s)})
sb_cl_tissue = {c: classify_tissue(c) for c in all_sb_cl}

# ============================================================
# 2. MeRIP 峰表
# ============================================================
print("== 读取 MeRIP 峰表 ...", flush=True)
peak_files = sorted(glob.glob(os.path.join(RAW, "m6A-Atlas2_MeRIP_peaks_*.txt")))
frames = []
per_file_rows = {}
for f in peak_files:
    with open(f, encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
    skip = 1 if first.startswith("PeakID") else 0
    df = pd.read_csv(f, sep="\t", dtype=str, skiprows=skip,
                     names=["PeakID","Seqname","Start","End","Width","Strand","GeneID","GeneName",
                            "Log2FC","PValue","TPM","Region","CellLine","GSE_CellLine_Treatment",
                            "SupportMethods","CallPeakMethods"] if skip else None)
    if skip == 0:
        df.columns = ["PeakID","Seqname","Start","End","Width","Strand","GeneID","GeneName",
                      "Log2FC","PValue","TPM","Region","CellLine","GSE_CellLine_Treatment",
                      "SupportMethods","CallPeakMethods"][:len(df.columns)]
    per_file_rows[os.path.basename(f)] = len(df)
    frames.append(df)
pk = pd.concat(frames, ignore_index=True)
n_pk_rows = len(pk)

def pick_gene(row):
    g = norm_gene(row["GeneName"])
    if g:
        return g
    return norm_gene(row["GeneID"])  # GeneName 为 '-' 时回退 GeneID
pk["gene_name"] = pk.apply(pick_gene, axis=1)
pk["region_category"] = pk["Region"].map(map_region)
pk_empty_gene = int((pk["gene_name"] == "").sum())
pk_valid = pk[pk["gene_name"] != ""]
print(f"   峰行数={n_pk_rows}（{len(peak_files)} 文件）, 空基因名行={pk_empty_gene}", flush=True)

# MeRIP 条件 → 组织判定（优先用元数据 JSON 的 Cell_line 字段）
cond_meta = json.load(open(os.path.join(RAW, "m6aatlas_merip_conditions_human.json")))["data"]
cond2cl = {r["Condition_ID"]: r["Cell_line"] for r in cond_meta}
def cond_cellline(cond):
    if cond in cond2cl:
        return cond2cl[cond]
    parts = str(cond).split(";")
    return parts[1] if len(parts) >= 2 else str(cond)

all_conds = sorted(pk["GSE_CellLine_Treatment"].dropna().unique())
cond_tissue = {}
for c in all_conds:
    cond_tissue[c] = classify_tissue(cond_cellline(c))

# 每基因 × MeRIP 条件聚合
merip_agg = {}
for g, sub in pk_valid.groupby("gene_name", sort=False):
    conds = set(sub["GSE_CellLine_Treatment"].dropna())
    tcount = {t: 0 for t in TISSUES}
    for c in conds:
        for thit in cond_tissue.get(c, []):
            tcount[thit] += 1
    rec = {
        "n_merip_conditions_total": len(conds),
        "merip_regions": ";".join(sorted(set(sub["region_category"]))),
    }
    for t in TISSUES:
        rec[f"n_merip_conditions_{t}"] = tcount[t]
    merip_agg[g] = rec

# ============================================================
# 3. 合并成每基因一行
# ============================================================
print("== 合并基因集 ...", flush=True)
all_genes = sorted(set(agg) | set(merip_agg))
rows = []
for g in all_genes:
    a = agg.get(g, {})
    m = merip_agg.get(g, {})
    n_sb = a.get("n_sb_sites", 0)
    n_mc = m.get("n_merip_conditions_total", 0)
    strict = 1 if n_sb >= 1 else 0
    loose = 1 if (strict == 1 or n_mc >= 2) else 0
    sb_t = a.get("sb_tissue", {t: False for t in TISSUES})
    rec = {
        "gene_name": g,
        "n_sb_sites": n_sb,
        "n_sb_techniques": a.get("n_sb_techniques", 0),
        "sb_regions": a.get("sb_regions", ""),
        "sb_celllines": a.get("sb_celllines", ""),
        "n_merip_conditions_total": n_mc,
    }
    for t in TISSUES:
        rec[f"n_merip_conditions_{t}"] = m.get(f"n_merip_conditions_{t}", 0)
    rec["merip_regions"] = m.get("merip_regions", "")
    rec["m6a_strict"] = strict
    rec["m6a_loose"] = loose
    for t in TISSUES:
        rec[f"m6a_tissue_{t}"] = 1 if (sb_t.get(t, False) or m.get(f"n_merip_conditions_{t}", 0) >= 1) else 0
    rows.append(rec)
genes_df = pd.DataFrame(rows)
genes_df.to_csv(os.path.join(OUT, "m6a_gene_sets.tsv"), sep="\t", index=False)

# ============================================================
# 4. 统计输出（供日志）
# ============================================================
print("\n===== STATS =====")
print(f"单碱基位点行数: {n_sb_rows}  (空基因名: {sb_empty_gene})")
print(f"MeRIP峰行数: {n_pk_rows}  (空基因名: {pk_empty_gene})")
print(f"基因总数(并集): {len(genes_df)}")
print(f"严格集 m6a_strict=1: {int(genes_df['m6a_strict'].sum())}")
print(f"宽松集 m6a_loose=1: {int(genes_df['m6a_loose'].sum())}")
for t in TISSUES:
    print(f"组织集 {t}: {int(genes_df[f'm6a_tissue_{t}'].sum())}")
print("\n-- 单碱基位点区域分布 --")
print(sb["region_category"].value_counts().to_string())
print("\n-- MeRIP峰区域分布 --")
print(pk["region_category"].value_counts().to_string())
print("\n-- 单碱基技术分布(拆分;) --")
tech_counter = {}
for s in sb_valid["Technique"]:
    for t in split_semi(s):
        tech_counter[t] = tech_counter.get(t, 0) + 1
for k, v in sorted(tech_counter.items(), key=lambda x: -x[1]):
    print(f"  {k}: {v}")
print("\n-- 单碱基细胞系→组织判定 --")
for c, hits in sb_cl_tissue.items():
    print(f"  {c}: {'/'.join(hits) if hits else '-'}")
print("\n-- MeRIP条件→组织判定（已下载条件中命中组织的） --")
for t in TISSUES:
    cs = [c for c, hits in cond_tissue.items() if t in hits]
    print(f"  [{t}] {len(cs)} 个条件:")
    for c in cs:
        print(f"    {c}")
print(f"\nMeRIP已下载独特条件总数: {len(all_conds)}")
print("每文件行数:", json.dumps(per_file_rows, ensure_ascii=False))
