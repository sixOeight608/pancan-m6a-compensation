#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
pancan_13_orthogonal.py — 输出 O8：GEO meRIP 队列正交验证
结构性限制（如实记录）：GEO 队列无 DNA 甲基化数据，模块 C 交互模型无法在其中复现；
本脚本仅执行三项可做的复核：
  复核一：TCGA 各癌种 HMS 基因在对应 GEO 队列肿瘤组织中的实测 m6A 峰覆盖率（vs Atlas strict 口径）
  复核二：补偿基因 KIRP·NOTCH3 / LGG·CA5B 在任一 GEO 队列中的实测 m6A 确认
  复核三：GSE179042 肿瘤组织 m6A+ vs m6A− 基因表达分布（描述性，非补偿检验）
"""
import os, io, tarfile, gzip, json, re, math, bisect, datetime
import pandas as pd

RAW_GEO = "data/raw/geo_merip"
RAW_M6A = "data/raw/m6a"
RAW = "data/raw"
RES = "results/pancan/tables"
LOGD = "results/pancan/logs"
os.makedirs(LOGD, exist_ok=True)
os.makedirs(RES, exist_ok=True)
LOGF = open(os.path.join(LOGD, "O8_orthogonal.jsonl"), "a", encoding="utf-8")

def log(event, **kw):
    rec = {"ts": datetime.datetime.now().isoformat(timespec="seconds"), "script": "pancan_13_orthogonal", "event": event, **kw}
    LOGF.write(json.dumps(rec, ensure_ascii=False) + "\n"); LOGF.flush()
    print(f"[{event}] " + " ".join(f"{k}={v}" for k, v in kw.items()), flush=True)

def norm_gene(g):
    if g is None: return ""
    g = str(g).strip()
    if g in ("", "-", ".", "NA", "None", "ELSE"): return ""
    if re.fullmatch(r"[-|.]+", g): return ""
    return g.upper()

log("start", note="O8 orthogonal validation")

# ============================================================
# Step 0 公共资源
# ============================================================
# Atlas strict 集合（主分析 D4 口径）
gs = pd.read_csv("data/processed/m6a_gene_sets.tsv", sep="\t", dtype=str)
atlas_strict = set(gs.loc[gs["m6a_strict"] == "1", "gene_name"].str.upper())
log("resource", atlas_strict_genes=len(atlas_strict))

# gencode v22 基因区间（GSE179657 MACS 峰重叠用；假定 hg38，见局限性）
genes_by_chrom = {}
with gzip.open(os.path.join(RAW, "gencode.v22.annotation.gtf.gz"), "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene": continue
        m = re.search(r'gene_name "([^"]+)"', p[8])
        if not m: continue
        genes_by_chrom.setdefault(p[0], []).append((int(p[3]), int(p[4]), m.group(1).upper()))
for c in genes_by_chrom:
    genes_by_chrom[c].sort()
n_gtf = sum(len(v) for v in genes_by_chrom.values())
log("resource", gencode_v22_genes=n_gtf)

def overlap_genes(chrom, s, e):
    out = set()
    lst = genes_by_chrom.get(chrom) or genes_by_chrom.get("chr" + chrom) or []
    starts = [g[0] for g in lst]
    i = bisect.bisect_right(starts, e) - 1
    j = max(0, i - 2000)
    for k in range(j, min(len(lst), i + 1)):
        g0, g1, gn = lst[k]
        if g1 >= s and g0 <= e:
            out.add(gn)
    # 向前补查（start 排序，i 左侧可能有长基因）
    k = i
    while k >= 0 and lst[k][1] >= s and i - k < 5000:
        if lst[k][0] <= e: out.add(lst[k][2])
        k -= 1
    return out

# refGene NM→symbol（GSE120860 转录本坐标峰）
nm2gene = {}
with gzip.open(os.path.join(RAW, "refGene.hg38.txt.gz"), "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) > 12 and p[1].startswith("NM_"):
            nm2gene[p[1]] = p[12].upper()
log("resource", refgene_nm=len(nm2gene))

# ============================================================
# Step 1 峰→基因×样本矩阵（各队列适配）
# ============================================================
cohorts = {}  # name -> {"tumor": {sample: set}, "normal": {...}, "dropped": [...]}

# ---- GSE196429（COAD，exomePeak xlsx，T/N 各6）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    for i in range(1, 7):
        for grp, key in (("T", "tumor"), ("N", "normal")):
            fn = f"GSE196429_{grp}{i}_IPVS{grp}{i}_input_peak.xlsx"
            df = pd.read_excel(os.path.join(RAW_GEO, fn))
            genes = {norm_gene(x) for x in df["geneName"]} - {""}
            d[key][f"{grp}{i}"] = genes
    cohorts["GSE196429"] = d
    log("parse_ok", cohort="GSE196429", fmt="exomePeak_xlsx",
        tumor_samples=len(d["tumor"]), normal_samples=len(d["normal"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())))
except Exception as ex:
    log("parse_fail", cohort="GSE196429", error=repr(ex))

# ---- GSE179657（LUAD，MACS 基因组坐标峰，gencode v22 重叠；假定 hg38）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    tf = tarfile.open(os.path.join(RAW_GEO, "GSE179657_RAW.tar"))
    for m in tf.getmembers():
        mm = re.match(r"GSM\d+_([NT])(\d)_MACS_peaks\.txt\.gz", m.name)
        if not mm: continue
        key, idx = ("tumor" if mm.group(1) == "T" else "normal"), mm.group(2)
        raw = gzip.decompress(tf.extractfile(m).read()).decode("utf-8", "replace")
        genes = set()
        npeaks = 0
        for line in raw.splitlines():
            if not line or line.startswith("chr") is False and line[0].isdigit() is False:
                continue
            p = line.split("\t")
            if len(p) < 3 or not p[1].isdigit(): continue
            npeaks += 1
            genes |= overlap_genes("chr" + p[0], int(p[1]), int(p[2]))
        d[key][f"{mm.group(1)}{idx}"] = genes
    cohorts["GSE179657"] = d
    log("parse_ok", cohort="GSE179657", fmt="MACS_bed+gencodeOverlap(assume_hg38)",
        tumor_samples=len(d["tumor"]), normal_samples=len(d["normal"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())))
except Exception as ex:
    log("parse_fail", cohort="GSE179657", error=repr(ex))

# ---- GSE281749（BLCA，GLORI 单碱基 csv）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    tf = tarfile.open(os.path.join(RAW_GEO, "GSE281749_RAW.tar"))
    for m in tf.getmembers():
        mm = re.match(r"GSM\d+_(Tumoral|Paratumoral)(\d)_GLORI", m.name)
        if not mm: continue
        key = "tumor" if mm.group(1) == "Tumoral" else "normal"
        df = pd.read_csv(tf.extractfile(m), compression="gzip", dtype=str, sep=None, engine="python")
        gcol = next((c for c in df.columns if c.strip().lower() == "gene"), None)
        if gcol is None:
            d["dropped"].append(f"{m.name}(no_gene_col:{list(df.columns)[:6]})")
            continue
        genes = {norm_gene(x) for x in df[gcol]} - {""}
        d[key][f"{mm.group(1)[0]}{mm.group(2)}"] = genes
    cohorts["GSE281749"] = d
    log("parse_ok", cohort="GSE281749", fmt="GLORI_csv(Gene!=ELSE)",
        tumor_samples=len(d["tumor"]), normal_samples=len(d["normal"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())))
except Exception as ex:
    log("parse_fail", cohort="GSE281749", error=repr(ex))

# ---- GSE179907（PAAD，Circm6A counts，host-gene；IP_JunctionReads>0）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    tf = tarfile.open(os.path.join(RAW_GEO, "GSE179907_RAW.tar"))
    for m in tf.getmembers():
        mm = re.match(r"GSM\d+_A_(\d+)_(tumor|normal)(?:_rep\d)?_IP\.raw_count", m.name)
        if not mm: continue
        pid, key = mm.group(1), mm.group(2)
        raw = gzip.decompress(tf.extractfile(m).read()).decode("utf-8", "replace")
        df = pd.read_csv(io.StringIO(raw), sep="\t", dtype=str)
        ip = pd.to_numeric(df["IP_JunctionReads"], errors="coerce").fillna(0)
        genes = {norm_gene(x) for x in df.loc[ip > 0, "Gene_name"]} - {""}
        d[key].setdefault(f"A_{pid}", set()).update(genes)
    cohorts["GSE179907"] = d
    log("parse_ok", cohort="GSE179907", fmt="Circm6A_counts(host_gene,IP>0)",
        tumor_samples=len(d["tumor"]), normal_samples=len(d["normal"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())))
except Exception as ex:
    log("parse_fail", cohort="GSE179907", error=repr(ex))

# ---- GSE120860（LIHC，RefSeq 转录本坐标 BED；峰<100 过滤）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    for fn in sorted(os.listdir(RAW_GEO)):
        mm = re.match(r"GSE120860_(.+\d)([TP])\.bed\.gz$", fn)
        if not mm: continue
        pid, tp = mm.group(1), mm.group(2)
        key = "tumor" if tp == "T" else "normal"
        with gzip.open(os.path.join(RAW_GEO, fn), "rt") as f:
            lines = [l for l in f if l.strip()]
        if len(lines) < 100:
            d["dropped"].append(f"{pid}{tp}({len(lines)}peaks)")
            continue
        genes = set()
        for l in lines:
            p = l.rstrip("\n").split("\t")
            nm = p[0].split(".")[0]
            if nm in nm2gene: genes.add(nm2gene[nm])
        d[key][f"{pid}{tp}"] = genes
    cohorts["GSE120860"] = d
    log("parse_ok", cohort="GSE120860", fmt="RefSeq_bed+refGene_map", dropped_lowpeak=d["dropped"],
        tumor_samples=len(d["tumor"]), normal_samples=len(d["normal"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())) if d["tumor"] else 0)
except Exception as ex:
    log("parse_fail", cohort="GSE120860", error=repr(ex))

# ---- GSE119168（OV，经 m6A-Atlas API 的 6 个 omental 肿瘤条件）----
try:
    d = {"tumor": {}, "normal": {}, "dropped": []}
    for fn in sorted(os.listdir(RAW_M6A)):
        mm = re.match(r"m6A-Atlas2_MeRIP_peaks_cond_GSE119168_ovary_omental_tumor_age(\d+)\.txt$", fn)
        if not mm: continue
        df = pd.read_csv(os.path.join(RAW_M6A, fn), sep="\t", dtype=str)
        genes = {norm_gene(x) for x in df["GeneName"]} - {""}
        d["tumor"][f"age{mm.group(1)}"] = genes
    cohorts["GSE119168"] = d
    log("parse_ok", cohort="GSE119168", fmt="atlasAPI_perCondition(GeneName)",
        tumor_samples=len(d["tumor"]),
        genes_tumor_union=len(set().union(*d["tumor"].values())))
except Exception as ex:
    log("parse_fail", cohort="GSE119168", error=repr(ex))

# ============================================================
# Step 2 复核一：HMS 基因肿瘤组织实测 m6A 覆盖率
# ============================================================
COHORT_CANCER = [("GSE196429", "COAD"), ("GSE120860", "LIHC"), ("GSE179657", "LUAD"),
                 ("GSE281749", "BLCA"), ("GSE179907", "PAAD"), ("GSE119168", "OV")]

def fisher_greater(a, b, c, dd):
    """Fisher exact 单侧 P(X>=a)，2x2: [[a,b],[c,dd]]"""
    n = a + b + c + dd
    k = a + c; m = a + b
    def hyp(x):
        return math.comb(k, x) * math.comb(n - k, m - x) / math.comb(n, m)
    lo = max(0, m - (n - k)); hi = min(m, k)
    return min(1.0, sum(hyp(x) for x in range(a, hi + 1)))

rows = []
hms_detail = {}
for coh, cancer in COHORT_CANCER:
    if coh not in cohorts:
        log("check1_skip", cohort=coh, reason="parse_failed"); continue
    tumor_union = set().union(*cohorts[coh]["tumor"].values()) if cohorts[coh]["tumor"] else set()
    hms_tab = pd.read_csv(os.path.join(RES, f"{cancer}_HMS_genes.tsv"), sep="\t")
    hms_mask = hms_tab["HMS"].astype(str) == "True"
    hms = set(hms_tab.loc[hms_mask, "gene"].str.upper())
    nonhms = set(hms_tab.loc[~hms_mask, "gene"].str.upper())  # 背景=同癌种受检非HMS基因
    n_hms = len(hms)
    pos_c = hms & tumor_union
    pos_a = hms & atlas_strict
    both = pos_c & pos_a
    jac = len(both) / len(pos_c | pos_a) if (pos_c | pos_a) else 0
    # HMS 富集（vs 非 HMS 受检基因的队列覆盖率）
    nh_pos = nonhms & tumor_union
    a_, b_ = len(pos_c), n_hms - len(pos_c)
    c_, d_ = len(nh_pos), len(nonhms) - len(nh_pos)
    p_f = fisher_greater(a_, b_, c_, d_) if (a_ + b_ + c_ + d_) > 0 and n_hms > 0 else float("nan")
    hms_detail[cancer] = {"cohort_pos": sorted(pos_c), "atlas_pos": sorted(pos_a)}
    rows.append({
        "cohort": coh, "tcga_cancer": cancer,
        "n_tumor_samples": len(cohorts[coh]["tumor"]),
        "n_normal_samples": len(cohorts[coh]["normal"]),
        "dropped_samples": ";".join(cohorts[coh]["dropped"]) or "-",
        "n_genes_tumor_m6a_union": len(tumor_union),
        "n_HMS_genes": n_hms,
        "HMS_cohort_m6a_n": len(pos_c),
        "HMS_cohort_m6a_pct": round(100 * len(pos_c) / n_hms, 1) if n_hms else None,
        "HMS_atlas_strict_n": len(pos_a),
        "HMS_atlas_strict_pct": round(100 * len(pos_a) / n_hms, 1) if n_hms else None,
        "HMS_both_n": len(both),
        "HMS_jaccard_cohort_vs_atlas": round(jac, 3),
        "nonHMS_cohort_m6a_pct": round(100 * len(nh_pos) / len(nonhms), 1) if nonhms else None,
        "HMS_enrichment_fisher_p": f"{p_f:.3g}",
    })
    log("check1", cohort=coh, cancer=cancer, n_hms=n_hms,
        cohort_pos=f"{len(pos_c)}/{n_hms}", atlas_pos=f"{len(pos_a)}/{n_hms}",
        nonhms_pct=rows[-1]["nonHMS_cohort_m6a_pct"], fisher_p=rows[-1]["HMS_enrichment_fisher_p"])

# ============================================================
# Step 3 复核二：补偿基因实测确认
# ============================================================
comp_genes = {"KIRP": "NOTCH3", "LGG": "CA5B"}
comp_rows = []
for cancer, gene in comp_genes.items():
    g = gene.upper()
    rec = {"compensated_gene": f"{cancer}·{gene}", "atlas_strict": g in atlas_strict}
    for coh, _c in COHORT_CANCER:
        if coh not in cohorts: continue
        t = set().union(*cohorts[coh]["tumor"].values()) if cohorts[coh]["tumor"] else set()
        n = set().union(*cohorts[coh]["normal"].values()) if cohorts[coh]["normal"] else set()
        rec[f"{coh}_tumor"] = g in t
        rec[f"{coh}_normal"] = g in n
    comp_rows.append(rec)
    log("check2", gene=f"{cancer}·{gene}", **{k: v for k, v in rec.items() if k != "compensated_gene"})

# ============================================================
# Step 4 复核三：GSE179042 肿瘤 m6A+ vs m6A− 表达分布（描述性）
# ============================================================
desc = {}
try:
    fp = pd.read_excel(os.path.join(RAW_GEO, "GSE179042_4_genes_fpkm_expression.xlsx"))
    tumor_cols = [c for c in fp.columns if re.match(r"FPKM\.A\d+_input", c)]
    fp["gene"] = fp["gene_name"].str.upper()
    fp["meanT"] = fp[tumor_cols].astype(float).mean(axis=1)
    colon = pd.read_csv(os.path.join(RAW_M6A, "m6A-Atlas2_MeRIP_peaks_Colon.txt"), sep="\t", dtype=str)
    m6ap = set(colon.loc[colon["GSE_CellLine_Treatment"] == "GSE179042;Colon;cancer", "GeneName"].map(norm_gene)) - {""}
    fp["m6a"] = fp["gene"].isin(m6ap)
    import math as _m
    v = fp.dropna(subset=["meanT"])
    pos = sorted(_m.log2(x + 1) for x in v.loc[v["m6a"], "meanT"])
    neg = sorted(_m.log2(x + 1) for x in v.loc[~v["m6a"], "meanT"])
    def med(x): n = len(x); return (x[n // 2] if n % 2 else (x[n // 2 - 1] + x[n // 2]) / 2) if n else float("nan")
    # Mann-Whitney（正态近似，未做并列校正，描述性用途）
    allv = sorted([(x, 1) for x in pos] + [(x, 0) for x in neg])
    r1 = sum(i + 1 for i, (_, g) in enumerate(allv) if g == 1)
    n1, n2 = len(pos), len(neg)
    U1 = r1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2; sd = _m.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    z = (U1 - mu) / sd
    pz = math.erfc(abs(z) / _m.sqrt(2))
    desc = {"n_tumor_fpkm_cols": len(tumor_cols), "n_genes_fpkm": len(v),
            "n_m6a_pos": n1, "n_m6a_neg": n2,
            "median_log2fpkm_m6a_pos": round(med(pos), 3), "median_log2fpkm_m6a_neg": round(med(neg), 3),
            "mwu_z": round(z, 2), "mwu_p_approx": f"{pz:.3g}"}
    log("check3", **desc)
except Exception as ex:
    log("check3_fail", error=repr(ex))

# ============================================================
# Step 5 输出
# ============================================================
o8 = pd.DataFrame(rows)
key_findings = {
    "GSE196429": "COAD HMS基因在结直肠肿瘤组织实测m6A覆盖率",
    "GSE120860": "LIHC HMS基因在肝肿瘤组织实测m6A覆盖率（低峰样本已过滤）",
    "GSE179657": "LUAD HMS基因在肺肿瘤组织实测m6A覆盖率（MACS峰×gencode重叠，hg38假定）",
    "GSE281749": "BLCA HMS基因在膀胱肿瘤GLORI单碱基实测覆盖率（最高分辨率证据）",
    "GSE179907": "PAAD HMS基因在胰腺肿瘤实测覆盖率（circRNA host-gene口径，偏低估）",
    "GSE119168": "OV HMS基因在卵巢网膜转移瘤实测覆盖率（Atlas API条件）",
}
o8["key_finding"] = o8.apply(lambda r: (
    f"{key_findings.get(r['cohort'], r['cohort'])}: {r['HMS_cohort_m6a_n']}/{r['n_HMS_genes']}"
    f" ({r['HMS_cohort_m6a_pct']}%)，Atlas strict 口径 {r['HMS_atlas_strict_n']}/{r['n_HMS_genes']}"
    f" ({r['HMS_atlas_strict_pct']}%)"), axis=1)
o8.to_csv(os.path.join(RES, "O8_orthogonal.tsv"), sep="\t", index=False)
pd.DataFrame(comp_rows).to_csv(os.path.join(RES, "O8_compensated_genes_orthogonal.tsv"), sep="\t", index=False)
with open(os.path.join(RES, "O8_check3_GSE179042_expression.json"), "w", encoding="utf-8") as f:
    json.dump(desc, f, ensure_ascii=False, indent=1)
log("done", o8_rows=len(o8))
print("\n== O8 ==")
print(o8.to_string(index=False))
print("\n== 补偿基因 ==")
print(pd.DataFrame(comp_rows).to_string(index=False))
print("\n== 复核三 ==", json.dumps(desc, ensure_ascii=False))
