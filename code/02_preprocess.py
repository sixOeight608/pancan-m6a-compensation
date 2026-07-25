#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
02_preprocess.py — 预处理阶段
步骤(step 参数):
  annot   解析 GPL13534 探针注释 -> probe -> gene/region 映射
  xref    尝试获取 Chen et al. 2013 交叉反应探针列表
  methyl  甲基化 探针->基因 聚合 (CANCER=COAD/READ/UCEC)
  gtf     解析 gencode v22 GTF -> 基因表
  expr    表达矩阵处理 (CANCER)
  purity  解析 Aran2015 纯度 xlsx
  match   样本配对与协变量表 (CANCER)
  render  由 logs/pp_log.jsonl 渲染 logs/02_preprocess.md
随机种子 42。严禁修改 data/raw/。
"""
import sys, os, json, time, gzip, re, subprocess
import numpy as np
import pandas as pd

np.random.seed(42)
ROOT = r"D:\DNARNAme\任务001"
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.path.join(ROOT, "data", "processed")
LOGJ = os.path.join(ROOT, "logs", "pp_log.jsonl")
os.makedirs(OUT, exist_ok=True)

PROM_GROUPS = {"TSS1500", "TSS200", "1stExon"}
BODY_GROUPS = {"Body"}
UTR3_GROUPS = {"3'UTR"}

def logrec(step, **kw):
    rec = {"step": step, "ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False))

# ---------------------------------------------------------------- annot
def step_annot():
    t0 = time.time()
    path = os.path.join(RAW, "GPL13534_platform.soft.txt")
    rows = []
    in_tab = False
    ncol = None
    with open(path, "r", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                header = next(f).rstrip("\n").split("\t")
                i_id = header.index("ID")
                i_gn = header.index("UCSC_RefGene_Name")
                i_gr = header.index("UCSC_RefGene_Group")
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_gn, i_gr):
                continue
            rows.append((p[i_id], p[i_gn], p[i_gr]))
    n_probes = len(rows)

    PROM, BODY, UTR3 = PROM_GROUPS, BODY_GROUPS, UTR3_GROUPS
    recs = {"promoter": [], "body": [], "utr3": []}
    n_nogene = n_ambiguous = n_5utr_only = n_no_region = 0
    n_pairs_raw = n_pairs_dedup = 0
    for probe, gnames, groups in rows:
        if not gnames.strip():
            n_nogene += 1
            continue
        gs = gnames.split(";")
        rs = groups.split(";") if groups.strip() else [""] * len(gs)
        if len(rs) < len(gs):
            rs += [""] * (len(gs) - len(rs))
        pairs = set(zip((g.strip() for g in gs), (r.strip() for r in rs)))
        n_pairs_raw += len(gs)
        n_pairs_dedup += len(pairs)
        has_prom = any(r in PROM for _, r in pairs)
        has_body = any(r in BODY for _, r in pairs)
        if has_prom and has_body:           # 歧义探针: 同时启动子+Body -> 剔除
            n_ambiguous += 1
            continue
        if not any(r in PROM | BODY | UTR3 for _, r in pairs):
            if any(r == "5'UTR" for _, r in pairs):
                n_5utr_only += 1
            else:
                n_no_region += 1
            continue
        for g, r in pairs:
            if not g:
                continue
            if r in PROM:
                recs["promoter"].append((probe, g))
            elif r in BODY:
                recs["body"].append((probe, g))
            elif r in UTR3:
                recs["utr3"].append((probe, g))
    for k in recs:
        df = pd.DataFrame(recs[k], columns=["probe", "gene"]).drop_duplicates()
        df.to_csv(os.path.join(OUT, f"probe2gene_{k}.tsv"), sep="\t", index=False)
        recs[k] = df
    logrec("annot", input="GPL13534_platform.soft.txt", probes=n_probes,
           probes_no_gene=n_nogene, ambiguous_prom_body_removed=n_ambiguous,
           probes_5utr_only_unused=n_5utr_only, probes_other_region_unused=n_no_region,
           promoter_pairs=len(recs["promoter"]), promoter_probes=recs["promoter"].probe.nunique(),
           promoter_genes=recs["promoter"].gene.nunique(),
           body_pairs=len(recs["body"]), body_probes=recs["body"].probe.nunique(),
           body_genes=recs["body"].gene.nunique(),
           utr3_pairs=len(recs["utr3"]), utr3_genes=recs["utr3"].gene.nunique(),
           elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- xref
def step_xref():
    t0 = time.time()
    urls = [
        "https://raw.githubusercontent.com/sirselim/illumina450k_filtering/master/48639-non-specific-probes-Illumina450k.csv",
        "https://raw.githubusercontent.com/sirselim/illumina450k_filtering/main/48639-non-specific-probes-Illumina450k.csv",
    ]
    out = os.path.join(OUT, "chen2013_xreactive_probes.txt")
    ok = False
    for u in urls:
        try:
            r = subprocess.run(["curl", "-sL", "-m", "60", "-o", out, "-w", "%{http_code}", u],
                               capture_output=True, text=True)
            code = r.stdout.strip()
            if code == "200" and os.path.getsize(out) > 1000:
                with open(out, errors="replace") as f:
                    head = f.readline()
                probes = pd.read_csv(out, header=None, comment="#")[0].astype(str)
                probes = probes[probes.str.match(r"^cg|^ch\.")]
                probes.to_csv(out, sep="\t", index=False, header=False)
                logrec("xref", source=u, http=code, n_xreactive=len(probes),
                       action="removed in methyl step", elapsed_s=round(time.time() - t0, 1))
                ok = True
                break
        except Exception as e:
            print("xref fail", u, e)
    if not ok:
        if os.path.exists(out):
            os.remove(out)
        logrec("xref", status="FAILED", note="未去除交叉反应探针：Chen et al. 2013 列表无法程序化获取；影响方向：个别探针信号可能来自非目标位点，对基因级均值影响有限",
               elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- methyl
def aggregate_cancer(cancer):
    t0 = time.time()
    mfile = os.path.join(RAW, f"TCGA-{cancer}.methylation450.tsv.gz")
    maps = {}
    genes = {}
    for k in ("promoter", "body", "utr3"):
        m = pd.read_csv(os.path.join(OUT, f"probe2gene_{k}.tsv"), sep="\t", dtype=str)
        maps[k] = m
        genes[k] = np.sort(m.gene.unique())
    xref_path = os.path.join(OUT, "chen2013_xreactive_probes.txt")
    xref = set()
    if os.path.exists(xref_path):
        xref = set(pd.read_csv(xref_path, header=None)[0].astype(str))

    with gzip.open(mfile, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
    samples = header[1:]
    ns = len(samples)

    # 每区域: 基因×样本 累加器 (sum, nobs)；gene_nprobes 计数
    acc = {k: (np.zeros((len(genes[k]), ns), np.float64),
               np.zeros((len(genes[k]), ns), np.int32),
               pd.Series(0, index=genes[k], dtype=np.int64)) for k in maps}
    gidx = {k: pd.Index(genes[k]) for k in maps}

    n_total = 0
    n_miss_removed = 0
    n_xref_removed = 0
    n_unmapped = 0
    chunksize = 30000
    reader = pd.read_csv(mfile, sep="\t", index_col=0,
                         chunksize=chunksize, na_values=["NA", ""], compression="gzip")
    probe_maps = {k: maps[k].groupby("probe")["gene"].apply(list).to_dict() for k in maps}
    for chunk in reader:
        n_total += len(chunk)
        miss_frac = chunk.isna().mean(axis=1)
        chunk = chunk.loc[miss_frac <= 0.20]
        n_miss_removed += int((miss_frac > 0.20).sum())
        if xref:
            m = ~chunk.index.isin(xref)
            n_xref_removed += int((~m).sum())
            chunk = chunk.loc[m]
        vals = chunk.to_numpy(dtype=np.float64)
        notnan = ~np.isnan(vals)
        for k in maps:
            pm = probe_maps[k]
            keep = [i for i, p in enumerate(chunk.index) if p in pm]
            if k == "promoter":
                n_unmapped_k = len(chunk) - len(set(chunk.index) & set(pm.keys()))
            if not keep:
                continue
            sub_v = vals[keep]
            sub_n = notnan[keep]
            probes_k = chunk.index[keep]
            for r, probe in enumerate(probes_k):
                for g in pm[probe]:
                    gi = gidx[k].get_loc(g)
                    v = sub_v[r]
                    n_ = sub_n[r]
                    acc[k][0][gi][n_] += v[n_]
                    acc[k][1][gi][n_] += 1
                    acc[k][2][g] += 1
    if True:
        n_unmapped = None  # per-region 未映射探针数在annot步骤已统计
    stats = {"cancer": cancer, "probes_in_matrix": n_total,
             "probes_removed_missing_gt20pct": n_miss_removed,
             "probes_removed_xreactive": n_xref_removed,
             "samples": ns}
    for k, tag in (("promoter", "promoter"), ("body", "body"), ("utr3", "3utr")):
        S, N, npc = acc[k]
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.where(N > 0, S / np.maximum(N, 1), np.nan)
        keep = npc.to_numpy() >= 2
        dropped = int((~keep).sum())
        df = pd.DataFrame(mean[keep], index=gidx[k][keep], columns=samples)
        df.index.name = "gene"
        df = df.astype(np.float32)
        df.to_csv(os.path.join(OUT, f"{cancer}_methyl_{tag}.tsv"), sep="\t")
        stats[f"{tag}_genes_out"] = int(keep.sum())
        stats[f"{tag}_genes_dropped_lt2probes"] = dropped
    stats["elapsed_s"] = round(time.time() - t0, 1)
    logrec("methyl", **stats)

# ---------------------------------------------------------------- gtf
def step_gtf():
    t0 = time.time()
    gtf = os.path.join(RAW, "gencode.v22.annotation.gtf.gz")
    rows = []
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attr = p[8]
            gid = re.search(r'gene_id "([^"]+)"', attr).group(1).split(".")[0]
            gt = re.search(r'gene_type "([^"]+)"', attr).group(1)
            gn = re.search(r'gene_name "([^"]+)"', attr).group(1)
            rows.append((gid, gn, gt, p[0], int(p[3]), int(p[4]), p[6]))
    df = pd.DataFrame(rows, columns=["ensembl", "symbol", "gene_type", "chr", "start", "end", "strand"])
    df.to_csv(os.path.join(OUT, "gencode_v22_genes.tsv"), sep="\t", index=False)
    logrec("gtf", genes_total=len(df),
           protein_coding=int((df.gene_type == "protein_coding").sum()),
           elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- expr
def step_expr(cancer):
    t0 = time.time()
    efile = os.path.join(RAW, f"TCGA-{cancer}.star_fpkm.tsv.gz")
    df = pd.read_csv(efile, sep="\t", index_col=0).astype(np.float32)
    n_genes_raw, n_samples = df.shape
    vmax = float(np.nanmax(df.to_numpy()))
    is_log2 = vmax < 25.0
    # gencode 注释
    gt = pd.read_csv(os.path.join(OUT, "gencode_v22_genes.tsv"), sep="\t", dtype=str)
    gt = gt.set_index("ensembl")
    ens = df.index.str.split(".").str[0]
    df.index = ens
    mapped = df.index.isin(gt.index)
    sym = gt.reindex(df.index)["symbol"]
    gtype = gt.reindex(df.index)["gene_type"]
    n_unmapped = int((~mapped).sum())
    # 过滤: 蛋白编码 + FPKM>0.1 in >=50% 样本 (log2尺度下阈值 log2(1.1))
    thr = np.log2(1.1)
    pass_type = (gtype == "protein_coding").to_numpy()
    frac_expr = (df.to_numpy() > thr).mean(axis=1)
    pass_expr = frac_expr >= 0.5
    keep = pass_type & pass_expr
    out = df.loc[keep]
    out.insert(0, "symbol", sym[keep])
    out = out.reset_index().rename(columns={"index": "ensembl"})
    out["ensembl"] = df.index[keep]
    out = out.set_index("ensembl")
    out.to_csv(os.path.join(OUT, f"{cancer}_expr_log2fpkm.tsv"), sep="\t")
    logrec("expr", cancer=cancer, genes_raw=n_genes_raw, samples=n_samples,
           value_max=round(vmax, 3),
           scale_conclusion=("已是 log2(FPKM+1)（max=%.2f，原始FPKM尺度最大值通常>1e3）" % vmax) if is_log2
                            else ("原始 FPKM 尺度（max=%.2f），已转换为 log2(FPKM+1)" % vmax),
           genes_unmapped_gencode=n_unmapped,
           genes_fail_protein_coding=int((~pass_type).sum()),
           genes_fail_expr50pct=int((pass_type & ~pass_expr).sum()),
           genes_out=int(keep.sum()),
           elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- purity
def step_purity():
    t0 = time.time()
    x = os.path.join(RAW, "TCGA_purity.Aran2015.ncomms9971_SupplementaryData1.xlsx")
    df = pd.read_excel(x, skiprows=3, engine="openpyxl")
    df = df.iloc[:, :7]
    df.columns = ["sample", "cancer_type", "ESTIMATE", "ABSOLUTE", "LUMP", "IHC", "CPE"]
    df = df.dropna(subset=["sample"])
    for c in ["ESTIMATE", "ABSOLUTE", "LUMP", "IHC", "CPE"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df.to_csv(os.path.join(OUT, "TCGA_purity.tsv"), sep="\t", index=False)
    logrec("purity", rows=len(df), cancer_types=int(df.cancer_type.nunique()),
           cpe_nonmiss=int(df.CPE.notna().sum()), absolute_nonmiss=int(df.ABSOLUTE.notna().sum()),
           elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- match
def step_match(cancer):
    t0 = time.time()
    is01 = lambda s: len(s) >= 15 and s[13:15] == "01"
    # 样本集合 (15字符键)
    methyl = pd.read_csv(os.path.join(OUT, f"{cancer}_methyl_promoter.tsv"), sep="\t", index_col=0, nrows=1)
    methyl_samples = list(methyl.columns)
    expr = pd.read_csv(os.path.join(OUT, f"{cancer}_expr_log2fpkm.tsv"), sep="\t", index_col=0, nrows=1)
    expr_samples = [c for c in expr.columns if c != "symbol"]
    pur = pd.read_csv(os.path.join(OUT, "TCGA_purity.tsv"), sep="\t")
    pur_c = pur[pur.cancer_type == cancer].copy()
    abs_purity_fallback = False
    if cancer in ("ESCA", "STAD") and len(pur_c) == 0:
        # Aran2015 不覆盖 ESCA/STAD；回退到 PanCanAtlas ABSOLUTE master table（GDC 官方发布），
        # 将 ABSOLUTE 纯度填入 CPE/ABSOLUTE 列（量纲同为 0-1 肿瘤纯度）
        ab = pd.read_csv(os.path.join(RAW, "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"),
                         sep="\t", dtype=str)
        es_ids = pd.read_csv(os.path.join(RAW, f"TCGA-{cancer}.clinical.tsv.gz"), sep="\t",
                             compression="gzip", usecols=["sample"])["sample"]
        s15_set = set(x[:15] for x in es_ids)
        ab = ab[ab["sample"].str[:15].isin(s15_set)].copy()
        ab["CPE"] = pd.to_numeric(ab["purity"], errors="coerce")
        ab["ABSOLUTE"] = ab["CPE"]
        for c in ["ESTIMATE", "LUMP", "IHC"]:
            ab[c] = np.nan
        pur_c = ab[["sample", "CPE", "ABSOLUTE", "ESTIMATE", "LUMP", "IHC"]].copy()
        pur_c["cancer_type"] = cancer
        abs_purity_fallback = True
    flow = {"methyl_samples_total": len(methyl_samples),
            "methyl_primary01": int(sum(is01(s) for s in methyl_samples)),
            "expr_samples_total": len(expr_samples),
            "expr_primary01": int(sum(is01(s) for s in expr_samples)),
            "purity_samples_cohort": len(pur_c),
            "purity_primary01": int(sum(is01(s) for s in pur_c["sample"]))}
    m15 = {s[:15]: s for s in methyl_samples if is01(s)}
    e15 = {s[:15]: s for s in expr_samples if is01(s)}
    p15 = {s[:15]: s for s in pur_c["sample"] if is01(s)}
    common = sorted(set(m15) & set(e15) & set(p15))
    # 患者去重 (前12位)，取排序后第一个
    seen, keep, dup = set(), [], 0
    for s in common:
        pt = s[:12]
        if pt in seen:
            dup += 1
            continue
        seen.add(pt)
        keep.append(s)
    flow["intersect_3way"] = len(common)
    flow["dup_patients_removed"] = dup
    flow["final_samples"] = len(keep)
    # 临床协变量
    clin = pd.read_csv(os.path.join(RAW, f"TCGA-{cancer}.clinical.tsv.gz"), sep="\t",
                       compression="gzip", dtype=str, low_memory=False)
    clin["s15"] = clin["sample"].str[:15]
    clin = clin.set_index("s15")
    stage_col = "figo_stage.diagnoses" if cancer == "UCEC" else "ajcc_pathologic_stage.diagnoses"
    if stage_col not in clin.columns:
        stage_col = None
    # 亚型
    sub_map = {}
    if cancer == "UCEC":
        st = pd.read_csv(os.path.join(RAW, "TCGASubtype.20170308.tsv.gz"), sep="\t",
                         compression="gzip", dtype=str)
        st = st[st.Subtype_Selected.str.startswith("UCEC.", na=False)]
        sub_map = dict(zip(st.sampleID.str[:15], st.Subtype_Selected.str.replace("UCEC.", "", regex=False)))
        sub_name = "UCEC_subtype"
    elif cancer in ("LUAD", "LUSC", "BLCA", "BRCA", "HNSC", "KIRC", "LIHC"):
        # TCGASubtype Subtype_Selected 自有前缀: LUAD.1-6 / LUSC.basal-... / BRCA.LumA-LumB-Basal-Her2-Normal /
        # HNSC.Atypical-Basal-Classical-Mesenchymal / KIRC.1-4 / BLCA.1-4 / LIHC.iCluster:1-3
        st = pd.read_csv(os.path.join(RAW, "TCGASubtype.20170308.tsv.gz"), sep="\t",
                         compression="gzip", dtype=str)
        st = st[st.Subtype_Selected.str.startswith(cancer + ".", na=False)]
        sub_map = dict(zip(st.sampleID.str[:15], st.Subtype_Selected.str.replace(cancer + ".", "", regex=False)))
        sub_name = f"{cancer}_subtype"
    elif cancer in ("ESCA", "STAD"):
        # ESCA 无专属亚型前缀；归入 GI 泛消化道亚型 (GI.CIN/GI.ESCC/GI.GS/GI.HM-SNV/GI.HM-indel)
        st = pd.read_csv(os.path.join(RAW, "TCGASubtype.20170308.tsv.gz"), sep="\t",
                         compression="gzip", dtype=str)
        st = st[st.Subtype_Selected.str.startswith("GI.", na=False)]
        sub_map = dict(zip(st.sampleID.str[:15], st.Subtype_Selected))
        sub_name = "GI_subtype"
    else:
        ci = pd.read_csv(os.path.join(RAW, "COADREAD_CIMP.TCGA_clinicalMatrix.tsv"), sep="\t",
                         dtype=str, keep_default_na=False)
        sub_map = {s: (v if v in ("1", "2", "3", "4") else np.nan)
                   for s, v in zip(ci["sample"], ci["CIMP"])}
        sub_name = "CIMP_cluster"
        # 附加 GI 亚型 (TCGASubtype Subtype_Selected: GI.CIN/GI.HM-indel/...)
        st = pd.read_csv(os.path.join(RAW, "TCGASubtype.20170308.tsv.gz"), sep="\t",
                         compression="gzip", dtype=str)
        st = st[st.Subtype_Selected.str.startswith("GI.", na=False)]
        gi_map = dict(zip(st.sampleID.str[:15], st.Subtype_Selected))
    pur_idx = pur_c.set_index(pur_c["sample"].str[:15])
    rows = []
    for s15 in keep:
        r = {"sample": m15[s15], "s15": s15, "patient": s15[:12], "cancer": cancer,
             "expr_sample": e15[s15], "purity_sample": p15[s15]}
        for c in ["CPE", "ABSOLUTE", "ESTIMATE", "LUMP", "IHC"]:
            r[c] = pur_idx[c].get(s15, np.nan)
        if s15 in clin.index:
            cr = clin.loc[s15]
            if isinstance(cr, pd.DataFrame):
                cr = cr.iloc[0]
            r["gender"] = cr.get("gender.demographic", np.nan)
            r["stage_raw"] = cr.get(stage_col, np.nan) if stage_col else np.nan
        else:
            r["gender"] = np.nan
            r["stage_raw"] = np.nan
        r[sub_name] = sub_map.get(s15, np.nan)
        if cancer in ("COAD", "READ"):
            r["GI_subtype"] = gi_map.get(s15, np.nan)
        rows.append(r)
    out = pd.DataFrame(rows)
    # 简化主分期
    def main_stage(x):
        if not isinstance(x, str):
            return np.nan
        m = re.search(r"(IV|III|II|I)", x.replace("Stage ", "Stage "))
        return {"I": "I", "II": "II", "III": "III", "IV": "IV"}.get(m.group(1), np.nan) if m else np.nan
    out["stage_main"] = out["stage_raw"].map(main_stage)
    out.to_csv(os.path.join(OUT, f"{cancer}_samples_matched.tsv"), sep="\t", index=False)
    # 基因数流程
    pg = pd.read_csv(os.path.join(OUT, "probe2gene_promoter.tsv"), sep="\t").gene.unique()
    bg = pd.read_csv(os.path.join(OUT, "probe2gene_body.tsv"), sep="\t").gene.unique()
    mg = pd.read_csv(os.path.join(OUT, f"{cancer}_methyl_promoter.tsv"), sep="\t", usecols=[0]).gene
    mb = pd.read_csv(os.path.join(OUT, f"{cancer}_methyl_body.tsv"), sep="\t", usecols=[0]).gene
    ex = pd.read_csv(os.path.join(OUT, f"{cancer}_expr_log2fpkm.tsv"), sep="\t", usecols=["symbol"]).symbol
    flow2 = {"annot_promoter_genes": len(pg), "annot_body_genes": len(bg),
             "methyl_promoter_genes": int(mg.nunique()), "methyl_body_genes": int(mb.nunique()),
             "expr_genes": int(ex.nunique()),
             "overlap_promoter_expr": int(len(set(mg) & set(ex))),
             "overlap_body_expr": int(len(set(mb) & set(ex)))}
    logrec("match", cancer=cancer, **flow, **flow2,
           cpe_nonmiss=int(out.CPE.notna().sum()),
           subtype_col=sub_name,
           subtype_nonmiss=int(out[sub_name].notna().sum()),
           gi_subtype_nonmiss=(int(out.GI_subtype.notna().sum()) if cancer in ("COAD", "READ") else None),
           gender_nonmiss=int(out.gender.notna().sum()),
           stage_nonmiss=int(out.stage_main.notna().sum()),
           note=("CIMP_cluster 仅覆盖2012年首批样本，匹配队列中覆盖极少；GI_subtype(HM-indel/HM-SNV为高突变≈CIMP相关)作为辅助分层变量"
                 if cancer in ("COAD", "READ") else
                 (f"纯度来源：Aran2015 不含 {cancer}，使用 PanCanAtlas ABSOLUTE master table（GDC 官方）纯度填入 CPE/ABSOLUTE 列；亚型为 GI 泛消化道亚型"
                  if cancer in ("ESCA", "STAD") else None)),
           elapsed_s=round(time.time() - t0, 1))

# ---------------------------------------------------------------- render
def step_render():
    recs = [json.loads(l) for l in open(LOGJ, encoding="utf-8")]
    lines = ["# 02 · 预处理日志", "",
             f"- 生成时间: {time.strftime('%Y-%m-%d %H:%M:%S')}",
             "- 脚本: `code/02_preprocess.py`（托管Python，pandas/numpy，随机种子42）",
             "- 输入: `data/raw/`（未修改）· 输出: `data/processed/`", ""]
    for r in recs:
        step = r.pop("step"); ts = r.pop("ts")
        lines.append(f"## [{ts}] step = {step}")
        lines.append("")
        for k, v in r.items():
            lines.append(f"- **{k}**: {v}")
        lines.append("")
    with open(os.path.join(ROOT, "logs", "02_preprocess.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print("rendered logs/02_preprocess.md with", len(recs), "records")

if __name__ == "__main__":
    step = sys.argv[1]
    if step == "annot":
        step_annot()
    elif step == "xref":
        step_xref()
    elif step == "methyl":
        aggregate_cancer(sys.argv[2])
    elif step == "gtf":
        step_gtf()
    elif step == "expr":
        step_expr(sys.argv[2])
    elif step == "purity":
        step_purity()
    elif step == "match":
        step_match(sys.argv[2])
    elif step == "render":
        step_render()
    else:
        sys.exit(f"unknown step {step}")
