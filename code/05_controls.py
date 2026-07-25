#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
05_controls.py — 排雷对照与分层分析 (分析计划 §4.3/§4.4)
1 Body甲基化阴性对照   2 技术协变量1:1匹配   3 纯度分层
4 m6A区域分层          5 reader表达分层      6 CIMP/亚型分层(降级)
7 汇总森林图 controls_forest_summary.png
随机种子42。输出 results/tables/controls_*.tsv, results/figures/, logs/05_log.jsonl
"""
import os, json, time, sys, gzip, re
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats_utils import mannwhitney_p, ols_hc3
from analysis_utils import (ROOT, PROC, TAB, load_m6a, compare_groups, paired_compare,
                            bh_fdr, perm_p, cohens_d, boot_d_ci, CancerData)

np.random.seed(42)
FIG = os.path.join(ROOT, "results", "figures")
LOGJ = os.path.join(ROOT, "logs", "05_log.jsonl")
os.makedirs(FIG, exist_ok=True)
FOREST = []   # 汇总森林图数据

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOGJ, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

def forest_add(analysis, cancer, metric, stats, note=""):
    FOREST.append({"analysis": analysis, "cancer": cancer, "metric": metric,
                   "cohens_d": stats.get("cohens_d", np.nan),
                   "d_ci_lo": stats.get("d_ci_lo", np.nan), "d_ci_hi": stats.get("d_ci_hi", np.nan),
                   "note": note})

# ---------------- 基因技术协变量 (GTF) ----------------
def gene_covariates():
    cache = os.path.join(PROC, "gencode_v22_gene_covariates.tsv")
    if os.path.exists(cache):
        return pd.read_csv(cache, sep="\t")
    t0 = time.time()
    tx_exon_len, tx_exon_n, tx_gene = {}, {}, {}
    gene_span = {}
    pat = lambda k, s: (re.search(k + r' "([^"]+)"', s).group(1) if re.search(k + r' "([^"]+)"', s) else None)
    with gzip.open(os.path.join(ROOT, "data", "raw", "gencode.v22.annotation.gtf.gz"), "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9:
                continue
            feat = p[2]
            if feat == "exon":
                tid = pat("transcript_id", p[8])
                if tid is None:
                    continue
                L = int(p[4]) - int(p[3]) + 1
                tx_exon_len[tid] = tx_exon_len.get(tid, 0) + L
                tx_exon_n[tid] = tx_exon_n.get(tid, 0) + 1
            elif feat == "transcript":
                tid = pat("transcript_id", p[8]); gid = pat("gene_id", p[8])
                if tid and gid:
                    tx_gene[tid] = gid.split(".")[0]
            elif feat == "gene":
                gid = pat("gene_id", p[8]).split(".")[0]
                gene_span[gid] = int(p[4]) - int(p[3]) + 1
    rows = {}
    for tid, gid in tx_gene.items():
        if tid not in tx_exon_len:
            continue
        L, n = tx_exon_len[tid], tx_exon_n[tid]
        if gid not in rows or L > rows[gid][1]:
            rows[gid] = (n, L)
    gdf = pd.DataFrame([(g, v[1], v[0], gene_span.get(g, np.nan)) for g, v in rows.items()],
                       columns=["ensembl", "max_tx_len", "n_exon_longest", "gene_span"])
    sym = pd.read_csv(os.path.join(PROC, "gencode_v22_genes.tsv"), sep="\t", usecols=["ensembl", "symbol"])
    gdf = gdf.merge(sym, on="ensembl", how="left")
    gdf.to_csv(cache, sep="\t", index=False)
    logrec(step="gene_covariates", genes=len(gdf), gc_content="未纳入（GTF无序列，无法计算GC含量）",
           elapsed_s=round(time.time() - t0, 1))
    return gdf

# ---------------- 主流程 ----------------
def main():
    t_all = time.time()
    cancers = sys.argv[1:] if len(sys.argv) > 1 else ["COAD", "READ", "UCEC"]
    append_mode = cancers != ["COAD", "READ", "UCEC"]
    m6a_df, m6a_rows = load_m6a()
    gcov = gene_covariates()
    len_map = (gcov.assign(sym=gcov.symbol.str.upper())
                   .groupby("sym")[["max_tx_len", "n_exon_longest"]].max())

    R_body, R_match, R_purity, R_region, R_reader, R_subtype = [], [], [], [], [], []

    for cancer in cancers:
        t0 = time.time()
        cd = CancerData(cancer)
        gm = pd.read_csv(os.path.join(TAB, f"{cancer}_gene_model.tsv"), sep="\t")
        gm["gene_upper"] = gm.gene.str.upper()
        idx = gm.gene_upper.map(m6a_rows)
        gm = gm.loc[idx.notna()].copy()
        m6sub = m6a_df.iloc[idx[idx.notna()].astype(int).to_numpy()].reset_index(drop=True)
        lab_strict = (m6sub.m6a_strict.to_numpy() == 1)
        gm = gm.reset_index(drop=True)
        prom_hi = gm.promoter_methyl_mean.to_numpy() >= np.median(gm.promoter_methyl_mean)

        # ============ 1. Body 阴性对照 ============
        bm = gm.body_methyl_mean.to_numpy()
        ok = ~np.isnan(bm)
        body_hi = np.zeros(len(gm), bool)
        body_hi[ok] = bm[ok] >= np.nanmedian(bm)
        for metric, col in (("A", "median_residual"), ("C", "mean_expr_adj")):
            v = gm[col].to_numpy()
            sel = ok & body_hi
            st = compare_groups(v[sel], lab_strict[sel])
            st.update({"cancer": cancer, "model": "promoter_model_body_grouping", "metric": metric,
                       "n_body_genes": int(ok.sum()), "grouping": "body_methyl_mean>=median"})
            R_body.append(st)
            forest_add("Body分组(阴性对照)", cancer, metric, st)
            # 交互 m6A × body_high
            sub = pd.DataFrame({"y": v[ok], "m6a": lab_strict[ok].astype(float),
                                "hi": body_hi[ok].astype(float)})
            sub["inter"] = sub.m6a * sub.hi
            X = np.column_stack([np.ones(len(sub)), sub.m6a, sub.hi, sub.inter])
            b_, se_, p_ = ols_hc3(sub.y.to_numpy(), X)
            R_body.append({"cancer": cancer, "model": "interaction_m6A_x_bodyHigh", "metric": metric,
                           "beta_interaction": b_[3], "se_interaction": se_[3], "p_interaction": p_[3]})
        # 补充: 完全用Body建模
        bm_model, info = cd.residual_model(methyl="body")
        bm_model["gene_upper"] = bm_model.gene.str.upper()
        i2 = bm_model.gene_upper.map(m6a_rows)
        bm_model = bm_model.loc[i2.notna()].reset_index(drop=True)
        l2 = (m6a_df.iloc[i2[i2.notna()].astype(int).to_numpy()].m6a_strict.to_numpy() == 1)
        bhi2 = bm_model.methyl_mean.to_numpy() >= np.median(bm_model.methyl_mean)
        for metric, col in (("A", "median_residual"), ("C", "mean_expr_adj")):
            st = compare_groups(bm_model[col].to_numpy()[bhi2], l2[bhi2])
            st.update({"cancer": cancer, "model": "full_body_model", "metric": metric,
                       "n_samples": info["n_samples_used"], "n_genes": info["n_genes"]})
            R_body.append(st)
            forest_add("Body全模型(阴性对照)", cancer, metric, st)
        logrec(step="ctrl_body", cancer=cancer, note="启动子模型残差+Body分组: 主对照; full_body_model: 补充",
               elapsed_s=round(time.time() - t0, 1))

        # ============ 2. 倾向性匹配 ============
        qh = gm.loc[prom_hi].copy()
        qh_lab = lab_strict[prom_hi]
        cov = len_map.reindex(qh.gene_upper)
        qh["z_len"] = np.log10(cov.max_tx_len.to_numpy(dtype=float))
        qh["z_ex"] = cov.n_exon_longest.to_numpy(dtype=float)
        okc = ~np.isnan(qh.z_len) & ~np.isnan(qh.z_ex)
        qh = qh.loc[okc].reset_index(drop=True)
        qh_lab = qh_lab[okc.to_numpy()]
        for c in ("z_len", "z_ex"):
            qh[c] = (qh[c] - qh[c].mean()) / qh[c].std(ddof=1)
        pos_idx = np.where(qh_lab)[0]
        neg_idx = np.where(~qh_lab)[0]
        Zp = qh.loc[pos_idx, ["z_len", "z_ex"]].to_numpy()
        Zn = qh.loc[neg_idx, ["z_len", "z_ex"]].to_numpy()
        # 每个m6A+ 的可行匹配数 (卡钳0.2 SD每维)
        elig = []
        for i in range(len(pos_idx)):
            d = np.abs(Zn - Zp[i]).max(axis=1)
            elig.append(np.where(d <= 0.2)[0])
        order = np.argsort([len(e) for e in elig])
        used = np.zeros(len(neg_idx), bool)
        pairs = []
        for i in order:
            cand = [j for j in elig[i] if not used[j]]
            if not cand:
                continue
            j = min(cand, key=lambda jj: np.sum((Zn[jj] - Zp[i]) ** 2))
            used[j] = True
            pairs.append((pos_idx[i], neg_idx[j]))
        match_rate = len(pairs) / len(pos_idx)
        # 均衡 SMD
        def smd(a, b):
            sp = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
            return (a.mean() - b.mean()) / sp if sp > 0 else np.nan
        bal = {"smd_len_pre": smd(qh.z_len[qh_lab], qh.z_len[~qh_lab]),
               "smd_exon_pre": smd(qh.z_ex[qh_lab], qh.z_ex[~qh_lab])}
        pi = np.array([p[0] for p in pairs]); ni = np.array([p[1] for p in pairs])
        bal["smd_len_post"] = smd(qh.z_len.to_numpy()[pi], qh.z_len.to_numpy()[ni])
        bal["smd_exon_post"] = smd(qh.z_ex.to_numpy()[pi], qh.z_ex.to_numpy()[ni])
        for metric, col in (("A", "median_residual"), ("C", "mean_expr_adj")):
            diffs = qh[col].to_numpy()[pi] - qh[col].to_numpy()[ni]
            st = paired_compare(diffs)
            st.update({"cancer": cancer, "metric": metric, "n_m6a_pos_quadrant": len(pos_idx),
                       "n_pairs": len(pairs), "match_rate": round(match_rate, 4), **bal})
            R_match.append(st)
            forest_add("匹配后(1:1)", cancer, metric,
                       {"cohens_d": st["cohens_dz"], "d_ci_lo": st["dz_ci_lo"], "d_ci_hi": st["dz_ci_hi"]},
                       note="paired dz")
        logrec(step="ctrl_match", cancer=cancer, match_rate=round(match_rate, 4), n_pairs=len(pairs),
               **{k: round(float(v), 4) for k, v in bal.items()})

        # ============ 3. 纯度分层 ============
        cpe = cd.matched["CPE"]
        med = cpe.median()
        for sname, mask in (("purity_high", cpe >= med), ("purity_low", cpe < med)):
            model, info = cd.residual_model(sample_mask=mask.to_numpy())
            model["gene_upper"] = model.gene.str.upper()
            i3 = model.gene_upper.map(m6a_rows)
            model = model.loc[i3.notna()].reset_index(drop=True)
            l3 = (m6a_df.iloc[i3[i3.notna()].astype(int).to_numpy()].m6a_strict.to_numpy() == 1)
            # 分组: 与主分析一致的全队列启动子中位数
            pm = model.gene_upper.map(gm.set_index("gene_upper").promoter_methyl_mean)
            ok3 = ~pm.isna()
            hi3 = pm.to_numpy() >= np.median(gm.promoter_methyl_mean)
            st = compare_groups(model.median_residual.to_numpy()[ok3 & hi3], l3[ok3 & hi3])
            st.update({"cancer": cancer, "stratum": sname, "metric": "A",
                       "n_samples": info["n_samples_used"], "n_genes": info["n_genes"]})
            R_purity.append(st)
            forest_add(f"纯度分层-{sname}", cancer, "A", st)
        logrec(step="ctrl_purity", cancer=cancer, cpe_median=round(float(med), 4))

        # ============ 4. m6A区域分层 ============
        regs = m6sub.sb_regions.fillna("").to_numpy()
        def region_cat(s):
            parts = set(x for x in str(s).split(";") if x)
            if not parts:
                return "none"
            if len(parts) > 1:
                return "multi-region"
            return {"3'UTR": "only-3'UTR", "CDS": "only-CDS", "5'UTR": "only-5'UTR"}.get(parts.pop(), "other")
        rcat = np.array([region_cat(s) for s in regs])
        vA, vC = gm.median_residual.to_numpy(), gm.mean_expr_adj.to_numpy()
        for grp in ("only-3'UTR", "only-CDS", "only-5'UTR", "multi-region"):
            sel_pos = prom_hi & lab_strict & (rcat == grp)
            sel_neg = prom_hi & ~lab_strict
            for metric, v in (("A", vA), ("C", vC)):
                vv = np.concatenate([v[sel_pos], v[sel_neg]])
                ll = np.concatenate([np.ones(sel_pos.sum(), bool), np.zeros(sel_neg.sum(), bool)])
                st = compare_groups(vv, ll)
                st.update({"cancer": cancer, "region_group": grp, "metric": metric})
                R_region.append(st)
                if metric == "A":
                    forest_add(f"区域-{grp}", cancer, "A", st)
        logrec(step="ctrl_region", cancer=cancer)

        # ============ 5. reader 分层 ============
        ig, ig_av = cd.reader_expr(["IGF2BP1", "IGF2BP2", "IGF2BP3"])
        yt, yt_av = cd.reader_expr(["YTHDF1", "YTHDF2", "YTHDF3", "YTHDC1"])
        logrec(step="reader_level", cancer=cancer,
               igf2bp_genes=ig_av, igf2bp_cohort_mean=round(float(ig.mean()), 3) if ig is not None else None,
               yth_genes=yt_av, yth_cohort_mean=round(float(yt.mean()), 3) if yt is not None else None)
        expr_samp = cd.matched["expr_sample"]
        resid_by_stratum = {}
        for rname, rseries in (("IGF2BP", ig), ("YTHDF", yt)):
            if rseries is None:
                continue
            med_r = rseries.median()
            grp = (expr_samp.map(rseries) >= med_r).to_numpy()
            for sname, mask in (("high", grp), ("low", ~grp)):
                model, info = cd.residual_model(sample_mask=mask)
                model["gene_upper"] = model.gene.str.upper()
                i5 = model.gene_upper.map(m6a_rows)
                model = model.loc[i5.notna()].reset_index(drop=True)
                l5 = (m6a_df.iloc[i5[i5.notna()].astype(int).to_numpy()].m6a_strict.to_numpy() == 1)
                pm = model.gene_upper.map(gm.set_index("gene_upper").promoter_methyl_mean)
                ok5 = ~pm.isna()
                hi5 = pm.to_numpy() >= np.median(gm.promoter_methyl_mean)
                st = compare_groups(model.median_residual.to_numpy()[ok5 & hi5], l5[ok5 & hi5])
                st.update({"cancer": cancer, "reader_set": rname, "stratum": sname, "metric": "A",
                           "n_samples": info["n_samples_used"], "n_genes": info["n_genes"]})
                R_reader.append(st)
                if rname == "IGF2BP":
                    forest_add(f"IGF2BP-{sname}", cancer, "A", st)
                resid_by_stratum[(rname, sname)] = model.set_index("gene_upper").median_residual
            # delta 检验: 每基因 high-low 残差中位数差, 按m6A比较
            if (rname, "high") in resid_by_stratum and (rname, "low") in resid_by_stratum:
                dh = resid_by_stratum[(rname, "high")]
                dl = resid_by_stratum[(rname, "low")]
                common = dh.index.intersection(dl.index)
                delta = (dh[common] - dl[common])
                lab_d = pd.Series(common).map(lambda g: (m6a_df.m6a_strict.iloc[m6a_rows[g]] == 1)
                                              if g in m6a_rows else np.nan).to_numpy()
                pm_d = pd.Series(common).map(gm.set_index("gene_upper").promoter_methyl_mean).to_numpy()
                okd = (~pd.isna(lab_d)) & (~np.isnan(pm_d)) & (pm_d >= np.median(gm.promoter_methyl_mean))
                st = compare_groups(delta.to_numpy()[okd], lab_d[okd])
                st.update({"cancer": cancer, "reader_set": rname, "stratum": "delta_high_minus_low",
                           "metric": "A_delta"})
                R_reader.append(st)
        logrec(step="ctrl_reader", cancer=cancer)

        # ============ 6. 亚型分层 (降级) ============
        min_n = 40 if cancer in ("COAD", "READ", "UCEC") else 30
        if cancer in ("COAD", "READ"):
            gis = cd.matched["GI_subtype"]
            hyper = gis.isin(["GI.HM-indel", "GI.HM-SNV"]).to_numpy()
            groups = [("GI_hypermutated(HM-indel/HM-SNV)", hyper), ("GI_other(CIN/GS)", ~hyper & gis.notna().to_numpy())]
            note = "CIMP标注覆盖率极低(见02日志)，改用GI_subtype高突变亚型分层（HM-indel/HM-SNV≈CIMP相关高甲基化组）"
        elif cancer == "UCEC":
            us = cd.matched["UCEC_subtype"]
            groups = [(f"UCEC.{s}", (us == s).to_numpy()) for s in ("POLE", "MSI", "CN_LOW", "CN_HIGH")]
            note = "UCEC按四分子亚型分层; POLE/MSI为高突变组"
        elif cancer in ("LUAD", "LUSC"):
            sub = cd.matched[f"{cancer}_subtype"]
            fmt = lambda s: str(int(s)) if isinstance(s, float) and s == int(s) else str(s)
            groups = [(f"{cancer}.{fmt(s)}", (sub == s).to_numpy()) for s in sorted(sub.dropna().unique())]
            note = f"{cancer}按TCGASubtype分子亚型分层; n<{min_n}组跳过并记录"
        else:  # ESCA
            gis = cd.matched["GI_subtype"]
            groups = [("GI.CIN", (gis == "GI.CIN").to_numpy()),
                      ("GI.ESCC", (gis == "GI.ESCC").to_numpy()),
                      ("GI_other(GS/HM-SNV/HM-indel)", (gis.notna() & ~gis.isin(["GI.CIN", "GI.ESCC"])).to_numpy())]
            note = f"ESCA按GI亚型分层(CIN/ESCC为主, 小组合并GI_other); n<{min_n}组跳过并记录"
        for gname, mask in groups:
            if mask.sum() < min_n:
                R_subtype.append({"cancer": cancer, "subtype": gname, "skipped": f"n={mask.sum()}<{min_n}"})
                continue
            model, info = cd.residual_model(sample_mask=mask)
            model["gene_upper"] = model.gene.str.upper()
            i6 = model.gene_upper.map(m6a_rows)
            model = model.loc[i6.notna()].reset_index(drop=True)
            l6 = (m6a_df.iloc[i6[i6.notna()].astype(int).to_numpy()].m6a_strict.to_numpy() == 1)
            pm = model.gene_upper.map(gm.set_index("gene_upper").promoter_methyl_mean)
            ok6 = ~pm.isna()
            hi6 = pm.to_numpy() >= np.median(gm.promoter_methyl_mean)
            st = compare_groups(model.median_residual.to_numpy()[ok6 & hi6], l6[ok6 & hi6])
            st.update({"cancer": cancer, "subtype": gname, "metric": "A",
                       "n_samples": info["n_samples_used"], "n_genes": info["n_genes"]})
            R_subtype.append(st)
            if cancer in ("LUAD", "LUSC", "ESCA"):
                flabel = f"亚型-{gname.split('(')[0]}"
            else:
                flabel = f"亚型-{gname.split('(')[0].split('.')[-1]}"
            forest_add(flabel, cancer, "A", st)
        logrec(step="ctrl_subtype", cancer=cancer, limitation=note)
        logrec(step="cancer_done", cancer=cancer, elapsed_s=round(time.time() - t0, 1))

    # ---------------- 写表 + FDR ----------------
    def write(rows, name, pcol="perm_p"):
        df = pd.DataFrame(rows)
        if pcol in df.columns and df[pcol].notna().any():
            df["fdr_within_table"] = bh_fdr(df[pcol].to_numpy())
        path = os.path.join(TAB, name)
        if append_mode and os.path.exists(path) and "cancer" in df.columns:
            old = pd.read_csv(path, sep="\t")
            old = old[~old.cancer.isin(cancers)]
            df = pd.concat([old, df], ignore_index=True)
        df.to_csv(path, sep="\t", index=False)
        return df
    write(R_body, "controls_body_methyl.tsv")
    write(R_match, "controls_matching.tsv", pcol="signflip_perm_p")
    write(R_purity, "controls_purity_strata.tsv")
    write(R_region, "controls_region_strata.tsv", pcol="wilcoxon_p")
    write(R_reader, "controls_reader_strata.tsv")
    write(R_subtype, "controls_subtype_strata.tsv")

    # ---------------- 7. 森林图 ----------------
    make_forest(append_mode=append_mode, cancers=cancers)
    logrec(step="all_done", cancers=cancers, append_mode=append_mode,
           elapsed_s=round(time.time() - t_all, 1))

def make_forest(append_mode=False, cancers=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pathlib import Path
    sys.path.insert(0, str(Path(sys.executable).parent.parent.parent))
    try:
        from daimon_runtime import setup_plot
        setup_plot()
    except Exception:
        pass
    f_new = pd.DataFrame(FOREST).dropna(subset=["cohens_d"])
    # 主分析(04)参考行（全部癌种，来自 main_tests.tsv）
    mt = pd.read_csv(os.path.join(TAB, "main_tests.tsv"), sep="\t")
    prim = mt[(mt.threshold == "median") & (mt.m6a_def == "strict") & (mt.metric.isin(["A", "C"]))]
    main_rows = pd.DataFrame([{"analysis": "主分析(启动子)", "cancer": r.cancer, "metric": r.metric,
                               "cohens_d": r.cohens_d, "d_ci_lo": r.d_ci_lo, "d_ci_hi": r.d_ci_hi}
                              for _, r in prim.iterrows()])
    forest_path = os.path.join(TAB, "controls_forest_data.tsv")
    if append_mode and os.path.exists(forest_path):
        f_old = pd.read_csv(forest_path, sep="\t")
        f_old = f_old[(~f_old.cancer.isin(cancers)) & (f_old.analysis != "主分析(启动子)")]
        f = pd.concat([f_old, f_new, main_rows], ignore_index=True)
    else:
        f = pd.concat([f_new, main_rows], ignore_index=True)
    f.to_csv(forest_path, sep="\t", index=False)
    order = ["主分析(启动子)", "Body分组(阴性对照)", "Body全模型(阴性对照)", "匹配后(1:1)",
             "纯度分层-purity_high", "纯度分层-purity_low", "IGF2BP-high", "IGF2BP-low",
             "区域-only-3'UTR", "区域-only-CDS", "区域-only-5'UTR", "区域-multi-region",
             "亚型-LUAD", "亚型-LUSC", "亚型-GI", "亚型-POLE", "亚型-MSI", "亚型-CN_LOW", "亚型-CN_HIGH"]
    f["ord"] = f.analysis.map(lambda a: next((i for i, o in enumerate(order) if a.startswith(o.rstrip("("))), 99))
    cancers_all = ["COAD", "READ", "UCEC", "LUAD", "LUSC", "ESCA"]
    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    for ax, cancer in zip(axes.ravel(), cancers_all):
        sub = f[f.cancer == cancer].sort_values("ord", ascending=False).reset_index(drop=True)
        y = np.arange(len(sub))
        for i, r in sub.iterrows():
            col = {"A": "#d62728", "C": "#1f77b4"}.get(r.metric, "#555555")
            ax.plot([r.d_ci_lo, r.d_ci_hi], [i, i], color=col, lw=1.5)
            ax.plot(r.cohens_d, i, "o", color=col, ms=5)
        ax.axvline(0, ls="--", c="k", lw=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels([f"{r.analysis} [{r.metric}]" for _, r in sub.iterrows()], fontsize=7)
        ax.set_xlabel("Cohen's d (m6A+ vs m6A-)")
        ax.set_title(cancer)
    fig.suptitle("Controls summary: effect sizes across robustness analyses (metric A=residual, C=adj expr)", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(FIG, "controls_forest_summary.png"), dpi=300)
    plt.close(fig)
    logrec(step="forest", n_points=len(f), cancers=cancers_all)

if __name__ == "__main__":
    main()
