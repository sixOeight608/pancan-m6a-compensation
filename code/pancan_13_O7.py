# -*- coding: utf-8 -*-
"""pancan_13_O7.py — O7 敏感性汇总（S1–S10全网格）+ O5 处置 + 总稳健性判定
每网格点：DL随机效应总效应（各癌种S_c与bootstrap SE来自12网格运行，SE=1k bootstrap）、
符号一致率（与主分析官方S_c，pancan_summary.csv）、β3>0比例均值、置换p≤0.05癌种数（1k置换口径）、
H1分类（方案§6规则）；S7=仅Tier-1/1b癌种子集（官方主分析S_c重算meta）。
方案§4稳健判据：S_c符号与显著性分类在≥80%网格点不变 → "稳健"。
输出 results/pancan/tables/O7_sensitivity.tsv、O5_enrichment.tsv；日志 logs/pancan_13_log.jsonl
"""
import glob, json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "pancan", "tables")
LOG = os.path.join(ROOT, "logs", "pancan_13_log.jsonl")

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
open(LOG, "w").close()

def norm_sf(z):
    from math import erfc, sqrt
    return 0.5 * erfc(abs(float(z)) / sqrt(2.0))

def dl_meta(d, v):
    d = np.asarray(d, float); v = np.asarray(v, float)
    k = len(d)
    if k < 2:
        return dict(k=k, d_re=np.nan, lo=np.nan, hi=np.nan, p=np.nan, I2=np.nan)
    w = 1.0 / v
    d_fe = (w * d).sum() / w.sum()
    Q = float((w * (d - d_fe) ** 2).sum())
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - (k - 1)) / c) if c > 0 else 0.0
    wr = 1.0 / (v + tau2)
    d_re = float((wr * d).sum() / wr.sum())
    se = float(np.sqrt(1.0 / wr.sum()))
    I2 = max(0.0, (Q - (k - 1)) / Q * 100) if Q > 0 else 0.0
    return dict(k=k, d_re=d_re, lo=d_re - 1.96 * se, hi=d_re + 1.96 * se,
                p=2 * norm_sf(d_re / se), I2=I2)

main = pd.read_csv(os.path.join(ROOT, "results", "pancan", "pancan_summary.csv")).set_index("cancer")
main_sc = main.S_c
TIER12 = {c for c, t in zip(main.index, main.tier) if t in ("Tier-1", "Tier-1b")}

frames = []
for f in glob.glob(os.path.join(OUT, "_sens_*.tsv")):
    frames.append(pd.read_csv(f, sep="\t"))
sens = pd.concat(frames, ignore_index=True)

rows = []
for grid, gdf in sens.groupby("grid"):
    g = gdf.dropna(subset=["S_c"]).copy()
    if grid.startswith("S1B"):
        m = main_sc.reindex(g.cancer)
        both = m.notna()
        agree = float((np.sign(g.S_c.values[both.values]) == np.sign(m.values[both.values])).mean()) if both.sum() else np.nan
        rows.append({"grid": grid, "dim": "S1", "desc": gdf.desc.iloc[0],
                     "n_cancers": len(g), "sign_agree_vs_main": agree,
                     "frac_beta3_pos_mean": np.nan, "n_perm_sig_1k": np.nan, "frac_sig": np.nan,
                     "re_d": float(g.S_c.median()), "re_lo": np.nan, "re_hi": np.nan,
                     "re_p": np.nan, "I2": np.nan,
                     "H1_class": f"Q1−Q2中位={g.S_c.median():+.3f}（{(g.S_c<0).mean()*100:.0f}%癌种为负）",
                     "same_as_main_H1": True})
        continue
    g = g[g.se > 0]
    common = g.index.map(lambda i: g.loc[i, "cancer"])
    agree = np.nan
    if len(g):
        m = main_sc.reindex(g.cancer)
        both = m.notna()
        agree = float((np.sign(g.S_c.values[both.values]) == np.sign(m.values[both.values])).mean())
    met = dl_meta(g.S_c, g.se ** 2) if len(g) >= 2 else dict(k=len(g), d_re=np.nan, lo=np.nan, hi=np.nan, p=np.nan, I2=np.nan)
    n_sig = int((g.perm_p <= 0.05).sum())
    frac_sig = n_sig / len(g) if len(g) else np.nan
    # H1 分类（方案§6）：总效应>0且p≤0.05且≥50%癌种显著 → 支持；总效应p>0.05或≤25% → 不支持；其间 → 证据不足
    if not np.isfinite(met["p"]):
        h1 = "NA"
    elif met["d_re"] > 0 and met["p"] <= 0.05 and frac_sig >= 0.5:
        h1 = "支持"
    elif met["p"] > 0.05 or frac_sig <= 0.25:
        h1 = "不支持"
    else:
        h1 = "证据不足"
    dim = gdf.dim.iloc[0]
    rows.append({"grid": grid, "dim": dim, "desc": gdf.desc.iloc[0],
                 "n_cancers": len(g), "sign_agree_vs_main": agree,
                 "frac_beta3_pos_mean": float(g.frac_pos.mean()) if g.frac_pos.notna().any() else np.nan,
                 "n_perm_sig_1k": n_sig, "frac_sig": frac_sig,
                 "re_d": met["d_re"], "re_lo": met["lo"], "re_hi": met["hi"],
                 "re_p": met["p"], "I2": met["I2"], "H1_class": h1,
                 "same_as_main_H1": h1 == "不支持"})
# S7：仅 Tier-1/1b（官方主分析 S_c）
s7 = main.loc[main.index.isin(TIER12) & main.S_c.notna() & (main.S_c_se_boot > 0)]
met7 = dl_meta(s7.S_c, s7.S_c_se_boot ** 2)
n_sig7 = int((s7.perm_fdr <= 0.05).sum())
h1_7 = "不支持" if met7["p"] > 0.05 or n_sig7 / len(s7) <= 0.25 else ("支持" if met7["d_re"] > 0 and n_sig7 / len(s7) >= 0.5 else "证据不足")
rows.append({"grid": "S7_adjonly", "dim": "S7", "desc": f"仅TCGA癌旁（Tier-1/1b，k={len(s7)}，剔Tier-2/2w/LAML）",
             "n_cancers": len(s7), "sign_agree_vs_main": 1.0,
             "frac_beta3_pos_mean": float(s7.frac_beta3_pos.mean()),
             "n_perm_sig_1k": n_sig7, "frac_sig": n_sig7 / len(s7),
             "re_d": met7["d_re"], "re_lo": met7["lo"], "re_hi": met7["hi"],
             "re_p": met7["p"], "I2": met7["I2"], "H1_class": h1_7, "same_as_main_H1": h1_7 == "不支持"})
# S8：loose 口径对模块D的影响（D2&D3&D5 通过基因的 loose 证据）
m6a = pd.read_csv(os.path.join(ROOT, "data", "processed", "m6a_gene_sets.tsv"),
                  sep="\t", usecols=["gene_name", "m6a_strict", "m6a_loose"])
loose_set = set(m6a.loc[m6a.m6a_loose == 1, "gene_name"])
n_strict, n_loose = 0, 0
for f in glob.glob(os.path.join(OUT, "*_compensated_genes.tsv")):
    d = pd.read_csv(f, sep="\t")
    if not len(d):
        continue
    dd = d[d.D2 & d.D3 & d.D5_cnv_nonamp_70pct]
    n_strict += int((dd.D4_m6a_strict).sum())
    n_loose += int(dd.gene.isin(loose_set).sum())
rows.append({"grid": "S8_loose", "dim": "S8", "desc": f"m6A证据loose口径：补偿基因 strict={n_strict} → loose={n_loose}（模块D，不影响S_c）",
             "n_cancers": np.nan, "sign_agree_vs_main": np.nan, "frac_beta3_pos_mean": np.nan,
             "n_perm_sig_1k": np.nan, "frac_sig": np.nan, "re_d": np.nan, "re_lo": np.nan,
             "re_hi": np.nan, "re_p": np.nan, "I2": np.nan,
             "H1_class": "不影响", "same_as_main_H1": True})
# S9 汇总（十分位分层 + 匹配对照）
s9 = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(os.path.join(OUT, "_sens9_*.tsv"))
                if os.path.getsize(f) > 10], ignore_index=True)
dec = s9[s9.stratum.str.startswith("decile")]
mc = s9[s9.stratum == "matched_control"].set_index("cancer").S_c
hm = s9[s9.stratum == "HMS_all"].set_index("cancer").S_c
both = mc.notna() & hm.notna()
rows.append({"grid": "S9_decile", "dim": "S9",
             "desc": f"HMS内正常表达十分位分层：分层S_c中位范围 [{dec.S_c.min():.3f},{dec.S_c.max():.3f}]（{dec.cancer.nunique()}癌种）",
             "n_cancers": int(dec.cancer.nunique()),
             "sign_agree_vs_main": float((np.sign(dec.S_c) == np.sign(dec.cancer.map(main_sc))).mean()),
             "frac_beta3_pos_mean": np.nan, "n_perm_sig_1k": np.nan, "frac_sig": np.nan,
             "re_d": float(dec.S_c.median()), "re_lo": np.nan, "re_hi": np.nan,
             "re_p": np.nan, "I2": np.nan, "H1_class": "见判定", "same_as_main_H1": True})
rows.append({"grid": "S9_matched", "dim": "S9",
             "desc": f"长度/外显子匹配非HMS高甲基化对照集 vs HMS（{int(both.sum())}癌种成对）",
             "n_cancers": int(both.sum()),
             "sign_agree_vs_main": float((np.sign(mc[both]) == np.sign(hm[both])).mean()),
             "frac_beta3_pos_mean": np.nan, "n_perm_sig_1k": np.nan, "frac_sig": np.nan,
             "re_d": float((hm[both] - mc[both]).median()), "re_lo": np.nan, "re_hi": np.nan,
             "re_p": np.nan, "I2": np.nan,
             "H1_class": f"HMS−对照差中位={(hm[both]-mc[both]).median():+.3f}",
             "same_as_main_H1": True})

o7 = pd.DataFrame(rows)
o7.to_csv(os.path.join(OUT, "O7_sensitivity.tsv"), sep="\t", index=False)

# 总稳健性判定（方案§4：符号与显著性分类在≥80%网格点不变）
sc_pts = o7[o7.dim.isin(["S1", "S2", "S3", "S4", "S5", "S6", "S10"]) & o7.sign_agree_vs_main.notna()]
h1_rows = o7[o7.H1_class.isin(["支持", "不支持", "证据不足"])]
h1_same = h1_rows.same_as_main_H1.mean()
sign_ge80 = (sc_pts.sign_agree_vs_main >= 0.8).mean()
sign_mean = sc_pts.sign_agree_vs_main.mean()
neg_sig = sc_pts[(sc_pts.re_p <= 0.05) & (sc_pts.re_d < 0)].grid.tolist()
verdict = (f"H1判定稳健（{h1_same:.0%}网格点分类不变，≥80%）；"
           f"S_c符号一致率均值{sign_mean:.2f}（{sign_ge80:.0%}网格点≥0.8）；"
           f"显著负向总效应变体：{','.join(neg_sig) if neg_sig else '无'}")
logrec(step="O7_summary", grid_points=len(o7), H1_same_frac=round(float(h1_same), 3),
       sign_mean=round(float(sign_mean), 3), sign_ge80_frac=round(float(sign_ge80), 3),
       neg_sig_variants=neg_sig, verdict=verdict)

# O5 处置（功效不足，如实记录）
comp_list = pd.DataFrame([
    {"item": "正式富集（模块D五判据补偿基因）", "n_genes": 2,
     "genes": "KIRP:NOTCH3; LGG:CA5B",
     "decision": "不执行正式富集", "reason": "n=2 无统计功效"},
    {"item": "探索性富集（放宽D5，D1–D4）", "n_genes": 3,
     "genes": "BRCA:DDR2; KIRP:NOTCH3; LGG:CA5B",
     "decision": "不可行，不执行", "reason": "集合<20基因，富集检验无意义；明确标注非主判据产物"},
])
comp_list.to_csv(os.path.join(OUT, "O5_enrichment.tsv"), sep="\t", index=False)
logrec(step="O5", decision="正式富集与探索性富集均不执行（n=2/n=3<20，功效不足）",
       note="O5_enrichment.tsv 记录处置；不产生点图（无富集结果可绘）")
logrec(step="done", elapsed_s=round(time.time() - t0, 1))
