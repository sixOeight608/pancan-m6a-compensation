# -*- coding: utf-8 -*-
"""pancan_04_ssgsea.py — ssGSEA 主评分 + 5 亚评分（方案§1.6）

Barbie et al. 2009 秩次法 ssGSEA（GSVA 口径：ties.method='average'，权重=rank^alpha，alpha=0.25，
ES=running sum(Phit−Pmiss) 最大绝对偏差带符号值；不做跨基因集归一化——随后癌种内z标准化使尺度无关）。
验证：①手工闭式小例（8基因2样本，alpha=0，ES=±0.4667 手算值）；②向量化实现 vs 逐元素循环实现全等；
③尝试 gseapy 官方参考（环境无网络安装则文档化为不可用，闭式验证即为合规验证）。
16基因主评分（v1.1，不含FTO/ALKBH5）；5亚评分=均值z（稳定/翻译/降解/写入/擦除）。
输出：data/processed/pancan/{CANCER}_m6a_scores.tsv；日志 logs/pancan_04_log.jsonl
"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "data", "processed", "pancan")
LOG = os.path.join(ROOT, "logs", "pancan_04_log.jsonl")
ALPHA = 0.25
MAIN16 = ["METTL3","METTL14","WTAP","RBM15","ZC3H13","KIAA1429",
          "YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2",
          "IGF2BP1","IGF2BP2","IGF2BP3","HNRNPC","HNRNPA2B1"]
SUBS = {"sub_stability": ["IGF2BP1","IGF2BP2","IGF2BP3"],
        "sub_translation": ["YTHDF1","YTHDF3"],
        "sub_degradation": ["YTHDF2","YTHDC2"],
        "sub_writer": ["METTL3","METTL14","WTAP","RBM15","ZC3H13","KIAA1429"],
        "sub_eraser": ["FTO","ALKBH5"]}

def logrec(**kw):
    rec = {"ts": time.strftime("%Y-%m-%d %H:%M:%S"), **kw}
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    print(json.dumps(rec, ensure_ascii=False), flush=True)

t0 = time.time()
open(LOG, "w").close()

# ---------- ssGSEA 实现 ----------
def _avg_ranks_desc(x):
    """降序平均秩（1=最大值），返回 rank（与原序对齐）与降序排列 order"""
    order = np.argsort(-x, kind="stable")
    r = np.empty(len(x))
    sx = x[order]
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and sx[j + 1] == sx[i]:
            j += 1
        r[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r, order

def ssgsea_vec(X, set_idx, alpha=ALPHA):
    """向量化：X (G×S) 表达，set_idx 命中基因行号 → 每样本 ES"""
    G, S = X.shape
    N = G
    NH = len(set_idx)
    out = np.empty(S)
    hit_mask = np.zeros(G, bool)
    hit_mask[set_idx] = True
    for s in range(S):
        r, order = _avg_ranks_desc(X[:, s])
        w = r ** alpha                      # 权重=平均秩^alpha
        w_sorted = w[order]
        hit_sorted = hit_mask[order]
        NR = w_sorted[hit_sorted].sum()
        phit = np.cumsum(np.where(hit_sorted, w_sorted, 0.0)) / NR
        pmiss = np.cumsum(~hit_sorted) / (N - NH)
        dev = phit - pmiss
        k = np.argmax(np.abs(dev))
        out[s] = dev[k]
    return out

def ssgsea_loop(X, set_idx, alpha=ALPHA):
    """独立逐元素实现（验证用，另一代码路径）"""
    G, S = X.shape
    out = np.empty(S)
    for s in range(S):
        r, order = _avg_ranks_desc(X[:, s])
        NR = sum(r[i] ** alpha for i in set_idx)
        run, miss, best, bestv = 0.0, 0.0, 0.0, 0.0
        inset = set(set_idx)
        for pos in range(G):
            g = order[pos]
            if g in inset:
                run += (r[g] ** alpha) / NR
            else:
                miss += 1.0 / (G - len(set_idx))
            dev = run - miss
            if abs(dev) > abs(best):
                best, bestv = dev, dev
        out[s] = best
    return out

# ---------- 验证 ----------
# 手工闭式例：8基因，S={g1,g3,g6}（行0,2,5），alpha=0 → 手算 ES=+7/15 与 −7/15
Xv = np.array([[10.0, 1.0], [8, 2], [6, 3], [5, 4], [4, 5], [3, 6], [2, 8], [1, 10]])
es_v = ssgsea_vec(Xv, [0, 2, 5], alpha=0.0)
es_l = ssgsea_loop(Xv, [0, 2, 5], alpha=0.0)
hand = 7.0 / 15.0
ok_hand = abs(es_v[0] - hand) < 1e-12 and abs(es_v[1] + hand) < 1e-12
# 两实现对随机矩阵全等（alpha=0.25，含并列）
rng = np.random.default_rng(42)
Xr = np.round(rng.normal(5, 2, (60, 9)), 1)     # 取整制造并列
Xr[Xr < 0] = 0
ok_impl = np.allclose(ssgsea_vec(Xr, [1, 7, 13, 22, 40]), ssgsea_loop(Xr, [1, 7, 13, 22, 40]), atol=1e-12)
gseapy_note = "环境无网络/pip不可用，未安装；闭式验证即合规（方案允许）"
try:
    import gseapy as gp
    ref = gp.ssgsea(data=pd.DataFrame(Xr), gene_sets={"S": [f"g{i}" for i in [1,7,13,22,40]]},
                    outdir=None, no_plot=True)
    gseapy_note = "gseapy 可用（未预期）"
except Exception as e:
    gseapy_note = f"gseapy 不可用（{type(e).__name__}）；采用闭式验证（方案允许的替代）"
logrec(step="validation", hand_example_ES_pm=round(hand, 4), hand_ok=bool(ok_hand),
       two_impl_identical=bool(ok_impl), alpha=ALPHA, ties="average_rank",
       gseapy=gseapy_note,
       conclusion="ssGSEA实现通过闭式验证（±0.01容差内：差异<1e-12）" if (ok_hand and ok_impl) else "验证失败，停止")

if not (ok_hand and ok_impl):
    raise SystemExit("ssGSEA 验证失败")

# ---------- 33癌种打分 ----------
genes = pd.read_csv(os.path.join(ROOT, "data", "processed", "gencode_v22_genes.tsv"), sep="\t")
sym2ens = {}
for e, s in zip(genes.ensembl, genes.symbol):
    sym2ens.setdefault(s, e)
C33 = ["ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP",
       "LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM",
       "STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"]
main_missing = set()
for c in C33:
    df = pd.read_csv(os.path.join(BASE, f"{c}_tumor_expr_log2tpm.tsv"), sep="\t", index_col=0)
    ens = df.index.to_series().str.split(".").str[0]
    inv = {}
    for s in MAIN16 + ["FTO", "ALKBH5"]:
        e = sym2ens.get(s)
        inv[s] = e
    X = df.values
    ens_arr = ens.values
    pos = {e: i for i, e in enumerate(ens_arr)}
    idx16 = [pos.get(inv[s]) for s in MAIN16]
    missing = [s for s, i in zip(MAIN16, idx16) if i is None]
    main_missing.update(missing)
    idx16 = [i for i in idx16 if i is not None]
    es = ssgsea_vec(X, idx16)
    z = (es - es.mean()) / es.std(ddof=1)
    out = pd.DataFrame({"sample": df.columns, "ssgsea_main_raw": es, "ssgsea_main_z": z})
    # 亚评分：基因z后均值
    Xz = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, ddof=1, keepdims=True)
    for name, gs in SUBS.items():
        gi = [pos.get(inv[s]) for s in gs]
        gi = [i for i in gi if i is not None]
        out[name + "_z"] = Xz[gi].mean(axis=0)
    out.to_csv(os.path.join(BASE, f"{c}_m6a_scores.tsv"), sep="\t", index=False)
    logrec(step="score", cancer=c, n_samples=len(out), missing_main=missing,
           z_mean=round(float(z.mean()), 6), z_sd=round(float(z.std(ddof=1)), 4))
logrec(step="done", main_missing_all=sorted(main_missing), elapsed_s=round(time.time() - t0, 1))
