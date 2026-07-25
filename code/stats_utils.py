#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""stats_utils.py — 无 scipy 环境下的统计函数（精度经标准算例验证足够分析用）"""
import math
import numpy as np

# ---- 不完全 beta 函数 (Numerical Recipes betacf/betai) -> t 分布 p 值
def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < FPMIN: d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS:
            break
    return h

def betai(a, b, x):
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b

def t_sf(t, df):
    """P(T > |t|) 单侧; 返回双侧时用 2*t_sf"""
    t = abs(float(t))
    if df <= 0: return float("nan")
    x = df / (df + t * t)
    return 0.5 * betai(df / 2.0, 0.5, x)

def t_p_two_sided(t, df):
    return min(1.0, 2.0 * t_sf(t, df))

def norm_sf(z):
    return 0.5 * math.erfc(float(z) / math.sqrt(2.0))

# ---- Wilcoxon 秩和 (Mann-Whitney, 打结校正, 正态近似, 双侧)
def mannwhitney_p(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
    n1, n2 = len(x), len(y)
    if n1 < 3 or n2 < 3:
        return float("nan"), float("nan")
    allv = np.concatenate([x, y])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    # 打结校正: 平均秩
    sv = allv[order]
    i = 0
    tie_sum = 0.0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            avg = (i + 1 + j + 1) / 2.0
            ranks[order[i:j + 1]] = avg
            t = j - i + 1
            tie_sum += t ** 3 - t
        i = j + 1
    R1 = ranks[:n1].sum()
    U1 = R1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    N = n1 + n2
    sigma = math.sqrt(n1 * n2 / 12.0 * ((N + 1) - tie_sum / (N * (N - 1))))
    z = (U1 - mu) / sigma
    p = min(1.0, 2.0 * norm_sf(abs(z)))
    return p, z

# ---- OLS + HC3 稳健SE (numpy 实现)
def ols_hc3(y, X):
    """返回 coef, se, p (t近似, df=n-k)"""
    y = np.asarray(y, float); X = np.asarray(X, float)
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ (X.T @ y)
    r = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)  # hat diag
    u_hc3 = r / np.maximum(1e-12, (1.0 - h))
    meat = (X * u_hc3[:, None]).T @ (X * u_hc3[:, None])
    V = XtX_inv @ meat @ XtX_inv
    se = np.sqrt(np.diag(V))
    tstat = b / se
    df = n - k
    p = np.array([t_p_two_sided(t, df) for t in tstat])
    return b, se, p
