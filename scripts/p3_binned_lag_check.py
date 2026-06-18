#!/usr/bin/env python3
"""P3 滞后核查(回应审稿 #1):主分箱 TE 用 u=1,但生成器 ℓ=2;JIDT 用 u=2。
本脚本在同一生成器(seed=42 同序)上,对分箱 NetTE 跑 u=1 与 u=2,各配循环平移替代检验,
以分离"估计器效应"与"滞后效应"。bins=8, n=3000, c=0.6, ℓ=2。"""
import math, json
import numpy as np
from collections import Counter
rng = np.random.default_rng(42)
OUT = "/Users/vincent/Desktop/中文母稿_一区_20260614/_science"

def disc(x, bins=8):
    edges = np.histogram_bin_edges(x, bins)
    return np.clip(np.digitize(x, edges[1:-1]), 0, bins-1)

def te_u(x, y, u, bins=8):
    """TE(x->y) at source-target delay u, k=l=1: I(y_t ; x_{t-u} | y_{t-1})."""
    xb, yb = disc(x, bins), disc(y, bins)
    yf = yb[u:]; yp = yb[u-1:-1]; xp = xb[:-u]   # align: y_t, y_{t-1}, x_{t-u}
    L = min(len(yf), len(yp), len(xp)); yf, yp, xp = yf[:L], yp[:L], xp[:L]
    c_fyx = Counter(zip(yf, yp, xp)); c_yx = Counter(zip(yp, xp)); c_fy = Counter(zip(yf, yp)); c_y = Counter(yp)
    N = L; t = 0.0
    for (f, p, xx), n in c_fyx.items():
        a = n / c_yx[(p, xx)]; b = c_fy[(f, p)] / c_y[p]
        if a > 0 and b > 0: t += (n/N)*math.log2(a/b)
    return max(t, 0.0)

def net_te_u(x, y, u): return te_u(x, y, u) - te_u(y, x, u)

def surrogate_p(x, y, u, obs, nperm=2000):
    ab = abs(obs); c = 0
    for _ in range(nperm):
        s = int(rng.integers(50, len(x)-50))
        if abs(net_te_u(np.roll(x, s), y, u)) >= ab: c += 1
    return (c+1)/(nperm+1)

def sim(kind, n=3000, lag=2, coup=0.6):
    drum = np.sin(2*np.pi*np.arange(n)/12) + 0.4*rng.standard_normal(n)
    if kind == "sound_drives_body":
        x = drum; y = np.zeros(n)
        for t_ in range(n): y[t_] = coup*x[t_-lag]+0.3*y[t_-1]+0.3*rng.standard_normal() if t_>=lag else rng.standard_normal()
    elif kind == "body_drives_sound":
        y = drum; x = np.zeros(n)
        for t_ in range(n): x[t_] = coup*y[t_-lag]+0.3*x[t_-1]+0.3*rng.standard_normal() if t_>=lag else rng.standard_normal()
    else:
        x = drum; y = np.sin(2*np.pi*np.arange(n)/17)+0.4*rng.standard_normal(n)
    return x, y

res = {"design": "binned plug-in NetTE at u=1 vs u=2 (lag-matched); cyclic-shift n_perm=2000; bins=8; n=3000; seed=42",
       "scenarios": {}}
for kind in ["sound_drives_body", "body_drives_sound", "independent"]:
    x, y = sim(kind)
    row = {}
    for u in (1, 2):
        nt = net_te_u(x, y, u)
        p = surrogate_p(x, y, u, nt, 2000)
        row[f"u{u}"] = {"net_te_bits": round(float(nt), 4), "cyclic_shift_p": round(float(p), 4), "sig_0.05": bool(p < 0.05)}
    res["scenarios"][kind] = row
    print(kind, row)
json.dump(res, open(OUT+"/p3_binned_lag_check.json", "w"), ensure_ascii=False, indent=2)
print(json.dumps(res, ensure_ascii=False, indent=2))
