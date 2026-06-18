#!/usr/bin/env python3
"""P3 JIDT KSG 方向显著性(循环平移替代,n_perm=300)——领域公认估计器的显著性确证。
复用 P3_jidt_validation_script_20260603.py 的生成器与 JIDT KSG 估计器。seed=42,lag u=2(脚本内置)。"""
import sys, os, json
import numpy as np
sys.path.insert(0, "/Users/vincent/Documents/顶刊论文工作流搭建")
import P3_jidt_validation_script_20260603 as J

jpype = J.start_jvm()
make_series, _src = J.load_make_series()
NPERM = 300
SEED = 42
OUT = "/Users/vincent/Desktop/中文母稿_一区_20260614/_science"

def net_te(jp, s, t):
    return J.jidt_te_ksg(jp, s, t) - J.jidt_te_ksg(jp, t, s)

def cyclic_shift_p(jp, s, t, obs, nperm, seed):
    rng = np.random.default_rng(seed)
    n = len(s); hits = 0
    aobs = abs(obs)
    for i in range(nperm):
        shift = int(rng.integers(50, n - 50))
        ss = np.roll(s, shift)
        null = J.jidt_te_ksg(jp, ss, t) - J.jidt_te_ksg(jp, t, ss)
        if abs(null) >= aobs: hits += 1
    return float((hits + 1) / (nperm + 1))

scenarios = {"sound_drives_body": "sound_to_body", "body_drives_sound": "body_to_sound", "independent": "none"}
res = {"estimator": "JIDT TransferEntropyCalculatorKraskov", "java": "25.0.2",
       "surrogate": "cyclic_shift_on_source", "n_perm": NPERM, "seed": SEED, "scenarios": {}}
for kind, truth in scenarios.items():
    df = make_series(kind)
    s = df["sound"].to_numpy(); t = df["body"].to_numpy()
    obs = net_te(jpype, s, t)
    p = cyclic_shift_p(jpype, s, t, obs, NPERM, SEED)
    res["scenarios"][kind] = {"truth": truth, "net_te_bits": round(float(obs), 4),
                               "cyclic_shift_p": round(p, 4),
                               "significant_0.05": bool(p < 0.05)}
    print(kind, "net=", round(obs,4), "p=", round(p,4))

json.dump(res, open(os.path.join(OUT, "p3_jidt_significance.json"), "w"), ensure_ascii=False, indent=2)
print(json.dumps(res, ensure_ascii=False, indent=2))
try: jpype.shutdownJVM()
except Exception: pass
