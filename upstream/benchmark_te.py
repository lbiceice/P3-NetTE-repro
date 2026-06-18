#!/usr/bin/env python3
"""
Paper3 方法验证 benchmark 骨架 (M2 / M10-Fig2) — 参数 grid,NOT yet run to completion.

回应审稿 M2:把单 scenario/单 seed/单 bins/n=3000 的 toy check 扩成 sensitivity benchmark,
报告 sign accuracy / type-I error / power / CI。复用 te_validation_v2.py 的 binned plug-in
估计器与 NetTE surrogate(单一真源,保持一致)。

诚信铁律:
  - 本脚本是 SKELETON。运行前请确认 grid 与 seed≥50;运行后用真实输出更新论文,
    不得手填任何 accuracy/power 数字。
  - 真实落地的 bias-corrected 估计器(KSG/IDTxl)是另一条 needs-author 工作线,
    这里只给 binned plug-in 的 power 下界基线。

用法:
    python benchmark_te.py            # 跑全 grid(可能数小时,见 N_SEEDS)
    python benchmark_te.py --smoke    # 极小 grid 冒烟测试(几分钟)
"""
import os, json, math, argparse, itertools
import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))

# ---- 估计器(与 te_validation_v2.py 完全一致;单一真源) ----
def disc(x, bins):
    e = np.histogram_bin_edges(x, bins=bins)
    return np.clip(np.digitize(x, e[1:-1]), 0, bins - 1)

def te(x, y, bins):
    from collections import Counter
    xb, yb = disc(x, bins), disc(y, bins)
    yf, yp, xp = yb[1:], yb[:-1], xb[:-1]
    c_fyx = Counter(zip(yf, yp, xp)); c_yx = Counter(zip(yp, xp))
    c_fy = Counter(zip(yf, yp)); c_y = Counter(yp)
    N = len(yf); t = 0.0
    for (f, p, xx), n in c_fyx.items():
        a = n / c_yx[(p, xx)]; b = c_fy[(f, p)] / c_y[p]
        if a > 0 and b > 0:
            t += (n / N) * math.log2(a / b)
    return max(t, 0.0)

def net_te(x, y, bins):
    return te(x, y, bins) - te(y, x, bins)

def surrogate_net_p(x, y, obs, bins, nperm, rng):
    ab = abs(obs); c = 0
    for _ in range(nperm):
        s = rng.integers(50, len(x) - 50)
        if abs(net_te(np.roll(x, s), y, bins)) >= ab:
            c += 1
    return (c + 1) / (nperm + 1)

# ---- 合成系统(扩 coupling/noise/lag;与 v2 同形) ----
def sim(kind, n, lag, coup, noise, rng):
    drum = np.sin(2 * np.pi * np.arange(n) / 12) + noise * rng.standard_normal(n)
    if kind == "sound_drives_body":
        x = drum; y = np.zeros(n)
        for t_ in range(n):
            y[t_] = (coup * x[t_ - lag] + 0.3 * y[t_ - 1] + 0.3 * rng.standard_normal()
                     if t_ >= lag else rng.standard_normal())
    elif kind == "body_drives_sound":
        y = drum; x = np.zeros(n)
        for t_ in range(n):
            x[t_] = (coup * y[t_ - lag] + 0.3 * x[t_ - 1] + 0.3 * rng.standard_normal()
                     if t_ >= lag else rng.standard_normal())
    else:  # independent (for type-I error)
        x = drum
        y = np.sin(2 * np.pi * np.arange(n) / 17) + noise * rng.standard_normal(n)
    return x, y

# ---- 参数 grid(审稿 M2 指定) ----
GRID = dict(
    n=[500, 1000, 3000, 10000],
    bins=[4, 6, 8, 10, 12],
    coup=[0.2, 0.4, 0.6, 0.8],
    noise=[0.2, 0.4, 0.8],
    lag=[1, 2, 4],
)
N_SEEDS = 50          # ≥50 per 审稿要求
NPERM = 300
ALPHA = 0.05

SMOKE = dict(n=[500, 3000], bins=[8], coup=[0.6], noise=[0.4], lag=[2])
SMOKE_SEEDS = 3

def run(grid, n_seeds):
    """对每个参数 cell,跨 seeds 估计 sign accuracy / type-I / power。"""
    rows = []
    cells = list(itertools.product(grid["n"], grid["bins"], grid["coup"],
                                   grid["noise"], grid["lag"]))
    for (n, bins, coup, noise, lag) in cells:
        agg = {"sign_correct": 0, "coupled_total": 0,
               "power_hits": 0, "typeI_hits": 0, "indep_total": 0,
               "netTE_coupled": []}
        for seed in range(n_seeds):
            rng = np.random.default_rng(seed)
            # power + sign: sound_drives_body 为代表耦合场景
            x, y = sim("sound_drives_body", n, lag, coup, noise, rng)
            obs = net_te(x, y, bins)
            p = surrogate_net_p(x, y, obs, bins, NPERM, rng)
            agg["coupled_total"] += 1
            agg["netTE_coupled"].append(obs)
            if obs > 0:                       # 真值方向 sound->body => 期望 NetTE>0
                agg["sign_correct"] += 1
            if p < ALPHA:                     # power = 正确拒绝原假设的比例
                agg["power_hits"] += 1
            # type-I error: independent 场景
            xi, yi = sim("independent", n, lag, coup, noise, rng)
            obsi = net_te(xi, yi, bins)
            pi = surrogate_net_p(xi, yi, obsi, bins, NPERM, rng)
            agg["indep_total"] += 1
            if pi < ALPHA:                    # 独立场景显著 => 假阳性
                agg["typeI_hits"] += 1
        arr = np.array(agg["netTE_coupled"])
        rows.append({
            "n": n, "bins": bins, "coup": coup, "noise": noise, "lag": lag,
            "sign_accuracy": agg["sign_correct"] / agg["coupled_total"],
            "power": agg["power_hits"] / agg["coupled_total"],
            "type_I_error": agg["typeI_hits"] / agg["indep_total"],
            # 跨 seed NetTE 的均值与 percentile CI(95%)
            "netTE_mean": float(arr.mean()),
            "netTE_ci95": [float(np.percentile(arr, 2.5)),
                           float(np.percentile(arr, 97.5))],
            "n_seeds": n_seeds, "nperm": NPERM, "alpha": ALPHA,
        })
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true",
                    help="tiny grid for a quick sanity run (NOT for the paper)")
    args = ap.parse_args()
    grid, n_seeds = (SMOKE, SMOKE_SEEDS) if args.smoke else (GRID, N_SEEDS)
    out_name = "benchmark_te_smoke.json" if args.smoke else "benchmark_te.json"
    rows = run(grid, n_seeds)
    summary = {
        "note": ("Sensitivity benchmark for the binned plug-in NetTE estimator. "
                 "Reports sign accuracy, power, and type-I error per parameter cell. "
                 "SKELETON output; do not hand-edit numbers."),
        "estimator": "binned plug-in TE/MI; NetTE cyclic-shift surrogate",
        "grid": grid, "n_seeds": n_seeds, "nperm": NPERM, "alpha": ALPHA,
        "rows": rows,
    }
    json.dump(summary, open(os.path.join(OUT, out_name), "w"),
              ensure_ascii=False, indent=2)
    print(f">>> wrote {out_name}  ({len(rows)} parameter cells x {n_seeds} seeds)")

if __name__ == "__main__":
    main()
