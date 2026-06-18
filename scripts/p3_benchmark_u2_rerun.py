#!/usr/bin/env python3
"""P3 — re-run the reduced sensitivity benchmark and aggregate power / type-I
SEPARATELY for u=1 (lag-mismatched) vs u=2 (lag-matched).

This closes the contradiction flagged in review: the manuscript's §4.5 power /
type-I conclusions were computed at u=1, while §4.6 shows the generator's true
lag is ℓ=2 and that matching it (u=2) restores significance. Here we report the
full reduced grid at BOTH lags, higher fidelity than the original (N_SEEDS=30,
NPERM=300 vs 20/200), reusing the SAME estimator (no re-implementation).
"""
import os, sys, json, time, itertools
import numpy as np

PKG = "/Volumes/小满/期刊投稿/_论文主稿合集_20260530/P3_P4_anonymous_review_package_20260531/P3_directional_rci"
sys.path.insert(0, PKG)
import benchmark_te as B   # B.sim, B.te, B.net_te, B.surrogate_net_p

GRID = dict(n=[500, 1000, 3000], bins=[4, 8, 12], coup=[0.0, 0.4, 0.8],
            noise=[0.2, 0.8], lag=[1, 2])
N_SEEDS = 30
NPERM = 300
ALPHA = 0.05

def run():
    rows = []
    cells = list(itertools.product(GRID["n"], GRID["bins"], GRID["coup"],
                                   GRID["noise"], GRID["lag"]))
    t0 = time.time()
    for ci, (n, bins, coup, noise, lag) in enumerate(cells):
        is_null = (coup == 0.0)
        sign_correct = coupled = power_hits = 0
        typeI_ind = indep = 0
        null_typeI = null_tot = 0
        netTE = []
        for seed in range(N_SEEDS):
            rng = np.random.default_rng(seed)
            x, y = B.sim("sound_drives_body", n, lag, coup, noise, rng)
            obs = B.te(x, y, bins) - B.te(y, x, bins)
            p = B.surrogate_net_p(x, y, obs, bins, NPERM, rng)
            netTE.append(obs)
            if is_null:
                null_tot += 1; null_typeI += (p < ALPHA)
            else:
                coupled += 1; sign_correct += (obs > 0); power_hits += (p < ALPHA)
            xi, yi = B.sim("independent", n, lag, coup, noise, rng)
            ti = B.net_te(xi, yi, bins)
            pi = B.surrogate_net_p(xi, yi, ti, bins, NPERM, rng)
            indep += 1; typeI_ind += (pi < ALPHA)
        arr = np.array(netTE)
        rows.append(dict(n=n, bins=bins, coup=coup, noise=noise, lag=lag,
            true_null=is_null,
            sign_accuracy=(None if is_null else sign_correct/coupled),
            power=(None if is_null else power_hits/coupled),
            type_I_independent=typeI_ind/indep,
            type_I_zerocoupling=(null_typeI/null_tot if is_null else None),
            netTE_mean=float(arr.mean())))
        if (ci+1) % 18 == 0:
            print(f"  {ci+1}/{len(cells)} ({time.time()-t0:.0f}s)", flush=True)
    return rows

def agg_by_lag(rows, lag):
    rr = [r for r in rows if r["lag"] == lag]
    coupled = [r for r in rr if not r["true_null"]]
    best = [r for r in coupled if r["coup"] == 0.8 and r["n"] == 3000]
    t1_ind_n3000 = np.mean([r["type_I_independent"] for r in rr if r["n"] == 3000])
    return dict(
        overall_power=float(np.mean([r["power"] for r in coupled])),
        overall_sign_accuracy=float(np.mean([r["sign_accuracy"] for r in coupled])),
        strong_n3000_power=float(np.mean([r["power"] for r in best])),
        strong_n3000_meanNetTE=float(np.mean([r["netTE_mean"] for r in best])),
        type_I_independent_n3000=float(t1_ind_n3000),
        type_I_independent_overall=float(np.mean([r["type_I_independent"] for r in rr])))

def main():
    t0 = time.time()
    rows = run()
    out = dict(
        note=("Reduced grid re-run aggregated separately by lag. u=1 = mismatched "
              "(generator true lag ℓ=2), u=2 = matched. Same estimator as benchmark_te.py; "
              "no value hand-edited."),
        grid=GRID, n_seeds=N_SEEDS, nperm=NPERM, alpha=ALPHA,
        by_lag={"u1": agg_by_lag(rows,1), "u2": agg_by_lag(rows,2)},
        rows=rows, elapsed_sec=round(time.time()-t0,1))
    json.dump(out, open("/Users/vincent/Desktop/中文母稿_一区_20260614/_science/p3_benchmark_u2_rerun.json","w"),
              ensure_ascii=False, indent=2)
    print("DONE", out["elapsed_sec"], "s")
    print("u=1:", json.dumps(out["by_lag"]["u1"], ensure_ascii=False))
    print("u=2:", json.dumps(out["by_lag"]["u2"], ensure_ascii=False))

if __name__ == "__main__":
    main()
