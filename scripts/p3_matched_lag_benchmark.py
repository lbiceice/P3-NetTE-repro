#!/usr/bin/env python3
"""P3 — close the §4.5 TODO: re-run the reduced sensitivity benchmark with the
binned plug-in estimator's SOURCE-TARGET DELAY u matched to each cell's true
generator lag ℓ, and report power / type-I SEPARATELY for u=1 (default) vs
u=ℓ (matched), on the SAME reduced grid as Table 2.

Why the previous re-run (p3_benchmark_u2_rerun.py) did NOT close this:
  - benchmark_te.te(x,y,bins) hard-codes the source delay to u=1
    (yf=yb[1:], yp=yb[:-1], xp=xb[:-1]).  Its `lag` parameter is passed to
    B.sim() — i.e. it varies the GENERATOR's true coupling lag, never the
    ESTIMATOR's embedding delay.  So "u=1 vs u=2" there actually meant
    "generator ℓ=1 vs ℓ=2", both read with an estimator pinned at u=1.
    That is the confound, not the fix.

What this does instead:
  - Generalise the binned plug-in TE to an arbitrary source-target delay u:
        TE_{X->Y}(u) = I(Y_t ; X_{t-u} | Y_{t-1})
    Identical estimator family / discretisation as benchmark_te.py (single
    source of truth via B.disc); only the source embedding index shifts.
    te_u(...,u=1) reduces EXACTLY to B.te (verified by an assert at startup).
  - For every cell of the SAME reduced grid (108 cells), compute NetTE and the
    cyclic-shift surrogate p at u=1 AND at u=ℓ (the cell's generator lag).
    For ℓ=1 cells the two coincide (computed once).
  - Aggregate power / sign accuracy / type-I, pooled by n and by coupling,
    directly comparable to Table 2 — under u=1 (should reproduce the published
    ~0.48 power / ~0.10 type-I@n3000 = harness self-check) and under u=ℓ.

Integrity:
  - No hand-edited numbers. Same estimator, same surrogate, same grid.
  - Higher fidelity than the published reduced run (N_SEEDS=30 vs 20,
    NPERM=300 vs 200); the u=1 condition is a higher-fidelity reproduction,
    so small Monte-Carlo deviations from the exact published 0.100/0.48 are
    expected and reported honestly.
"""
import os, sys, json, time, math, itertools
from collections import Counter
import numpy as np

PKG = "/Volumes/小满/期刊投稿/_论文主稿合集_20260530/P3_P4_anonymous_review_package_20260531/P3_directional_rci"
sys.path.insert(0, PKG)
import benchmark_te as B   # B.sim, B.disc, B.te (u=1 reference)

ALPHA = 0.05
N_SEEDS = 30
NPERM = 300

GRID = dict(n=[500, 1000, 3000], bins=[4, 8, 12], coup=[0.0, 0.4, 0.8],
            noise=[0.2, 0.8], lag=[1, 2])


def te_u(x, y, bins, u):
    """Binned plug-in TE_{X->Y} at source-target delay u (k=l=1).
    TE = sum p(y_f,y_p,x_p) log2[ p(y_f|y_p,x_p) / p(y_f|y_p) ].
    y_f = Y_t, y_p = Y_{t-1}, x_p = X_{t-u}, for t = u..n-1."""
    xb, yb = B.disc(x, bins), B.disc(y, bins)
    yf, yp, xp = yb[u:], yb[u - 1:-1], xb[:-u]
    c_fyx = Counter(zip(yf, yp, xp)); c_yx = Counter(zip(yp, xp))
    c_fy = Counter(zip(yf, yp)); c_y = Counter(yp)
    N = len(yf); t = 0.0
    for (f, p, xx), nn in c_fyx.items():
        a = nn / c_yx[(p, xx)]; b = c_fy[(f, p)] / c_y[p]
        if a > 0 and b > 0:
            t += (nn / N) * math.log2(a / b)
    return max(t, 0.0)


def net_te_u(x, y, bins, u):
    return te_u(x, y, bins, u) - te_u(y, x, bins, u)


def surrogate_net_p_u(x, y, obs, bins, u, nperm, rng):
    ab = abs(obs); c = 0
    for _ in range(nperm):
        s = rng.integers(50, len(x) - 50)
        if abs(net_te_u(np.roll(x, s), y, bins, u)) >= ab:
            c += 1
    return (c + 1) / (nperm + 1)


def _selfcheck():
    rng = np.random.default_rng(0)
    x, y = B.sim("sound_drives_body", 800, 2, 0.6, 0.4, rng)
    a = B.te(x, y, 8); b = te_u(x, y, 8, 1)
    assert abs(a - b) < 1e-12, f"te_u(u=1) != B.te : {a} vs {b}"
    print(f"[selfcheck] te_u(u=1) == B.te  ({a:.6f})  OK", flush=True)


def run():
    rows = []
    cells = list(itertools.product(GRID["n"], GRID["bins"], GRID["coup"],
                                   GRID["noise"], GRID["lag"]))
    t0 = time.time()
    for ci, (n, bins, coup, noise, lag) in enumerate(cells):
        is_null = (coup == 0.0)
        # per-condition accumulators: condition key 'u1' and 'um' (matched=u=lag)
        acc = {k: dict(sign=0, pow=0, ind_fp=0, null_fp=0, netTE=[])
               for k in ("u1", "um")}
        coupled = indep = null_tot = 0
        for seed in range(N_SEEDS):
            rng = np.random.default_rng(seed)
            x, y = B.sim("sound_drives_body", n, lag, coup, noise, rng)
            xi, yi = B.sim("independent", n, lag, coup, noise, rng)
            for key, u in (("u1", 1), ("um", lag)):
                if key == "um" and lag == 1:
                    # identical to u1 — copy to avoid recompute
                    acc["um"] = None
                    continue
                obs = net_te_u(x, y, bins, u)
                p = surrogate_net_p_u(x, y, obs, bins, u, NPERM, rng)
                acc[key]["netTE"].append(obs)
                if is_null:
                    acc[key]["null_fp"] += (p < ALPHA)
                else:
                    acc[key]["sign"] += (obs > 0); acc[key]["pow"] += (p < ALPHA)
                ti = net_te_u(xi, yi, bins, u)
                pi = surrogate_net_p_u(xi, yi, ti, bins, u, NPERM, rng)
                acc[key]["ind_fp"] += (pi < ALPHA)
            if not is_null:
                coupled += 1
            else:
                null_tot += 1
            indep += 1
        if lag == 1:
            acc["um"] = acc["u1"]  # matched == default for ℓ=1
        for key in ("u1", "um"):
            a = acc[key]; arr = np.array(a["netTE"])
            rows.append(dict(
                n=n, bins=bins, coup=coup, noise=noise, lag=lag, cond=key,
                u=(1 if key == "u1" else lag), true_null=is_null,
                sign_accuracy=(None if is_null else a["sign"] / coupled),
                power=(None if is_null else a["pow"] / coupled),
                type_I_independent=a["ind_fp"] / indep,
                type_I_zerocoupling=(a["null_fp"] / null_tot if is_null else None),
                netTE_mean=float(arr.mean())))
        if (ci + 1) % 18 == 0:
            print(f"  {ci+1}/{len(cells)} ({time.time()-t0:.0f}s)", flush=True)
    return rows


def agg(rows, cond):
    rr = [r for r in rows if r["cond"] == cond]
    coupled = [r for r in rr if not r["true_null"]]
    by_n = {}
    for nval in GRID["n"]:
        cp = [r for r in coupled if r["n"] == nval]
        ind = [r for r in rr if r["n"] == nval]
        by_n[str(nval)] = dict(
            power=float(np.mean([r["power"] for r in cp])),
            sign_accuracy=float(np.mean([r["sign_accuracy"] for r in cp])),
            type_I_independent=float(np.mean([r["type_I_independent"] for r in ind])))
    best = [r for r in coupled if r["coup"] == 0.8 and r["n"] == 3000]
    return dict(
        overall_power=float(np.mean([r["power"] for r in coupled])),
        overall_sign_accuracy=float(np.mean([r["sign_accuracy"] for r in coupled])),
        strong_n3000_power=float(np.mean([r["power"] for r in best])),
        strong_n3000_meanNetTE=float(np.mean([r["netTE_mean"] for r in best])),
        type_I_independent_overall=float(np.mean([r["type_I_independent"] for r in rr])),
        by_n=by_n)


def main():
    _selfcheck()
    t0 = time.time()
    rows = run()
    out = dict(
        note=("Reduced §4.5 grid re-run with the binned plug-in estimator's "
              "source-target delay u matched to each cell's generator lag ℓ "
              "(cond='um'), vs the default u=1 (cond='u1'). Same estimator "
              "family (te_u(u=1)==benchmark_te.te, asserted), same cyclic-shift "
              "surrogate, same grid. Higher fidelity than published reduced run: "
              "N_SEEDS=30 (vs 20), NPERM=300 (vs 200). No value hand-edited."),
        grid=GRID, n_seeds=N_SEEDS, nperm=NPERM, alpha=ALPHA,
        by_cond={"u1_default": agg(rows, "u1"), "um_matched": agg(rows, "um")},
        rows=rows, elapsed_sec=round(time.time() - t0, 1))
    outp = "/Users/vincent/Desktop/中文母稿_一区_20260614/_science/p3_matched_lag_benchmark.json"
    json.dump(out, open(outp, "w"), ensure_ascii=False, indent=2)
    print("DONE", out["elapsed_sec"], "s")
    print("u=1 default :", json.dumps(out["by_cond"]["u1_default"], ensure_ascii=False))
    print("u=ℓ matched :", json.dumps(out["by_cond"]["um_matched"], ensure_ascii=False))


if __name__ == "__main__":
    main()
