#!/usr/bin/env python3
"""P3 — independent-system validation on the canonical coupled Hénon-map
benchmark, to address the sharpest reviewer objection: every prior P3 result
(including the cross-tool JIDT/IDTxl check) runs on the authors' OWN synthetic
generator, so it cannot rule out a shared generator artifact ("circular
validation").

The coupled Hénon map is a community-standard ground-truth system for testing
directed-information / transfer-entropy estimators (Schreiber 2000; Quian
Quiroga et al. 2000; widely reused in the TE literature). It is NOT designed by
us and was NOT tuned to flatter our estimator. Recovering its KNOWN direction
with the SAME binned plug-in NetTE estimator + cyclic-shift surrogate therefore
tests whether the directional finding survives on an externally specified system.

System (unidirectional X -> Y coupling, strength C):
  X (driver):    x1(t+1) = 1.4 - x1(t)^2 + 0.3 x2(t);  x2(t+1) = x1(t)
  Y (response):  y1(t+1) = 1.4 - [C x1(t) y1(t) + (1-C) y1(t)^2] + 0.3 y2(t);
                 y2(t+1) = y1(t)
  Observables: x1, y1.  Ground truth at C>0: X -> Y (so NetTE = TE(X->Y) -
  TE(Y->X) should be > 0).  Coupling enters at x1(t) -> y1(t+1): source-target
  delay u = 1 is the matched lag here (contrast: the sound/body toy had ℓ = 2).

PRE-REGISTERED EXPECTATIONS (stated before reading results):
  (E1) X->Y, C>0, matched lag u=1: NetTE > 0 (correct sign) and surrogate-
       significant for sufficiently strong C.
  (E2) Y->X (roles swapped), C>0: NetTE < 0 (correct opposite sign).
  (E3) Independent (C=0 / two independent Hénon with different seeds): NetTE ≈ 0,
       not significant (controlled type-I).
We report whatever the run yields; non-confirming results are kept, not hidden.

Estimator: identical binned plug-in NetTE + cyclic-shift surrogate as the main
pipeline (te_u(...,u) generalised source delay; te_u(u=1) == benchmark_te.te,
asserted). No value hand-edited.
"""
import os, sys, json, time, math, itertools
from collections import Counter
import numpy as np

PKG = "/Volumes/小满/期刊投稿/_论文主稿合集_20260530/P3_P4_anonymous_review_package_20260531/P3_directional_rci"
sys.path.insert(0, PKG)
import benchmark_te as B   # B.disc, B.te (u=1 reference)

ALPHA = 0.05
N = 3000
BURN = 1000          # discard transient
N_SEEDS = 20
NPERM = 300
BINS_LIST = [6, 8, 12]
COUPLINGS = [0.0, 0.2, 0.4, 0.6]


def te_u(x, y, bins, u):
    xb, yb = B.disc(x, bins), B.disc(y, bins)
    yf, yp, xp = yb[u:], yb[u - 1:-1], xb[:-u]
    c_fyx = Counter(zip(yf, yp, xp)); c_yx = Counter(zip(yp, xp))
    c_fy = Counter(zip(yf, yp)); c_y = Counter(yp)
    Nn = len(yf); t = 0.0
    for (f, p, xx), nn in c_fyx.items():
        a = nn / c_yx[(p, xx)]; b = c_fy[(f, p)] / c_y[p]
        if a > 0 and b > 0:
            t += (nn / Nn) * math.log2(a / b)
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


def henon_coupled(n, C, rng, burn=BURN):
    """Unidirectional X->Y coupled Hénon maps. Returns observables (x1, y1)."""
    m = n + burn
    x1 = np.empty(m); x2 = np.empty(m); y1 = np.empty(m); y2 = np.empty(m)
    x1[0] = rng.uniform(-0.1, 0.1); x2[0] = rng.uniform(-0.1, 0.1)
    y1[0] = rng.uniform(-0.1, 0.1); y2[0] = rng.uniform(-0.1, 0.1)
    for t in range(m - 1):
        x1[t + 1] = 1.4 - x1[t] ** 2 + 0.3 * x2[t]
        x2[t + 1] = x1[t]
        y1[t + 1] = 1.4 - (C * x1[t] * y1[t] + (1 - C) * y1[t] ** 2) + 0.3 * y2[t]
        y2[t + 1] = y1[t]
        # guard against divergence (chaotic but bounded for these params)
        if not np.isfinite(y1[t + 1]) or abs(y1[t + 1]) > 1e3:
            y1[t + 1] = rng.uniform(-0.1, 0.1); y2[t + 1] = rng.uniform(-0.1, 0.1)
    return x1[burn:], y1[burn:]


def henon_independent(n, rng, burn=BURN):
    """Two independent Hénon maps (different seeds) -> null for type-I."""
    x1, _ = henon_coupled(n, 0.0, rng, burn)
    y1, _ = henon_coupled(n, 0.0, rng, burn)  # C=0 already independent; second draw differs
    return x1, y1


def _selfcheck():
    rng = np.random.default_rng(0)
    x, y = henon_coupled(800, 0.4, rng)
    a = B.te(x, y, 8); b = te_u(x, y, 8, 1)
    assert abs(a - b) < 1e-12, f"te_u(u=1)!=B.te {a} vs {b}"
    print(f"[selfcheck] te_u(u=1)==B.te OK ({a:.6f}); henon finite={np.isfinite(x).all() and np.isfinite(y).all()}", flush=True)


def run_condition(kind, C, bins, u, seeds, nperm):
    """kind in {'x_drives_y','y_drives_x','independent'}. Returns aggregate."""
    netTEs, signs_ok, sig = [], 0, 0
    for seed in range(seeds):
        rng = np.random.default_rng(1000 + seed)
        if kind == "x_drives_y":
            x, y = henon_coupled(N, C, rng)
            expected_sign = +1
        elif kind == "y_drives_x":
            y, x = henon_coupled(N, C, rng)   # swap roles: Y drives X
            expected_sign = -1
        else:  # independent
            x, y = henon_independent(N, rng)
            expected_sign = 0
        obs = net_te_u(x, y, bins, u)
        p = surrogate_net_p_u(x, y, obs, bins, u, nperm, rng)
        netTEs.append(obs)
        if expected_sign != 0:
            signs_ok += (np.sign(obs) == expected_sign)
        sig += (p < ALPHA)
    arr = np.array(netTEs)
    return dict(kind=kind, C=C, bins=bins, u=u, seeds=seeds,
                netTE_mean=float(arr.mean()),
                netTE_ci=[float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))],
                sign_accuracy=(None if kind == "independent" else signs_ok / seeds),
                frac_significant=sig / seeds)


def main():
    _selfcheck()
    t0 = time.time()
    rows = []
    u = 1  # matched lag for the Hénon coupling (x1(t)->y1(t+1))
    for bins in BINS_LIST:
        for C in COUPLINGS:
            if C == 0.0:
                rows.append(run_condition("independent", 0.0, bins, u, N_SEEDS, NPERM))
            else:
                rows.append(run_condition("x_drives_y", C, bins, u, N_SEEDS, NPERM))
                rows.append(run_condition("y_drives_x", C, bins, u, N_SEEDS, NPERM))
        print(f"  bins={bins} done ({time.time()-t0:.0f}s)", flush=True)
    # also a quick lag-scan sanity: at strong coupling, u=1 should beat u=2
    lagscan = []
    for uu in (1, 2, 3):
        lagscan.append(run_condition("x_drives_y", 0.6, 8, uu, N_SEEDS, NPERM))
    out = dict(
        note=("Independent-system validation: canonical unidirectional coupled "
              "Hénon maps (Schreiber 2000 family), NOT the authors' own generator. "
              "Same binned plug-in NetTE estimator + cyclic-shift surrogate; "
              "te_u(u=1)==benchmark_te.te asserted. Matched source-target lag u=1 "
              "(coupling x1(t)->y1(t+1)). Pre-registered: X->Y NetTE>0 & sig; "
              "Y->X NetTE<0; independent ≈0 not sig. No value hand-edited."),
        system="coupled_henon_unidirectional", n=N, burn=BURN,
        n_seeds=N_SEEDS, nperm=NPERM, alpha=ALPHA, matched_lag_u=u,
        rows=rows, lag_scan_Ceq0p6_bins8=lagscan,
        elapsed_sec=round(time.time() - t0, 1))
    outp = "/Users/vincent/Desktop/中文母稿_一区_20260614/_science/p3_henon_external_benchmark.json"
    json.dump(out, open(outp, "w"), ensure_ascii=False, indent=2)
    print("DONE", out["elapsed_sec"], "s")
    for r in rows:
        sa = "" if r["sign_accuracy"] is None else f" sign_acc={r['sign_accuracy']:.2f}"
        print(f"  bins={r['bins']} {r['kind']:13s} C={r['C']}: NetTE={r['netTE_mean']:+.4f}{sa} sig={r['frac_significant']:.2f}")
    print("  --- lag scan (X->Y, C=0.6, bins=8) ---")
    for r in lagscan:
        print(f"   u={r['u']}: NetTE={r['netTE_mean']:+.4f} sign_acc={r['sign_accuracy']:.2f} sig={r['frac_significant']:.2f}")


if __name__ == "__main__":
    main()
