#!/usr/bin/env python3
"""
Paper3 REDUCED but REAL benchmark runner (REV1, 2026-05-29).

Reuses the binned plug-in TE/MI estimator and the NetTE cyclic-shift surrogate
from benchmark_te.py (SINGLE SOURCE OF TRUTH — no estimator is re-implemented here).
This is the *reduced* grid actually executed for the manuscript; the *full* grid
(GRID in benchmark_te.py, n_seeds=50) is left for the repo / future run and is
flagged "reduced benchmark, full grid in repo" in the paper.

Reduced grid (per task spec):
  n     in {500, 1000, 3000}
  bins  in {4, 8, 12}
  coup  in {0.0(true null), 0.4(weak), 0.8(strong)}
  noise in {0.2(low), 0.8(high)}
  lag   in {1, 2}
  seeds = 20  (>=20)
  nperm = 200

Per cell we report, across seeds:
  - sign_accuracy : fraction of coupled-scenario seeds whose NetTE sign matches the
                    imposed ground-truth direction (sound_drives_body => NetTE>0).
                    For coup==0 there is no true direction; sign_accuracy is null and
                    the cell instead contributes a SECOND type-I (false-positive) channel.
  - power         : fraction of coupled (coup>0) seeds with surrogate p < alpha
                    (correct rejection of the no-direction null).
  - type_I_error  : fraction of INDEPENDENT-scenario seeds with p < alpha (false positives).
  - netTE_mean, netTE_ci95 : across-seed mean and 2.5/97.5 percentile CI of NetTE
                    in the coupled scenario.
  - TE_s2b_mean, TE_b2s_mean : across-seed mean of the two RAW directional TE terms
                    (M5: report both directions, not only NetTE).
Honesty: numbers are written by this script from real runs; never hand-edited.
"""
import os, json, time, itertools
import numpy as np
import benchmark_te as B   # reuse disc/te/net_te/surrogate_net_p/sim

OUT = os.path.dirname(os.path.abspath(__file__))

GRID = dict(n=[500, 1000, 3000], bins=[4, 8, 12],
            coup=[0.0, 0.4, 0.8], noise=[0.2, 0.8], lag=[1, 2])
N_SEEDS = 20
NPERM = 200
ALPHA = 0.05

def run():
    rows = []
    cells = list(itertools.product(GRID["n"], GRID["bins"], GRID["coup"],
                                   GRID["noise"], GRID["lag"]))
    t0 = time.time()
    for ci, (n, bins, coup, noise, lag) in enumerate(cells):
        sign_correct = 0; coupled_total = 0; power_hits = 0
        typeI_hits = 0; indep_total = 0
        nullcoup_typeI = 0; nullcoup_total = 0
        netTE = []; te_s2b = []; te_b2s = []
        is_true_null = (coup == 0.0)
        for seed in range(N_SEEDS):
            rng = np.random.default_rng(seed)
            # coupled (or true-null) scenario: sound_drives_body with this coupling
            x, y = B.sim("sound_drives_body", n, lag, coup, noise, rng)
            ts2b = B.te(x, y, bins); tb2s = B.te(y, x, bins)
            obs = ts2b - tb2s
            p = B.surrogate_net_p(x, y, obs, bins, NPERM, rng)
            netTE.append(obs); te_s2b.append(ts2b); te_b2s.append(tb2s)
            if is_true_null:
                # no true direction; any significant call is a false positive
                nullcoup_total += 1
                if p < ALPHA:
                    nullcoup_typeI += 1
            else:
                coupled_total += 1
                if obs > 0:          # ground truth sound->body => expect NetTE>0
                    sign_correct += 1
                if p < ALPHA:        # power: correct rejection of no-direction null
                    power_hits += 1
            # always-on independent scenario (structurally independent channels)
            xi, yi = B.sim("independent", n, lag, coup, noise, rng)
            ti = B.net_te(xi, yi, bins)
            pi = B.surrogate_net_p(xi, yi, ti, bins, NPERM, rng)
            indep_total += 1
            if pi < ALPHA:
                typeI_hits += 1
        arr = np.array(netTE)
        rows.append({
            "n": n, "bins": bins, "coup": coup, "noise": noise, "lag": lag,
            "true_null": is_true_null,
            "sign_accuracy": (None if is_true_null else sign_correct / coupled_total),
            "power": (None if is_true_null else power_hits / coupled_total),
            "type_I_error_independent": typeI_hits / indep_total,
            "type_I_error_zerocoupling": (nullcoup_typeI / nullcoup_total
                                          if is_true_null else None),
            "netTE_mean": float(arr.mean()),
            "netTE_ci95": [float(np.percentile(arr, 2.5)),
                           float(np.percentile(arr, 97.5))],
            "TE_s2b_mean": float(np.mean(te_s2b)),
            "TE_b2s_mean": float(np.mean(te_b2s)),
        })
        if (ci + 1) % 12 == 0:
            print(f"  {ci+1}/{len(cells)} cells  ({time.time()-t0:.0f}s)")
    return rows

def aggregate(rows):
    """Headline numbers for the manuscript Abstract/Results."""
    coupled = [r for r in rows if not r["true_null"]]
    # overall sign accuracy / power across coupled cells (seed-weighted equal per cell)
    sign = np.mean([r["sign_accuracy"] for r in coupled])
    power = np.mean([r["power"] for r in coupled])
    t1_ind = np.mean([r["type_I_error_independent"] for r in rows])
    t1_zero = np.mean([r["type_I_error_zerocoupling"] for r in rows if r["true_null"]])
    # best regime: strongest coupling, most data, fewest bins, low noise
    best = [r for r in coupled if r["coup"] == 0.8 and r["n"] == 3000]
    return {
        "n_cells": len(rows), "n_coupled_cells": len(coupled),
        "overall_sign_accuracy": float(sign),
        "overall_power": float(power),
        "overall_type_I_independent": float(t1_ind),
        "overall_type_I_zerocoupling": float(t1_zero),
        "strong_n3000_sign_accuracy": float(np.mean([r["sign_accuracy"] for r in best])),
        "strong_n3000_power": float(np.mean([r["power"] for r in best])),
        "strong_n3000_meanNetTE": float(np.mean([r["netTE_mean"] for r in best])),
    }

def main():
    t0 = time.time()
    rows = run()
    summ = aggregate(rows)
    out = {
        "note": ("REDUCED but REAL benchmark of the binned plug-in NetTE estimator "
                 "(REV1, 2026-05-29). Full grid (see benchmark_te.py GRID, n_seeds=50) "
                 "is left for the repository. Numbers are produced by real runs; "
                 "no value is hand-edited."),
        "estimator": "binned plug-in TE/MI; NetTE cyclic-shift surrogate (source-only roll, two-sided, add-one p)",
        "grid": GRID, "n_seeds": N_SEEDS, "nperm": NPERM, "alpha": ALPHA,
        "elapsed_sec": None,  # filled below
        "headline": summ,
        "rows": rows,
    }
    out["elapsed_sec"] = round(time.time() - t0, 1)
    json.dump(out, open(os.path.join(OUT, "benchmark_te_reduced.json"), "w"),
              ensure_ascii=False, indent=2)
    print(">>> wrote benchmark_te_reduced.json  (%d cells x %d seeds, %.0fs)"
          % (len(rows), N_SEEDS, out["elapsed_sec"]))
    print("HEADLINE:", json.dumps(summ, indent=2))

if __name__ == "__main__":
    main()
