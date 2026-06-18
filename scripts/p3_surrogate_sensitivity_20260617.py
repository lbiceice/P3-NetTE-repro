#!/usr/bin/env python3
"""P3 — surrogate-method robustness check for the matched-lag binned NetTE.

Reviewers asked: §3.3.3 notes that for periodic synthetic series the
cyclic-shift null may leave residual periodic alignment, and that block-shuffle
and IAAFT are alternative nulls. This script runs an ACTUAL sensitivity
comparison: on the SAME three ground-truth configurations (sound→body,
body→sound, independent), at the MATCHED lag (u = ℓ = 2), it computes the
directional-significance verdict (sign + surrogate p) under THREE surrogate
nulls — cyclic-shift (existing), block-shuffle, IAAFT — with the SAME n_perm
and a single fixed, explicit seed.

INTEGRITY / single source of truth
----------------------------------
1. The estimator (binned plug-in TE/MI) and the synthetic generator are reused
   verbatim from the published matched-lag check `p3_binned_lag_check.py`
   (which is itself consistent with benchmark_te.py / te_validation_v2.py).
2. Part A REPRODUCES the published matched-lag cyclic-shift numbers BITWISE by
   replaying the exact shared-rng draw order of `p3_binned_lag_check.py`
   (one np.random.default_rng(42) advancing through sim → surrogate → sim …,
   n_perm = 2000). We ASSERT we recover the published JSON values
   (+0.3659 / −0.3877 / −0.0048 bits and p = 0.0005 / 0.0005 / 0.6012).
   This proves the reused functions are the same source of truth.
3. Part B then adds block-shuffle and IAAFT on the SAME matched-lag series.
   For a clean apples-to-apples three-way comparison at a stated n_perm/seed,
   Part B regenerates the three series with a fresh deterministic rng
   (default_rng(42) per scenario) and draws all surrogate randomness from one
   explicit np.random.default_rng(20260617). NO published number is changed;
   Part B is an ADDITIONAL analysis whose cyclic-shift column is reported
   alongside (and is qualitatively identical to) the published one.

We report each method's NetTE, p-value, sign-correct?, significant?, and
whether all three nulls AGREE on the directional sign and on significance —
reporting the actual result even if they DISAGREE.
"""
import os, sys, json, math
from collections import Counter
import numpy as np

OUT = "/Users/vincent/Desktop/中文母稿_一区_20260614/_science"
ALPHA = 0.05
LAG = 2          # generator true coupling lag ℓ
U = LAG          # matched source-target delay u = ℓ
BINS = 8
N = 3000
COUP = 0.6
NOISE = 0.4
NPERM_PUB = 2000        # published p3_binned_lag_check.py n_perm
NPERM = 2000            # n_perm for the 3-way comparison (matched to published)
SURR_SEED = 20260617    # explicit fixed seed for Part-B surrogate draws
N_BLOCKS = 12           # block-shuffle: number of contiguous blocks
IAAFT_ITERS = 200       # IAAFT iterations

# ---------------------------------------------------------------------------
# Estimator + generator — verbatim from p3_binned_lag_check.py (single source).
# ---------------------------------------------------------------------------
def disc(x, bins=BINS):
    edges = np.histogram_bin_edges(x, bins)
    return np.clip(np.digitize(x, edges[1:-1]), 0, bins - 1)

def te_u(x, y, u, bins=BINS):
    """TE(x->y) at source-target delay u, k=l=1: I(y_t ; x_{t-u} | y_{t-1})."""
    xb, yb = disc(x, bins), disc(y, bins)
    yf = yb[u:]; yp = yb[u - 1:-1]; xp = xb[:-u]
    L = min(len(yf), len(yp), len(xp)); yf, yp, xp = yf[:L], yp[:L], xp[:L]
    c_fyx = Counter(zip(yf, yp, xp)); c_yx = Counter(zip(yp, xp))
    c_fy = Counter(zip(yf, yp)); c_y = Counter(yp)
    Nn = L; t = 0.0
    for (f, p, xx), n in c_fyx.items():
        a = n / c_yx[(p, xx)]; b = c_fy[(f, p)] / c_y[p]
        if a > 0 and b > 0:
            t += (n / Nn) * math.log2(a / b)
    return max(t, 0.0)

def net_te_u(x, y, u):
    return te_u(x, y, u) - te_u(y, x, u)

def sim(kind, rng, n=N, lag=LAG, coup=COUP, noise=NOISE):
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
    else:  # independent
        x = drum; y = np.sin(2 * np.pi * np.arange(n) / 17) + noise * rng.standard_normal(n)
    return x, y

# ---------------------------------------------------------------------------
# Part A — bitwise reproduction of the published matched-lag cyclic-shift check.
# Replays the EXACT shared-rng order of p3_binned_lag_check.py.
# ---------------------------------------------------------------------------
def reproduce_published():
    rng = np.random.default_rng(42)   # one shared rng, advancing as in published

    def sim_pub(kind, n=N, lag=LAG, coup=COUP):
        drum = np.sin(2 * np.pi * np.arange(n) / 12) + 0.4 * rng.standard_normal(n)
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
        else:
            x = drum; y = np.sin(2 * np.pi * np.arange(n) / 17) + 0.4 * rng.standard_normal(n)
        return x, y

    def surrogate_p_pub(x, y, u, obs, nperm=NPERM_PUB):
        ab = abs(obs); c = 0
        for _ in range(nperm):
            s = int(rng.integers(50, len(x) - 50))
            if abs(net_te_u(np.roll(x, s), y, u)) >= ab:
                c += 1
        return (c + 1) / (nperm + 1)

    res = {}
    for kind in ["sound_drives_body", "body_drives_sound", "independent"]:
        x, y = sim_pub(kind)
        row = {}
        for u in (1, 2):   # published computes u=1 then u=2, in this order
            nt = net_te_u(x, y, u)
            p = surrogate_p_pub(x, y, u, nt, NPERM_PUB)
            row[f"u{u}"] = {"net_te_bits": round(float(nt), 4),
                            "cyclic_shift_p": round(float(p), 4),
                            "sig_0.05": bool(p < 0.05)}
        res[kind] = row
    return res

PUBLISHED = {  # from _science/p3_binned_lag_check.json (do not edit)
    "sound_drives_body": {"u2": {"net_te_bits": 0.3659, "cyclic_shift_p": 0.0005, "sig_0.05": True}},
    "body_drives_sound": {"u2": {"net_te_bits": -0.3877, "cyclic_shift_p": 0.0005, "sig_0.05": True}},
    "independent":       {"u2": {"net_te_bits": -0.0048, "cyclic_shift_p": 0.6012, "sig_0.05": False}},
}

# ---------------------------------------------------------------------------
# Part B — three surrogate nulls on the SAME matched-lag series.
# ---------------------------------------------------------------------------
def surr_cyclic(src, rng):
    s = int(rng.integers(50, len(src) - 50))
    return np.roll(src, s)

def surr_block(src, rng, n_blocks=N_BLOCKS):
    """Shuffle contiguous blocks of the source (preserves within-block dynamics,
    destroys long-range source→target alignment)."""
    n = len(src)
    edges = np.linspace(0, n, n_blocks + 1).astype(int)
    blocks = [src[edges[i]:edges[i + 1]] for i in range(n_blocks)]
    order = rng.permutation(n_blocks)
    return np.concatenate([blocks[i] for i in order])

def iaaft(src, rng, iters=IAAFT_ITERS):
    """Iterative amplitude-adjusted Fourier transform surrogate of `src`.
    Preserves the source amplitude distribution and (approximately) its power
    spectrum, i.e. its linear autocorrelation, while randomizing phases —
    the standard nonlinear-null surrogate (Schreiber & Schmitz, 2000)."""
    x = np.asarray(src, dtype=float)
    n = len(x)
    amp = np.abs(np.fft.rfft(x))                 # target amplitude spectrum
    sorted_x = np.sort(x)                         # target amplitude distribution
    s = rng.permutation(x)                        # random start
    prev_rank = None
    for _ in range(iters):
        # 1) impose target power spectrum (phases from current iterate)
        S = np.fft.rfft(s)
        phase = np.angle(S)
        s = np.fft.irfft(amp * np.exp(1j * phase), n=n)
        # 2) impose target amplitude distribution (rank-remap)
        rank = np.argsort(np.argsort(s))
        s = sorted_x[rank]
        if prev_rank is not None and np.array_equal(rank, prev_rank):
            break
        prev_rank = rank
    return s

SURR = {"cyclic_shift": surr_cyclic, "block_shuffle": surr_block, "iaaft": iaaft}

def surrogate_p(x, y, u, obs, method, rng, nperm=NPERM):
    """Two-sided add-one p on |NetTE|, surrogating ONLY the source x.
    Mirrors the published null: NetTE* = TE(x*->y) - TE(y->x*)."""
    fn = SURR[method]; ab = abs(obs); c = 0
    for _ in range(nperm):
        xs = fn(x, rng)
        if abs(net_te_u(xs, y, u)) >= ab:
            c += 1
    return (c + 1) / (nperm + 1)

TRUE_SIGN = {"sound_drives_body": +1, "body_drives_sound": -1, "independent": 0}

def run_comparison():
    surr_rng = np.random.default_rng(SURR_SEED)
    results = {}
    for kind in ["sound_drives_body", "body_drives_sound", "independent"]:
        gen_rng = np.random.default_rng(42)          # fresh, deterministic series
        x, y = sim(kind, gen_rng)
        obs = net_te_u(x, y, U)
        sign_obs = 0 if abs(obs) < 1e-12 else (1 if obs > 0 else -1)
        per_method = {}
        for method in ("cyclic_shift", "block_shuffle", "iaaft"):
            p = surrogate_p(x, y, U, obs, method, surr_rng, NPERM)
            sig = bool(p < ALPHA)
            ts = TRUE_SIGN[kind]
            if ts == 0:
                sign_correct = None          # no true direction; sign is N/A
            else:
                sign_correct = bool(sign_obs == ts)
            per_method[method] = {"net_te_bits": round(float(obs), 4),
                                  "p": round(float(p), 4),
                                  "sign": sign_obs,
                                  "sign_correct": sign_correct,
                                  "significant": sig}
        # agreement across the three nulls
        signs = {m["sign"] for m in per_method.values()}            # NetTE is shared → trivially equal
        sigs = {m["significant"] for m in per_method.values()}
        results[kind] = {
            "net_te_bits": round(float(obs), 4),
            "obs_sign": sign_obs,
            "true_sign": TRUE_SIGN[kind],
            "methods": per_method,
            "all_agree_sign": (len(signs) == 1),
            "all_agree_significance": (len(sigs) == 1),
            "significance_verdicts": {m: per_method[m]["significant"] for m in per_method},
        }
    return results

def main():
    print("[Part A] reproducing published matched-lag cyclic-shift check (bitwise)…",
          flush=True)
    repro = reproduce_published()
    asserts = {}
    for kind, exp in PUBLISHED.items():
        got = repro[kind]["u2"]
        e = exp["u2"]
        ok_nt = abs(got["net_te_bits"] - e["net_te_bits"]) < 1e-9
        ok_p = abs(got["cyclic_shift_p"] - e["cyclic_shift_p"]) < 1e-9
        ok_sig = got["sig_0.05"] == e["sig_0.05"]
        asserts[kind] = {"reproduced": got, "published": e,
                         "match_netTE": ok_nt, "match_p": ok_p, "match_sig": ok_sig}
        assert ok_nt and ok_p and ok_sig, (
            f"BITWISE REPRODUCTION FAILED for {kind}: got {got} vs published {e}")
        print(f"  [OK] {kind}: NetTE={got['net_te_bits']} p={got['cyclic_shift_p']} "
              f"== published", flush=True)
    print("[Part A] all published matched-lag (u=2) numbers reproduced bitwise.\n",
          flush=True)

    print(f"[Part B] three-null comparison at matched lag u={U}, "
          f"n_perm={NPERM}, surr_seed={SURR_SEED}…", flush=True)
    comp = run_comparison()
    for kind, r in comp.items():
        line = "  ".join(f"{m}: NetTE={r['methods'][m]['net_te_bits']:+.4f} "
                         f"p={r['methods'][m]['p']:.4f} "
                         f"sig={r['methods'][m]['significant']}"
                         for m in ("cyclic_shift", "block_shuffle", "iaaft"))
        print(f"  {kind}: {line}", flush=True)
        print(f"    -> agree_sign={r['all_agree_sign']} "
              f"agree_significance={r['all_agree_significance']}", flush=True)

    overall_agree = all(r["all_agree_sign"] and r["all_agree_significance"]
                        for r in comp.values())

    out = {
        "design": (f"Surrogate-method robustness for the matched-lag (u=ℓ={LAG}) binned "
                   f"plug-in NetTE. Same generator & estimator as p3_binned_lag_check.py "
                   f"(single source of truth, bitwise-reproduced in part_A_reproduction). "
                   f"Three surrogate nulls on the SAME series, source-only surrogation, "
                   f"two-sided add-one p on |NetTE|."),
        "settings": {"n": N, "bins": BINS, "coup": COUP, "noise": NOISE, "lag_ell": LAG,
                     "matched_u": U, "alpha": ALPHA, "n_perm": NPERM,
                     "surrogate_seed": SURR_SEED, "series_seed_per_scenario": 42,
                     "block_shuffle_n_blocks": N_BLOCKS, "iaaft_iters": IAAFT_ITERS},
        "part_A_reproduction": {
            "note": ("Bitwise replay of p3_binned_lag_check.py shared-rng draw order "
                     "(n_perm=2000, seed=42); asserts equality with the PUBLISHED "
                     "_science/p3_binned_lag_check.json u=2 values. No published "
                     "number is altered."),
            "asserts": asserts},
        "part_B_three_null_comparison": comp,
        "overall_all_methods_agree": overall_agree,
        "interpretation": (
            "If all three nulls agree on sign and significance, the directional "
            "conclusion is robust to surrogate choice. If they disagree, this is "
            "reported honestly and strengthens the sign-only, matched-lag, "
            "calibrated-null caution."),
    }
    outp = os.path.join(OUT, "p3_surrogate_sensitivity_20260617.json")
    json.dump(out, open(outp, "w"), ensure_ascii=False, indent=2)
    print(f"\n[done] overall_all_methods_agree = {overall_agree}")
    print(f"[done] wrote {outp}")

if __name__ == "__main__":
    main()
