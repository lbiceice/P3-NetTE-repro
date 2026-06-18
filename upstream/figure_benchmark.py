#!/usr/bin/env python3
"""
Figure 2 for Paper3 REV1: reduced sensitivity benchmark of the binned plug-in
NetTE estimator. Reads benchmark_te_reduced.json (produced by benchmark_te_reduced.py)
and plots sign accuracy, power, and type-I error as functions of coupling and n.
No hand-edited numbers; everything is read from the JSON.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({
    "font.family":"DejaVu Sans",
    "font.size":7,
    "axes.spines.top":False,
    "axes.spines.right":False,
    "axes.linewidth":0.7,
    "xtick.major.width":0.7,
    "ytick.major.width":0.7,
    "xtick.major.size":2.5,
    "ytick.major.size":2.5,
    "pdf.fonttype":42,
    "ps.fonttype":42,
})

OUT = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(OUT, "benchmark_te_reduced.json")))
rows = d["rows"]

def cellmean(filt, key):
    vals = [r[key] for r in rows if filt(r) and r[key] is not None]
    return float(np.mean(vals)) if vals else np.nan

ns = sorted({r["n"] for r in rows})
coups = sorted({r["coup"] for r in rows})
coups_pos = [c for c in coups if c > 0]

fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.35), dpi=300)
palette = ["#0072B2", "#D55E00", "#009E73"]

# (A) sign accuracy vs coupling, by n  (coupled cells only)
for idx, n in enumerate(ns):
    y = [cellmean(lambda r, n=n, c=c: r["n"] == n and r["coup"] == c and not r["true_null"],
                  "sign_accuracy") for c in coups_pos]
    ax[0].plot(coups_pos, y, marker="o", ms=3.2, lw=1.0, color=palette[idx % len(palette)], label=f"n={n}")
ax[0].set_xlabel("coupling c"); ax[0].set_ylabel("sign accuracy")
ax[0].set_title("Sign accuracy",fontsize=8,pad=4); ax[0].set_ylim(-0.05, 1.05)

# (B) power vs coupling, by n
for idx, n in enumerate(ns):
    y = [cellmean(lambda r, n=n, c=c: r["n"] == n and r["coup"] == c and not r["true_null"],
                  "power") for c in coups_pos]
    ax[1].plot(coups_pos, y, marker="s", ms=3.2, lw=1.0, color=palette[idx % len(palette)], label=f"n={n}")
ax[1].axhline(d["alpha"], color="#777777", ls="--", lw=.7)
ax[1].set_xlabel("coupling c"); ax[1].set_ylabel("power")
ax[1].set_title("Power",fontsize=8,pad=4); ax[1].set_ylim(-0.05, 1.05)

# (C) type-I error (independent scenario) vs n, by bins
binset = sorted({r["bins"] for r in rows})
for idx, b in enumerate(binset):
    y = [cellmean(lambda r, n=n, b=b: r["n"] == n and r["bins"] == b,
                  "type_I_error_independent") for n in ns]
    ax[2].plot(ns, y, marker="^", ms=3.2, lw=1.0, color=palette[idx % len(palette)], label=f"bins={b}")
ax[2].axhline(d["alpha"], color="#777777", ls="--", lw=.7)
ax[2].set_xscale("log"); ax[2].set_xlabel("n (log)"); ax[2].set_ylabel("type-I error")
ax[2].set_title("False-positive rate",fontsize=8,pad=4); ax[2].set_ylim(-0.02, max(0.2, ax[2].get_ylim()[1]))

for i,a in enumerate(ax):
    a.text(-0.17,1.10,chr(ord("a")+i),transform=a.transAxes,fontsize=9,fontweight="bold",ha="left",va="top")
    a.grid(axis="y",color="#e6e6e6",linewidth=0.45,alpha=0.9)
    a.set_axisbelow(True)
    a.tick_params(labelsize=7)
handles0, labels0 = ax[0].get_legend_handles_labels()
handles2, labels2 = ax[2].get_legend_handles_labels()
fig.legend(handles0, labels0, loc="upper center", ncol=3, frameon=False, fontsize=6.5, bbox_to_anchor=(0.31,1.05), title="sample size", title_fontsize=6.5)
fig.legend(handles2, labels2, loc="upper center", ncol=3, frameon=False, fontsize=6.5, bbox_to_anchor=(0.81,1.05), title="bins", title_fontsize=6.5)
fig.tight_layout(rect=[0, 0, 1, 0.94], w_pad=1.2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(os.path.join(OUT, f"figure_benchmark.{ext}"), dpi=300, bbox_inches="tight")
print(">>> wrote figure_benchmark.png/pdf/svg")
