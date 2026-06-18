# P3 — Directional Ritual Coupling Index via Net Transfer Entropy (NetTE): reproducibility package

Repository: https://github.com/lbiceice/P3-NetTE-repro  
Archived release: https://doi.org/10.5281/zenodo.20740380

This archive accompanies the methods proof-of-concept manuscript *"A directional
Ritual Coupling Index based on net transfer entropy"* (target journal: *Entropy*,
MDPI). It contains the code, fixed-seed result files, and figures behind every
number in the manuscript's Results section.

## What this package is

A **methodological** proof of concept. It defines a *directional* Ritual Coupling
Index as the net transfer entropy NetTE = TE(S→B) − TE(B→S), and stress-tests
the estimator on synthetic ground truth. It is NOT an empirical study of any
ritual; no field data are included.

## Core claim

**Lag matching is a mandatory preprocessing gate for directional NetTE.** The
estimator's source–target delay `u` must equal the data-generating coupling lag
`ℓ`. When `u ≠ ℓ` (here `u = 1` while `ℓ = 2`), directionality is statistically
non-significant and power is low (≈0.49) — this was previously misdiagnosed as a
weakness of the binned plug-in estimator. Once the lag is matched (`u = ℓ = 2`),
**the same simple binned plug-in estimator** recovers significant directionality
(coupled cyclic-shift p = 0.0005; correctly non-significant on the true null),
power rises to ≈0.75, sign accuracy to 0.93, and type-I error stays ≈0.05. We
therefore **retract** the earlier "the binned estimator is the weak link, must be
bridged by KSG" conclusion: what governs directional significance is lag
matching, not estimator family. Field-standard KSG estimators (JIDT, IDTxl) are
used only as a **cross-implementation consistency check at the matched lag**, not
as evidence of estimator superiority; on the true null they can over-reject under
a fixed dead zone (JIDT p = 0.0332), reinforcing "read the sign, leave
significance to a calibrated surrogate test."

## Estimators: self-built vs field-standard (honest labelling)

| Estimator | Provenance | Role |
|---|---|---|
| Binned plug-in TE / NetTE (`te`, `te_u`, `net_te` in `benchmark_te.py`) | **self-built** (this study) | primary directional statistic; the core claim is about *this* estimator |
| Cyclic-shift / block-shuffle / IAAFT surrogate null | **self-built** | significance test |
| JIDT `TransferEntropyCalculatorKraskov` (KSG) | **field-standard** (JIDT, Lizier; GPL) | cross-tool check only |
| IDTxl `PythonKraskovCMI` (KSG) | **field-standard** (IDTxl v1.6.0; GPL) | cross-tool check only |
| Granger / cross-correlation baselines (cross-tool CSV) | field-standard comparators | baseline comparability only |

## File inventory

### `scripts/` — analysis scripts authored for this study (the `_science/p3_*` set)
| File | One-line description |
|---|---|
| `p3_binned_lag_check.py` | Core lag-matching demo: binned NetTE at u=1 vs u=2 on the same seed-42 series, each with a cyclic-shift test (n_perm=2000). Establishes the central claim. |
| `p3_matched_lag_benchmark.py` | Re-runs the reduced sensitivity grid with a tunable source delay `te_u`; reports power/type-I separately for u=1 vs u=ℓ. Asserts `te_u(u=1)==benchmark_te.te` bitwise. |
| `p3_benchmark_u2_rerun.py` | Higher-fidelity (30 seeds / n_perm=300) re-aggregation of the reduced grid at u=1 vs u=2, reusing `benchmark_te`. |
| `p3_henon_external_benchmark.py` | Independent-system validation: same binned NetTE + surrogate on the community-standard unidirectionally coupled Hénon map (not self-designed); 18 coupling cells. |
| `p3_ksg_nperm300.py` | Direct IDTxl `PythonKraskovCMI` KSG audit at the matched lag (n_perm=300), to rule out a binning artefact. |
| `p3_jidt_significance.py` | JIDT KSG cyclic-shift significance (n_perm=300) at u=2; reuses generator+estimator from `P3_jidt_validation_script_20260603.py`. Requires Java. |
| `p3_surrogate_sensitivity_20260617.py` | Surrogate-method robustness: cyclic-shift vs block-shuffle vs IAAFT nulls at the matched lag; reproduces the published cyclic-shift numbers bitwise. (Not cited by name in the manuscript; supports §3.3.3.) |

### `upstream/` — modules the scripts import / manuscript names directly (copied verbatim from the author's other working dirs)
| File | One-line description |
|---|---|
| `benchmark_te.py` | **Single source of truth** for the synthetic generator (`sim`), discretiser (`disc`), binned TE (`te`), NetTE (`net_te`), surrogate p (`surrogate_net_p`). Imported by most `scripts/`. |
| `benchmark_te_reduced.py` | Reduced-grid sensitivity runner (produces `benchmark_te_reduced.json` → Table 2 / Fig 2). |
| `te_validation_v2.py` | Main reliability-check script (produces `te_validation_v2.json` → Table 1 / Fig 1) at the main setting u=1. |
| `figure_benchmark.py` | Generates `figure_benchmark.png` (Figure 2) from `benchmark_te_reduced.json`. |
| `P3_jidt_validation_script_20260603.py` | JIDT JVM bootstrap + KSG TE wrapper + shared generator; imported by `p3_jidt_significance.py`. Requires Java + infodynamics.jar. |

### `results/` — fixed-seed result files (machine-written; no value manually edited)
| File | Produced by | Feeds manuscript |
|---|---|---|
| `te_validation_v2.json` | `te_validation_v2.py` (seed=42) | Table 1; Fig 1 |
| `benchmark_te_reduced.json` | `benchmark_te_reduced.py` | Table 2; Fig 2 (A/B/C) |
| `p3_binned_lag_check.json` | `p3_binned_lag_check.py` | §4.7 key-correction numbers (u=2 p=0.0005) |
| `p3_matched_lag_benchmark.json` (+`.log`) | `p3_matched_lag_benchmark.py` | §4.5 matched-lag power 0.49→0.75, type-I ≈0.05 |
| `p3_benchmark_u2_rerun.json` | `p3_benchmark_u2_rerun.py` | §4.5 self-consistency re-aggregation |
| `p3_henon_external_benchmark.json` (+`.log`) | `p3_henon_external_benchmark.py` | §4.6 Hénon: 18 cells, 100% sign+sig |
| `p3_ksg_nperm300.json`, `p3_ksg_nperm300.md` | `p3_ksg_nperm300.py` | §4.7 IDTxl KSG p=0.0033 |
| `p3_jidt_significance.json` | `p3_jidt_significance.py` | §4.7 JIDT KSG p=0.0033; true-null over-reject p=0.0332 |
| `p3_cross_tool_known_direction_results_20260602.csv` | `build_p3_cross_tool…` (external) | §4.7 footnote: binned vs KSG vs Granger/xcorr on same series |
| `p3_cross_tool_known_direction_summary_20260602.json` | same | cross-tool method-accuracy summary + local Java/IDTxl state |
| `p3_surrogate_sensitivity_20260617.json` | `p3_surrogate_sensitivity_20260617.py` | §3.3.3 surrogate-null robustness |

### `figures/`
| File | Note |
|---|---|
| `Fig1_te_validation.png` / `figure_te_validation.png` | Figure 1 (byte-identical copies; manuscript embeds `Fig1…`, caption names `figure_te_validation.png`). |
| `Fig2_benchmark.png` / `figure_benchmark.png` | Figure 2 (byte-identical copies). |

### Top-level docs
`README.md`, `MISSING_FILES.md`, `requirements.txt`, `LICENSE`, `ZENODO_DESCRIPTION.md`.

## Script → manuscript Table/Figure map

| Manuscript element | Script(s) | Result file(s) |
|---|---|---|
| Table 1 (main setting, u=1) | `upstream/te_validation_v2.py` | `te_validation_v2.json` |
| Figure 1 | `upstream/te_validation_v2.py` | image `figure_te_validation.png` |
| Table 2 / Figure 2 (reduced sensitivity, u=1) | `upstream/benchmark_te_reduced.py` + `upstream/figure_benchmark.py` | `benchmark_te_reduced.json` |
| §4.5 matched-lag rerun (power 0.49→0.75) | `scripts/p3_matched_lag_benchmark.py`, `scripts/p3_benchmark_u2_rerun.py` | `p3_matched_lag_benchmark.json`, `p3_benchmark_u2_rerun.json` |
| §4.6 Hénon independent-system validation | `scripts/p3_henon_external_benchmark.py` | `p3_henon_external_benchmark.json` |
| §4.7 lag-matching key correction (u=2 p=0.0005) | `scripts/p3_binned_lag_check.py` | `p3_binned_lag_check.json` |
| Table 3 / §4.7 cross-tool KSG check | `scripts/p3_ksg_nperm300.py`, `scripts/p3_jidt_significance.py` | `p3_ksg_nperm300.json`, `p3_jidt_significance.json`, `p3_cross_tool_known_direction_results_20260602.csv` |
| §3.3.3 surrogate-null robustness | `scripts/p3_surrogate_sensitivity_20260617.py` | `p3_surrogate_sensitivity_20260617.json` |

## How to reproduce

Fixed parameters (manuscript): main setting **seed = 42, bins = 8, n = 3000,
n_perm = 300**; reduced benchmark ≥20 seeds/cell; matched-lag rerun 30 seeds/cell,
n_perm = 300. All result files were written by the scripts; no value was edited
by hand.

```bash
# 0. environment
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt          # numpy/scipy/matplotlib/pandas (+ idtxl optional)

# 1. make the self-built modules importable.
#    The scripts `import benchmark_te` and `import P3_jidt_validation_script_20260603`,
#    which now live in upstream/. Easiest: run with upstream/ on PYTHONPATH.
export PYTHONPATH="$PWD/upstream:$PYTHONPATH"

# 2. CORE CLAIM — binned NetTE, lag mismatch vs match (no Java, no IDTxl needed)
python scripts/p3_binned_lag_check.py            # -> u=1 non-sig, u=2 p=0.0005

# 3. main setting (Table 1 / Fig 1) and reduced benchmark (Table 2 / Fig 2)
python upstream/te_validation_v2.py              # -> te_validation_v2.json
python upstream/benchmark_te_reduced.py          # -> benchmark_te_reduced.json
python upstream/figure_benchmark.py              # -> figure_benchmark.png

# 4. matched-lag full grid (power 0.49 -> 0.75)
python scripts/p3_matched_lag_benchmark.py
python scripts/p3_benchmark_u2_rerun.py

# 5. independent-system validation (Hénon) — pure numpy
python scripts/p3_henon_external_benchmark.py

# 6. surrogate-null robustness (needs scipy)
python scripts/p3_surrogate_sensitivity_20260617.py

# 7. cross-tool KSG checks (OPTIONAL)
#    IDTxl branch (pip install idtxl, no Java):
python scripts/p3_ksg_nperm300.py
#    JIDT branch — REQUIRES Java + infodynamics.jar (see requirements.txt):
#      install a JRE, put infodynamics.jar on the classpath, pip install jpype1
python scripts/p3_jidt_significance.py
```

### JIDT / IDTxl dependency note
- **IDTxl** is pip-installable (`pip install idtxl`, pinned v1.6.0 here) and runs
  **without Java** — it uses the pure-Python `PythonKraskovCMI`.
- **JIDT** is **not** pip-only: it needs (a) a Java runtime (this study used Java
  25.0.2), and (b) `infodynamics.jar` from https://github.com/jlizier/jidt on the
  classpath, bridged via `jpype1`. On a machine without Java the JIDT scripts
  cannot run; the archived `p3_jidt_significance.json` was produced on a
  Java-enabled machine. The cross-tool summary records `jidt_status` per run.

## ⚠️ Caveats a reproducer must know (also see MISSING_FILES.md)

1. **Hard-coded absolute paths.** Several scripts `sys.path.insert(...)` a
   machine-local path (`/Volumes/小满/…` or `/Users/vincent/Documents/…`) and
   write outputs to `/Users/vincent/Desktop/中文母稿_一区_20260614/_science`.
   These are left unedited (verbatim archival). Put `upstream/` on `PYTHONPATH`
   (step 1) to satisfy the imports; redirect output dirs as needed.
2. **Self-built generator.** The sound/body toy system AND the Hénon
   implementation are coded in this package. The Hénon map is community-standard
   but still re-implemented here; it only *partially* closes the
   "circular-validation" concern. A fully-blind third-party platform (CauseMe)
   and real field signals remain future work.
3. **Binned magnitude is code-path sensitive** — read the *sign*, not the
   magnitude; leave significance to a calibrated surrogate test. The same series
   gives slightly different binned NetTE magnitudes across the independent code
   paths (Table 1 vs lag-check vs cross-tool CSV) due to binning/surrogate
   bookkeeping; signs agree.
4. **KSG over-rejection on the true null** under a fixed dead zone (JIDT
   p=0.0332). Do not rely on a single estimator or a fixed ε dead zone for the
   true-null verdict.
