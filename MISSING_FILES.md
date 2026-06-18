# Missing / relocated artifact audit — P3 NetTE reproducibility package

This file records the cross-check between the filenames referenced in the
manuscript (`P3_Fujian_EN_译稿.md`, §5 reproducibility paragraph + figure
captions + footnote) and the files actually located on disk.

## Result summary

**No referenced artifact is missing.** Every file the manuscript names was
located and copied into this package. However, several referenced files did
NOT live in the manuscript workspace `_science/` directory — they live in two
external locations and were copied in (read-only `cp`, originals untouched).
This is itself a reproducibility caveat (see README §"Caveats"): the manuscript
implies a single self-contained artifact set, but the pipeline actually spans
three directories on the author's machine.

## Per-file resolution

| Referenced name | Manuscript role | Found at | Copied into package as |
|---|---|---|---|
| `te_validation_v2.py` | main reliability-check script (Table 1, Fig 1) | external vol `…/P3_directional_rci/` | `upstream/te_validation_v2.py` |
| `te_validation_v2.json` | main-setting result file | same | `results/te_validation_v2.json` |
| `benchmark_te.py` | benchmark skeleton / **imported module** (`B.sim/disc/te/net_te/surrogate_net_p`) | same | `upstream/benchmark_te.py` |
| `benchmark_te_reduced.py` | reduced-grid runner | same | `upstream/benchmark_te_reduced.py` |
| `benchmark_te_reduced.json` | reduced-benchmark result (Table 2, Fig 2) | same | `results/benchmark_te_reduced.json` |
| `figure_te_validation.png` | Figure 1 image | same | `figures/figure_te_validation.png` (== `Fig1_te_validation.png`) |
| `figure_benchmark.py` | Figure 2 generation script | same | `upstream/figure_benchmark.py` |
| `figure_benchmark.png` | Figure 2 image (caption names `figure_benchmark.png`) | same | `figures/figure_benchmark.png` (== `Fig2_benchmark.png`) |
| `P3_jidt_validation_script_20260603.py` | **imported module** for JIDT KSG generator+estimator | `/Users/vincent/Documents/顶刊论文工作流搭建/` | `upstream/P3_jidt_validation_script_20260603.py` |
| `p3_cross_tool_known_direction_results_20260602.csv` | cross-tool binned vs KSG values (§4.7 footnote) | external vol `…/永乐宫衍生论文_总览红线资产/P3_cross_tool_known_direction_benchmark_20260602/` | `results/p3_cross_tool_known_direction_results_20260602.csv` |

## NOT referenced by the manuscript, therefore NOT fabricated

- `figure_te_validation.py` — the manuscript names only the **image**
  `figure_te_validation.png` and the **script** `figure_benchmark.py`; it does
  NOT name a `figure_te_validation.py`. (A generator script for Fig 1 does exist
  in the upstream directory family but was not enumerated in §5; not packaged to
  avoid over-claiming. Nothing was invented.)

## Source-path dependencies the author MUST fix before upload (HARD)

The packaged scripts contain **absolute, machine-local paths** that will break
on any other machine / on Zenodo download:

1. `scripts/p3_benchmark_u2_rerun.py`, `p3_matched_lag_benchmark.py`,
   `p3_henon_external_benchmark.py`, `p3_ksg_nperm300.py` do
   `sys.path.insert(0, "/Volumes/小满/期刊投稿/…/P3_directional_rci")` (or an env
   fallback) to `import benchmark_te`. In this package `benchmark_te.py` is in
   `upstream/`, so a reproducer must instead run from a directory where
   `benchmark_te.py` is importable (see README "How to reproduce").
2. `scripts/p3_jidt_significance.py` does
   `sys.path.insert(0, "/Users/vincent/Documents/顶刊论文工作流搭建")` to
   `import P3_jidt_validation_script_20260603`. That module is now in `upstream/`.
3. Several scripts hard-code the output dir
   `/Users/vincent/Desktop/中文母稿_一区_20260614/_science`.

These paths are left **unchanged** (the task forbids editing original science
files; the upstream copies are verbatim too). They are documented here and in
the README so the author can either (a) edit them before upload, or (b) ship
this MISSING_FILES.md + README as the authoritative "how to wire it up" note.
