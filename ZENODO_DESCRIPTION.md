# Zenodo deposit — ready-to-paste

## Title
A Directional Ritual Coupling Index via Net Transfer Entropy: code and fixed-seed reproducibility package

## Authors
Bingbing Liang (single author)

## Upload type
Software (with associated dataset of result files and figures)

## Description (≈150 words — paste into the Zenodo "Description" box)
This package reproduces every result in the methods proof-of-concept "A
directional Ritual Coupling Index based on net transfer entropy" (target:
Entropy, MDPI). It upgrades a symmetric coupling measure (mutual information)
to a directional one — net transfer entropy, NetTE = TE(source→target) −
TE(target→source) — and stress-tests it on synthetic ground truth. The central,
reproducible finding is that lag matching is a mandatory preprocessing gate:
when the estimator's source–target delay equals the true coupling lag, a simple
self-built binned plug-in estimator recovers significant directionality
(cyclic-shift p = 0.0005), with power ≈0.75 and near-nominal type-I error;
under a mismatched lag it does not. Field-standard KSG estimators (JIDT, IDTxl)
serve only as a cross-implementation consistency check, and an independent
coupled-Hénon-map benchmark addresses circular-validation. Includes all scripts,
fixed-seed result files (seed = 42), figures, and a reproduction guide. No field
data; methods only.

## Keywords
transfer entropy; net transfer entropy; directional information flow; mutual
information; ritual coupling index; surrogate significance; cyclic-shift null;
lag matching; KSG estimator; JIDT; IDTxl; coupled Hénon map; computational
ethnography; intangible cultural heritage; reproducibility

## License (recommended dual licensing)
- **Code** (scripts/, upstream/, figure generators): **MIT** (see `LICENSE`).
- **Data & figures** (results/ JSON·CSV·log, figures/ PNG): **CC BY 4.0**.
- Third-party estimators (JIDT, IDTxl) are GPL v3 and are NOT redistributed here;
  they are imported and must be installed separately.

When depositing on Zenodo, select "MIT License" as the primary license and state
the CC BY 4.0 coverage of the data/figures in the Description (as above).

## Related identifiers / version
- Related to the manuscript (add the DOI once the Entropy submission has one).
- Suggested version tag: v1.0.0.

## CITATION.cff metadata
The repository root includes a `CITATION.cff` file with the GitHub repository URL
and the published Zenodo DOI.

```yaml
cff-version: 1.2.0
message: "If you use this software or data, please cite it as below."
title: "A Directional Ritual Coupling Index via Net Transfer Entropy: code and fixed-seed reproducibility package"
type: software
authors:
  - family-names: "Liang"
    given-names: "Bingbing"
version: "1.0.0"
date-released: "2026-06-17"
license: MIT
keywords:
  - transfer entropy
  - net transfer entropy
  - directional information flow
  - surrogate significance
  - lag matching
  - reproducibility
repository-code: "https://github.com/lbiceice/P3-NetTE-repro"
doi: "10.5281/zenodo.20740380"
abstract: >
  Reproducibility package for a methodological proof of concept that upgrades a
  Ritual Coupling Index from symmetric mutual information to directional net
  transfer entropy (NetTE). Demonstrates that lag matching is a mandatory
  preprocessing gate for directional NetTE, with a self-built binned plug-in
  estimator, surrogate-based significance tests, a cross-tool KSG consistency
  check (JIDT, IDTxl), and an independent coupled-Hénon-map benchmark. Includes
  all scripts, fixed-seed (seed=42) result files, and figures.
```
