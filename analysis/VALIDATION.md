# Reproduction and version checks

The study scripts implement the original estimates. The earlier package used for cross-checking was **windowaudit 0.1.0**. The distribution includes **0.1.1** with additional regression estimability checks. The manuscript preserves the original study results, and Figure 3 reports how the updated check changes the main IMC regression comparison.

## What was rerun

* All 232 entries in the study archive's checksum manifest passed before analysis.
* Rebuilding from 120 reduced spot matrices and derived imaging inputs reproduced the 65,559-window Visium matrix and all 45 numerical output files. Compressed tables were compared after decompression. The original three figure PDFs also matched before preparing the distribution edition. The new Figure 2A uses registered positions and omits the source histology.
* In a separate directory, the simulation-only run reproduced the three reference tables and Figure 1. A separate reconstruction from the NIPMAP coordinates and the Danenberg cell table reproduced five protein-imaging summaries and Figure 3.
* The original package comparison involved 99 later-series Visium section–endpoint records and 200 ordinary plus 200 size-matched splits in the illustrated section. Version 0.1.1 passed both checks. The extended comparison covered all 222 prior-complete Visium section–endpoint records, including those 99. These are counts of tests on sections, not patient counts.
* The distributed package passed `R CMD check --no-manual` and the synthetic example. The R function files, namespace, manual pages and unit tests match the study's 0.1.1 source. Distribution metadata, citation files and release notes were prepared for this repository.

## Comparing the two sets of estimates

All jointly estimable coefficients in the extended comparison agreed within 1e-7 on their original scale. The eligibility counts were unchanged. No Visium or MIBI estimates were lost. In the main IMC setting, two additional one-sided coefficients were set to missing by the new separation check. An image needs all three regression coefficients for a matched contrast. Requiring complete images reduced the usable number from 110 to 109 images and from 106 to 105 patients.

The following contrasts are medians of patient-level differences between **far-required and near-required log odds ratios**. They correspond to Figure 3C. The intervals are conservative 95% order-statistic intervals for the median. Counts can differ from Figure 3B, which reports rank correlations.

| IMC geometry | Original patients | Original median | v0.1.1 patients | v0.1.1 median (95% interval) |
|---|---:|---:|---:|---:|
| 20 µm, 100 µm grid | 106 | 0.134 | 105 | 0.137 (0.093–0.207) |
| 15 µm threshold | 129 | 0.150 | 129 | 0.150 (0.087–0.179) |
| 25 µm threshold | 91 | 0.106 | 90 | 0.107 (0.058–0.255) |
| 80 µm grid | 134 | 0.170 | 134 | 0.170 (0.100–0.248) |
| 50 µm grid shift | 76 | 0.175 | 76 | 0.175 (0.107–0.247) |

The principal IMC rank contrast in Figure 3B remains 0.193 (0.129–0.342) among 107 evaluable patients. The separate pooled model in Figure 3D uses common slopes and different eligibility criteria. It does not call the per-image package estimator.

[Coefficient-level summary](reference/version_comparison.csv) · [Patient-level aggregate comparison](reference/version_patient_summary.csv) · [Comparison script](tests/version_compare.R)

## Scope and environment

These checks evaluate computational reproducibility and sensitivity to estimability. They do not establish a biological mechanism or an independent clinical validation. The extended check covers the C10 comparisons with complete earlier diagnostics in Visium and the CD4 exposure in MIBI and IMC. Additional imaging and source models are outside this package-to-script comparison.

The study replay used R 4.5.2, data.table 1.18.6.1, Matrix 1.7.6, R.utils 2.13.0, RANN 2.6.3 and lpSolve 5.6.23. Figure generation used Python 3.12.14 with pandas 2.2.3, NumPy 2.5.5, ReportLab 4.4.9 and Pillow 13.0.0. See [requirements.txt](requirements.txt). Fixed seeds are in the scripts. The reported results apply to this study design and its conditional eligibility criteria.
