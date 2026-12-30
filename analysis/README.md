# Reproduce Window Selection

Start in this directory, `analysis/`. Run each mode in a fresh checkout or copy of this directory. The scripts write to `results/`, `figures/` and, when rebuilding, `data/`. Existing generated files with the same names are replaced. The versioned [reference tables](reference/) are read only. The CLI does not download participant data or send results anywhere.

## Choose a starting point

| Aim | Command | Required input |
|---|---|---|
| Check the package in seconds | `Rscript --vanilla ../examples/paired_windows.R` | Installed windowaudit 0.1.1 |
| Simulations and Figure 1 | `Rscript --vanilla run.R --synthetic` | No empirical data |
| MIBI, IMC and Figure 3 | `Rscript --vanilla run.R --protein /path/to/cell_positions_data /path/to/SingleCells.csv` | Two [external sources](DATA.md#protein-imaging) |
| Study tables and all figures | `Rscript --vanilla run.R --study` | Complete local derived inputs including the window matrix |
| Rebuild the Visium windows and repeat the study | `Rscript --vanilla run.R --rebuild` | Same local inputs, with reduced spot matrices in place of a precomputed window matrix |

The last two commands require files that are **not bundled in this repository**. The original study scripts implement the estimators independently. They call windowaudit 0.1.1 for numerical verification in `tests/package_fit.R`. The new separation checks are compared separately so the versioned primary results stay identifiable.

## Dependencies

R 4.1 or later is required for the package. Validation used R 4.5.2. Install the R dependencies once. For the full local replay and package comparisons, install the tagged package from the repository root using `R CMD INSTALL .`.

```r
install.packages(c("data.table", "R.utils", "RANN", "lpSolve"))
stopifnot(requireNamespace("Matrix", quietly = TRUE))
```

The simulation mode uses **data.table** and **R.utils**. Protein-image extraction additionally uses **RANN**. The full replay additionally needs **Matrix** and **windowaudit**. The plotting script was tested with Python 3.12. Create a separate Python environment and install the pinned versions.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
```

## Figure 1

```sh
Rscript --vanilla run.R --synthetic
python3 plot/plates.py 1
```

The script simulates 1,000 sections of 400 independent windows in each of 11 scenarios. It checks the exact expected shares, 55 model summaries and 33 rank summaries. In the reference scenario, the true allocation OR is 1. Median estimates are 0.993 for either-side detection, 1.242 for S detection and 0.800 for E detection. The fixed-seed package example in the root README is a separate demonstration.

## Figure 3

Obtain both source tables as specified in [DATA.md](DATA.md). The following shell variables should point to a directory containing 40 CSV files and one uncompressed IMC file.

```sh
Rscript --vanilla run.R --protein "$MIBI_DIR" "$IMC_CSV"
python3 plot/plates.py 3
Rscript --vanilla tests/version_compare.R --protein-only
```

This rebuild assigns cell coordinates to grids, constructs tissue masks, fits per-image and pooled models and runs 1,999 patient bootstrap replicates for each pooled comparison. The final command needs the installed R package and creates two aggregate version-comparison files. Expect 19 MIBI patients and 107 IMC patients for the principal rank comparison. The models in Figure 3C use only estimable matched regressions. See [version comparison](VALIDATION.md).

## Full replay from separately held derived inputs

```sh
Rscript --vanilla run.R --rebuild
python3 plot/plates.py
Rscript --vanilla tests/version_compare.R
```

This path reconstructs 65,559 structural windows from 120 reduced Visium matrices, analyzes the imaging intervals, repeated splits, source sensitivities and predictor comparisons, then tests key estimates against the package. It does not recover raw sequencing, image segmentation or initial cell annotations. The source-side sensitivity analysis and exploratory single-cell imaging checks cover additional questions outside the manuscript's main claims.

## Reading the output

* `reference/median_intervals.csv` contains central order-statistic intervals. Select `analysis=rank` and `stat=gap` for SP minus EP. Select `analysis=logit` and `stat=gap` for the difference in log odds ratios. A patient median contrast can differ from a difference between medians.
* `reference/split_summary.csv` and `balanced_summary.csv` distinguish same-half and complementary-half selection. At least 160 of 200 complete repetitions are required per patient.
* `reference/eligibility.csv` records the denominators. The primary imaging analysis uses image-level regressions and equal-weight patients. `pooled_sensitivity.csv` instead estimates an information-weighted common slope with image-specific intercepts.
* `reference/version_comparison.csv` and `version_patient_summary.csv` distinguish single-coefficient availability from the number of complete matched patients. The same observations can contribute to different geometry checks. Do not add these counts.
* Numerical tests compare the fixed study summaries to regenerated values at a tolerance of 1e-6. Different languages, libraries and operating systems may change PDF bytes or very small rounding terms. Retain the published reference files when evaluating differences.
