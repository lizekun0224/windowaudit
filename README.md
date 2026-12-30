# windowaudit

**Audit one-sided selection in paired spatial windows.** [中文说明](README.zh-CN.md) · [English manuscript](manuscript/Window_Selection_EN.pdf) · [中文稿](manuscript/Window_Selection_CN.pdf) · [Reproduce the figures](analysis/README.md)

A window with epithelial signal alone has a defined epithelial share of one. Requiring a positive stromal count removes it. At low counts, this choice can change the estimated association between an immune marker and a tissue score even if the underlying allocation is constant.

The R package separates total abundance from relative allocation, reverses the required side of detection and compares estimates within patients. It also provides count splitting and a conditional binomial sensitivity analysis.

[![Figure 1. The same two signals yield different expected epithelial shares under three selection rules.](docs/selection.png)](manuscript/figures/Figure_1.pdf)

**A two-count example.** With equal side probabilities, the expected epithelial share is 1/2 under either-side detection, 1/3 after requiring a stromal signal and 2/3 after requiring an epithelial signal. [Full figure and simulation results](manuscript/figures/Figure_1.pdf)

## Install version 0.1.1

Use R 4.1 or newer. The only additional package required at runtime is **lpSolve**.

```r
install.packages(c("lpSolve", "remotes"))
remotes::install_github("lizekun0224/windowaudit", ref = "v0.1.1", upgrade = "never")
```

Alternatively, download [the R source archive](https://github.com/lizekun0224/windowaudit/releases/download/v0.1.1/windowaudit_0.1.1.tar.gz) and run `R CMD INSTALL windowaudit_0.1.1.tar.gz` after installing **lpSolve**. From a checkout, use `R CMD INSTALL .`.

## Try the diagnostic

```r
library(windowaudit)
expected_share(2, p = 0.5)

set.seed(701)
score <- rnorm(2500)
n <- rpois(length(score), 2 * 1.5^score)
E <- rbinom(length(n), n, 0.5)
S <- n - E
area <- rep(1, length(n))
audit_window(E, S, area, area, score)
```

The score changes total abundance in this simulation. Allocation stays at 0.5 by design. The fixed-seed example gives these results, rounded to three decimals.

| Eligibility for allocation | Included windows | Partial rank correlation | Allocation OR | Total rate ratio |
|---|---:|---:|---:|---:|
| A, either side detected | 2,124 | −0.015 | 0.986 | 1.509 |
| SP, S detected | 1,590 | 0.244 | 1.234 | 1.509 |
| EP, E detected | 1,604 | −0.240 | 0.827 | 1.509 |

The total rate ratio is fitted once on **all 2,500 windows**, including double zeros. The allocation odds ratio compares E with S per one standard deviation of the score. The primary allocation analysis uses A. SP and EP diagnose sensitivity to selection. A change of sign cannot establish cell migration or a biological mechanism.

Run `Rscript --vanilla examples/paired_windows.R` from a checkout for the complete example, including a conditional fit, complementary count splits and patient summaries.

## Apply it to tissue

1. Define windows from tissue structure before inspecting target counts. Pass unfiltered count pairs and positive side-specific areas or library sizes.
2. Use `audit_window()` for each section. The Poisson abundance offset is `log(exposure_E + exposure_S)`. The grouped binomial allocation offset is `log(exposure_E / exposure_S)`. Keep controls fixed across rules.
3. Use `audit_patients()` for paired section estimates on a common scale. Use log odds ratios when analyzing model coefficients. Multiple sections are averaged within a patient before calculating the median patient contrast.
4. For overlapping windows use `split_diagnostic()` on the original spot counts. It draws a split once per spot and then aggregates the windows. Treat estimates under complementary selection as sensitivity checks.
5. Report attrition. The 0.1.1 regression checks can return `NA` for separated fits. The conditional likelihood assumes a correctly specified binomial model. It cannot remove all sources of selection or confounding.

## Study materials

* **Window Selection Project.** *One-sided detection filters can distort estimates of immune cell distribution in breast cancer*. Working manuscript in [English](manuscript/Window_Selection_EN.docx) and [Chinese](manuscript/Window_Selection_CN.docx). The two files describe the same study.
* [Analysis guide](analysis/README.md) covers the synthetic simulations, protein-imaging rebuild and full local replay. [Input sources](analysis/DATA.md) list the accession numbers and the files that must be obtained separately.
* [Version comparison](analysis/VALIDATION.md) quantifies changes from the original study calculations. The principal Visium results were reproduced. The IMC regression sensitivity analysis loses one evaluable patient under the primary geometry in version 0.1.1.
* [Study declarations](DECLARATIONS.md) cover ethics, consent, authorship, funding, interests, data access and AI assistance. Personal disclosures are pending. This is a working manuscript with no claim of journal acceptance.

## Citation, contact and licensing

Use `citation("windowaudit")` or [CITATION.cff](CITATION.cff) for the software and cite the original data providers when reusing their work. Report software issues through [GitHub Issues](https://github.com/lizekun0224/windowaudit/issues). Please submit synthetic examples and omit any patient information.

The R package and original analysis code use [GNU GPL version 3](LICENSE). [NOTICE.md](NOTICE.md) distinguishes software, manuscript, figures and third-party inputs. The repository excludes individual-level data and original tissue images.
