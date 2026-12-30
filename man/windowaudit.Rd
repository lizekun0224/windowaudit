\name{audit_window}
\alias{audit_window}
\alias{audit_patients}
\alias{expected_share}
\alias{conditional_allocation}
\alias{plot_audit}
\title{Assess sensitivity to one-sided detection in paired spatial windows}
\description{
Summarize total abundance and relative allocation separately. Compare the
same anatomical windows under eligibility based on signal on either side, on
the reference side, or on the target side. Compare results across patients.
}
\usage{
audit_window(E, S, exposure_E, exposure_S, score, controls = NULL,
             rank_controls = controls)
audit_patients(patient, A, SP, EP)
expected_share(n, p = 0.5)
conditional_allocation(E, S, exposure_E, exposure_S, score,
                       gate = c("A", "SP", "EP"), standardize = FALSE)
plot_audit(result, ylab = "Partial rank correlation", ...)
}
\arguments{
 \item{E, S}{Vectors of nonnegative integer counts on the target and
 reference sides. Include zero counts on either or both sides.}
 \item{exposure_E, exposure_S}{Positive numeric vectors of corresponding
 areas or library sizes.}
 \item{score}{Finite numeric predictor for all structurally eligible windows.}
 \item{controls, rank_controls}{Optional numeric matrices of controls
 for the count or rank estimates. Do not include an intercept. Use exactly
 one row per window.}
 \item{patient}{One patient identifier per section. Group within cohort.}
 \item{A, SP, EP}{Section-level estimates on the same scale for either
 side positive, S positive and E positive, respectively. For odds ratios
 supply natural logarithms.}
 \item{n}{Vector of positive integers for the binomial example.}
 \item{p}{Raw allocation probability in (0,1), a scalar or one per count.}
 \item{gate}{Rule defining the selected sample. SP conditions on S being
 detected and EP on E being detected. A uses every positive total.}
 \item{standardize}{Scale the score on all supplied rows before applying the gate.}
 \item{result}{An object returned by \code{audit_patients}.}
 \item{ylab}{Axis label.}
 \item{...}{Other graphical arguments to \code{plot}.}
}
\details{
The correlation compares normalized E share with the score, after projection
of ranks on ranked controls and a constant, within the eligible subset.
The abundance model is a Poisson log-rate regression on all windows with
the sum of exposures as offset on the log scale. The allocation model uses
a binomial logit with the log ratio of exposures as offset. Both fit the
standardized score; unestimable coefficients return NA. Results for SP and
EP are deliberately uncorrected diagnostic contrasts. These are not
estimates of cell movement.

The conditional model is a separate calibration for a two-column design
(intercept and score). It accounts for side-specific truncation by dividing
the binomial probability by the probability of satisfying the gate.
For selected data with a total of one there is no information for this
conditional fit. Its standard error assumes independent binomial windows.
It should not be used for patient inference in spatially correlated tissues.
With overdispersion, informative sampling, segmentation errors, or
misspecified offsets the calibration can fail. Retain all structurally
eligible windows whenever available.

Patient summaries use equally weighted averages over complete sections
within patients. They report the median paired SP minus EP contrast, a
conservative central order-statistic interval with coverage at least
0.95 under independent sampling with a continuous distribution, and an
unadjusted two-sided exact sign test excluding ties within 1e-10. A small
sample may have infinite interval limits. A nonzero contrast measures
sensitivity to eligibility; biological heterogeneity can also contribute.
}
\value{
\code{audit_window} returns a three-row data frame. The repeated total_RR
is fitted once on all structural windows. The n, rho and allocation_OR
columns refer to each gate. \code{audit_patients} returns tables named
patients and summary. \code{expected_share} gives exact expected raw shares
under a binomial model, before area normalization. \code{conditional_allocation}
returns a data frame with the fitted slope, its exponential, model standard
error and informative-window count. \code{plot_audit} invisibly returns
its input after drawing individual profiles and their medians.
}
\examples{
expected_share(1:5)
set.seed(37)
x <- rnorm(180)
n <- rpois(180, exp(0.5 + 0.4 * x))
E <- rbinom(180, n, 0.5)
S <- n - E
area <- rep(1, length(x))
audit_window(E, S, area, area, x)
conditional_allocation(E, S, area, area, x, "SP")
p <- audit_patients(1:3, c(-.1, 0, .1), c(.1, .2, .3), c(-.2, -.1, .2))
plot_audit(p)
}
