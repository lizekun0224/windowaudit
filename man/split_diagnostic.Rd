\name{split_diagnostic}
\alias{split_diagnostic}
\title{Compare same-half and complementary-half selection by count thinning}
\description{Randomly partitions integer marker counts before pooling windows.
Compares partial-rank contrasts when the detection rule and normalized
share use the same molecules or complementary halves.}
\usage{
split_diagnostic(counts, index_E, index_S, exposure_E, exposure_S,
                 score, rank_controls = NULL, reps = 200L, balance = FALSE)
}
\arguments{
 \item{counts}{One nonnegative integer per source unit (e.g. tissue spot).}
 \item{index_E, index_S}{Lists of one-based integer indices, one vector per
 window and side. A source may occur in several windows on the same side
 but cannot contribute to both sides. For disjoint windows each vector
 can be a single index pointing to the aggregate count on that side.}
 \item{exposure_E, exposure_S}{Positive area or library-size vectors, held fixed.}
 \item{score}{Fixed predictor, one value per window.}
 \item{rank_controls}{Optional numeric matrix of fixed controls by window.}
 \item{reps}{Positive number of repetitions.}
 \item{balance}{Randomly retain a common number of windows under the four
 one-sided eligibility rules, using a shared random ordering.}
}
\details{Use \code{set.seed} before calling this function for reproducible splits.
Half of the molecules from each spot are assigned in expectation to each part.
The two directions are averaged. Eligibility also requires a defined share
in the half being evaluated. Complementary parts are not guaranteed to be
independent for real tissues. This is a sensitivity analysis, not an unbiased
correction, proof of mechanism, or independent replication.}
\value{A data frame with one row per split. Columns same and other are
SP minus EP partial-rank contrasts for the same and complementary halves.
The remaining four columns are mean retained counts across the two directions.}
\examples{
set.seed(11)
x <- rnorm(90)
u <- rpois(180, 3)
split_diagnostic(u, as.list(1:90), as.list(91:180), rep(1,90),
                 rep(1,90), x, reps=2, balance=TRUE)
}
