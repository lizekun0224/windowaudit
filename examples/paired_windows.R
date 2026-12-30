# No files, patient data or network access are needed after installation.
library(windowaudit)
stopifnot(as.character(packageVersion("windowaudit")) == "0.1.1")
print(expected_share(1:5, p=0.5), digits=3)

# Equal exposure, a known total count gradient and no shift in allocation.
set.seed(701)
score <- rnorm(2500)
N <- rpois(length(score), 2 * 1.5^score)
E <- rbinom(length(score), N, 0.5)
S <- N-E
area <- rep(1, length(score))
result <- audit_window(E,S,area,area,score)
print(result, digits=4)
stopifnot(nrow(result)==3, result$n[1]==sum(N>0),
          result$n[2]==sum(S>0),result$n[3]==sum(E>0),
          length(unique(result$total_RR))==1L, result$total_RR[1]>1,
          result$allocation_OR[2]>result$allocation_OR[1],
          result$allocation_OR[3]<result$allocation_OR[1])

# Deliberate truncation and a conditional model with the same score units.
print(conditional_allocation(E,S,area,area,score,"SP",standardize=TRUE))
# Test whether the change in rank depends on reusing counts for selection.
# Each synthetic window here contains two unique spots.
splits <- split_diagnostic(c(E,S), as.list(seq_along(N)),as.list(length(N)+seq_along(N)),
                           area,area,score,reps=20L)
print(sapply(splits[c("same","other")],median,na.rm=TRUE))

# Two sections per independent simulated subject. Equal weight per subject.
sections <- replicate(24, {
    x <- rnorm(250)
    n <- rpois(length(x), 2 * 1.5^x)
    y <- rbinom(length(x),n,0.5)
    a <- rep(1,length(x))
    audit_window(y,n-y,a,a,x)$rho
})
out <- audit_patients(rep(seq_len(12),each=2),sections[1,],sections[2,],sections[3,])
print(out$summary)
stopifnot(out$summary$n==12)
if (interactive()) plot_audit(out)
