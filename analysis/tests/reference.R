# Generated results live separately from the fixed study summaries.
suppressPackageStartupMessages(library(data.table))
mode <- commandArgs(TRUE)[1]
stopifnot(mode %in% c("synthetic","protein","study"))
check <- function(name) {
    file <- paste0(name,".csv")
    actual <- fread(file.path("results",file))
    expected <- fread(file.path("reference",file))
    if (mode=="protein" && name=="median_intervals")
        expected <- expected[dataset %in% c("MIBI","IMC")]
    stopifnot(identical(names(actual),names(expected)), nrow(actual)==nrow(expected))
    # R releases may differ in the row order of split() and aggregation.
    keys <- switch(name,
       synthetic=c("id","method"), synthetic_rank=c("scenario","method"),
       median_intervals=c("dataset","label","stat","analysis"),
       mibi_rank="setting", imc_rank=c("setting","exposure"),
       pooled_sensitivity=c("platform","scope","gate"),
       eligibility=c("platform","stage"), exact="n", c("set","celltype"))
    setorderv(actual,keys)
    setorderv(expected,keys)
    for (k in names(expected)) {
        a <- actual[[k]]
        b <- expected[[k]]
        if (all(is.na(a)) && all(is.na(b))) next
        if (!isTRUE(all.equal(a,b,check.attributes=FALSE,tolerance=1e-6)))
            stop("Mismatch in ",file," column ",k)
    }
    cat("PASS ",file," (",nrow(actual)," rows)\n",sep="")
}
if (mode %in% c("synthetic","study"))
    for (file in c("exact","synthetic","synthetic_rank")) check(file)
if (mode %in% c("protein","study"))
    for (file in c("mibi_rank","imc_rank","pooled_sensitivity","eligibility","median_intervals")) check(file)
if (mode == "study")
    for (file in c("split_summary","balanced_summary")) check(file)
