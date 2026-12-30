# Run inside analysis/. No argument means simulations only.
args <- commandArgs(trailingOnly=TRUE)
if (!file.exists("R/core.R") || !dir.exists("reference"))
    stop("Change to the analysis directory before running this command.")
mode <- if (length(args)) args[1] else "--synthetic"
if (!(mode %in% c("--synthetic", "--protein", "--study", "--rebuild")) ||
    (mode == "--protein" && length(args) != 3) ||
    (mode != "--protein" && length(args) > 1))
    stop("Choose --synthetic, --protein <coordinate_directory> <SingleCells.csv>, --study or --rebuild.")
dependencies <- c("data.table", "R.utils")
if (mode == "--protein") dependencies <- c(dependencies, "RANN")
if (mode %in% c("--study","--rebuild"))
    dependencies <- c(dependencies,"Matrix","windowaudit")
missing_pkgs <- dependencies[!vapply(dependencies, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) stop("Install these R packages first: ",paste(missing_pkgs,collapse=", "))
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(file, extra=character()) {
    message("Running ", file)
    status <- system2(rscript, c("--vanilla",shQuote(file),shQuote(extra)))
    if (status != 0L) stop("Failed to run ", file)
}
dir.create("results", showWarnings=FALSE)
if (mode == "--synthetic") {
    run("R/simulation.R","--synthetic-only")
    run("tests/reference.R","synthetic")
} else if (mode == "--protein") {
    if (!dir.exists(args[2]) || !file.exists(args[3]) || dir.exists(args[3]))
        stop("See DATA.md for the two required external inputs.")
    dir.create("data",showWarnings=FALSE)
    run("R/mibi_extract.R",args[2])
    run("R/mibi.R")
    run("R/mibi_example.R",args[2])
    run("R/imc_extract.R",args[3])
    run("R/imc.R")
    run("R/pooled.R")
    run("R/intervals.R","--protein-only")
    run("tests/reference.R","protein")
} else {
    inputs <- c("sections.csv","panels.csv","prior_diagnostic.csv","overlap.csv",
                "expr","imaging.csv","prior_imaging.csv","sources.csv",
                "mibi.csv.gz","imc.csv.gz","imc_images.csv","archive")
    if (mode == "--study") inputs <- c(inputs,"visium.csv.gz")
    missing <- inputs[!file.exists(file.path("data",inputs))]
    if (length(missing)) stop("Local derived inputs required. See DATA.md. Missing: ",paste(missing, collapse=", "))
    if (as.character(packageVersion("windowaudit")) != "0.1.1")
        stop("Install windowaudit 0.1.1 for the package comparison.")
    if (mode == "--rebuild") run("R/rebuild_visium.R")
    for (f in c("visium","imaging","mibi","imc","sources","simulation","split"))
        run(paste0("R/",f,".R"))
    run("R/split.R","--balance")
    for (f in c("pooled","intervals","additional")) run(paste0("R/",f,".R"))
    run("tests/audit.R")
    run("tests/package_fit.R",dirname(find.package("windowaudit")))
    run("tests/reference.R","study")
}
message("Finished ",mode,". See README.md for the plotting command.")
