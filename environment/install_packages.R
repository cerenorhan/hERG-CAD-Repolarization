# Install a fixed CRAN snapshot and record all installed package versions.
options(repos = c(CRAN = Sys.getenv("CRAN")))
args <- commandArgs(trailingOnly = TRUE)
ncpus <- if (length(args)) as.integer(args[[1]]) else 2L
pkgs <- unique(scan("/opt/herg/packages.txt", what = character(), quiet = TRUE))
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) {
  install.packages(missing, dependencies = NA, Ncpus = ncpus)
}
failed <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(failed)) stop("Unavailable packages: ", paste(failed, collapse = ", "))
cat("PACKAGE INSTALLATION: PASS\n")
