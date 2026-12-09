# Record the validated R environment.
options(repos = c(CRAN = Sys.getenv("CRAN")))

renv::snapshot(project = "/opt/herg", library = .libPaths(),
               lockfile = "/opt/herg/renv.lock", type = "all", prompt = FALSE)
manifest <- as.data.frame(installed.packages()[, c("Package", "Version", "Built"), drop = FALSE])
manifest <- manifest[order(manifest$Package), ]
write.table(manifest, "/opt/herg/r-packages.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

cat("ENVIRONMENT SNAPSHOT: PASS\n")
