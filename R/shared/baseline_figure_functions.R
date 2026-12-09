
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: baseline_figure_functions.R
# Purpose: Shared baseline statistical plotting utilities
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(scales)
})

source("R/shared/qc_figure_export.R")

set.seed(897)
Sys.umask("0077")

BASELINE_STATS_DIR <- "results/statistics/baseline"
BASELINE_FIGURE_DIR <- "results/figures/baseline"

dir.create(
  BASELINE_FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

BASELINE_LABELS <- c(
  "age_years" = "Age",
  "sex" = "Female sex",
  "weight_kg" = "Weight",
  "height_cm" = "Height",
  "bmi_kg_m2" = "BMI",
  "total_cholesterol_mg_dl" = "Total cholesterol",
  "hdl_mg_dl" = "HDL-C",
  "ldl_mg_dl" = "LDL-C",
  "triglycerides_mg_dl" = "Triglycerides",
  "hba1c_percent" = "HbA1c",
  "glucose_mg_dl" = "Glucose",
  "alt_u_l" = "ALT",
  "ast_u_l" = "AST"
)

read_baseline <- function(filename) {

  path <- file.path(
    BASELINE_STATS_DIR,
    filename
  )

  stopifnot(file.exists(path))

  as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )
}

format_baseline_p <- function(p) {

  result <- rep("NA", length(p))

  valid <- is.finite(p)

  result[valid] <- ifelse(
    p[valid] < 0.001,
    "<0.001",
    sprintf("%.3f", p[valid])
  )

  result
}

save_baseline_figure <- function(
  plot,
  filename,
  width_mm = 150,
  height_mm = 120
) {

  paths <- file.path(
    BASELINE_FIGURE_DIR,
    paste0(
      filename,
      c(".pdf", ".svg", ".png", ".tiff")
    )
  )

  # Vector PDF

  ggsave(
    filename = paths[1],
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  # Vector SVG

  ggsave(
    filename = paths[2],
    plot = plot,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  # PNG, 300 dpi

  ggsave(
    filename = paths[3],
    plot = plot,
    device = ragg::agg_png,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )

  # TIFF, 600 dpi

  ggsave(
    filename = paths[4],
    plot = plot,
    device = ragg::agg_tiff,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  stopifnot(
    all(file.exists(paths)),
    all(file.info(paths)$size > 0)
  )

  Sys.chmod(paths, mode = "0600")

  cat("\nFIGURE EXPORT: PASS\n")
  cat(paste(paths, collapse = "\n"))
  cat("\n")
}
