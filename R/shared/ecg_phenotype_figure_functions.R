
# ============================================================
# WP3.6: ECG phenotype figure utilities
# ============================================================

source("R/shared/genotype_expression_figure_functions.R")

ECG_STATS <- "results/statistics/ecg_phenotype"
ECG_FIGURES <- "results/figures/ecg_phenotype"

GE_FIGURES <- ECG_FIGURES

ECG_PHENOTYPES <- c(
  "Recorded QTc",
  "QT interval",
  "Heart rate",
  "Bazett QTc",
  "Fridericia QTc",
  "Framingham QTc",
  "Hodges QTc"
)

ECG_QTC <- c(
  "Recorded QTc",
  "Bazett QTc",
  "Fridericia QTc",
  "Framingham QTc",
  "Hodges QTc"
)

ECG_MODELS <- c("C0", "C1", "C2")

ECG_MODEL_COLORS <- c(
  C0 = "#94A3B8",
  C1 = "#7851A9",
  C2 = "#009E73"
)

ECG_SCOPE_COLORS <- c(
  Overall = "#7851A9",
  CAD = "#D55E00",
  Control = "#0072B2",
  Interaction = "#009E73"
)

ecg_read <- function(name, expected_rows) {

  path <- file.path(
    ECG_STATS,
    paste0("ecg_phenotype_", name, ".csv")
  )

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )

  stopifnot(nrow(d) == expected_rows)

  if ("phenotype" %in% names(d)) {

    d$phenotype <- factor(
      d$phenotype,
      levels = ECG_PHENOTYPES
    )

    stopifnot(!anyNA(d$phenotype))
  }

  if ("group" %in% names(d)) {

    d$group <- factor(
      d$group,
      levels = c("CAD", "Control")
    )

    stopifnot(!anyNA(d$group))
  }

  d
}

ecg_validate_ci <- function(est, lo, hi) {

  stopifnot(
    all(is.finite(est)),
    all(is.finite(lo)),
    all(is.finite(hi)),
    all(lo <= est),
    all(est <= hi)
  )

  invisible(TRUE)
}

ecg_export <- function(
  p, name, width_mm, height_mm
) {

  ge_export(
    p,
    name,
    width_mm,
    height_mm
  )
}
