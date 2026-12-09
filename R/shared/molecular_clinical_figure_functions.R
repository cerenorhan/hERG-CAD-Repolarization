
# ============================================================
# WP3.7: Molecular-clinical figure utilities
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

MC_STATS <- "results/statistics/molecular_clinical"
MC_FIGURES <- "results/figures/molecular_clinical"

MC_MOLECULES <- c(
  "hERG1a",
  "hERG1b",
  "Relative isoform balance"
)

MC_SHORT_LABELS <- setNames(
  c("hERG1a", "hERG1b", "Isoform balance"),
  MC_MOLECULES
)

MC_COLORS <- c(
  "hERG1a" = "#0072B2",
  "hERG1b" = "#7851A9",
  "Relative isoform balance" = "#009E73"
)

MC_MODEL_COLORS <- c(
  E0 = "#94A3B8",
  E1 = "#7851A9",
  E2 = "#0072B2",
  E3 = "#009E73"
)

MC_MODEL_LABELS <- c(
  E0 = "E0: Unadjusted",
  E1 = "E1: CAD + age + sex",
  E2 = "E2: Interaction",
  E3 = "E3: CAD + age + sex + HR"
)

mc_read <- function(name, expected_rows) {

  path <- file.path(
    MC_STATS,
    paste0("molecular_clinical_", name, ".csv")
  )

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )

  stopifnot(nrow(d) == expected_rows)

  if ("molecular_variable" %in% names(d)) {

    d$molecular_variable <- factor(
      d$molecular_variable,
      levels = MC_MOLECULES
    )

    stopifnot(!anyNA(d$molecular_variable))
  }

  if ("phenotype" %in% names(d)) {

    d$phenotype <- factor(
      d$phenotype,
      levels = ECG_PHENOTYPES
    )

    stopifnot(!anyNA(d$phenotype))
  }

  d
}

mc_theme <- function(base_size = 9) {

  ge_theme(base_size) +

    theme(
      panel.grid.minor = element_blank(),

      plot.margin = margin(
        8, 12, 8, 12,
        unit = "pt"
      ),

      strip.text = element_text(
        face = "bold"
      ),

      legend.position = "bottom",

      plot.caption = element_blank()
    )
}

mc_export <- function(
  p, name, width_mm, height_mm
) {

  dir.create(
    MC_FIGURES,
    recursive = TRUE,
    showWarnings = FALSE
  )

  prefix <- file.path(
    MC_FIGURES,
    name
  )

  paths <- paste0(
    prefix,
    c(".pdf", ".svg", ".png", ".tiff")
  )

  ggsave(
    paths[1], p,
    device = grDevices::cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggsave(
    paths[2], p,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggsave(
    paths[3], p,
    device = ragg::agg_png,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )

  ggsave(
    paths[4], p,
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

  cat("\nFIGURE EXPORT: PASS\n")
  cat(paste(paths, collapse = "\n"))
  cat("\n")
}

# ------------------------------------------------------------
# Reconstruct the recorded-QTc analysis data
# ------------------------------------------------------------

mc_data <- function() {

  s <- as_tibble(
    readRDS(
      "data/processed/herg_cad_clean.rds"
    )
  )

  stopifnot(
    nrow(s) == 130L,
    anyDuplicated(s$record_id) == 0L,
    all(is.finite(s$herg1a_expression)),
    all(is.finite(s$herg1b_expression)),
    all(s$herg1a_expression > 0),
    all(s$herg1b_expression > 0)
  )

  d <- s |>

    filter(
      is.finite(qt_ms),
      is.finite(qtc_recorded_ms),
      is.finite(heart_rate_bpm)
    ) |>

    mutate(
      group = factor(
        group,
        levels = c("Control", "CAD")
      ),

      sex = factor(
        sex,
        levels = c("Male", "Female")
      ),

      age_centered =
        age_years - mean(age_years),

      hr_centered =
        heart_rate_bpm - mean(heart_rate_bpm),

      hERG1a =
        log2(herg1a_expression),

      hERG1b =
        log2(herg1b_expression),

      `Relative isoform balance` =
        hERG1b - hERG1a,

      y = qtc_recorded_ms
    )

  stopifnot(
    nrow(d) == 102L,
    sum(d$group == "CAD") == 58L,
    sum(d$group == "Control") == 44L,
    !anyNA(d$group),
    !anyNA(d$sex),
    all(is.finite(d$age_centered))
  )

  d
}

mc_long_data <- function() {

  mc_data() |>

    select(
      group, sex,
      age_centered, hr_centered,
      y,
      all_of(MC_MOLECULES)
    ) |>

    pivot_longer(
      cols = all_of(MC_MOLECULES),
      names_to = "molecular_variable",
      values_to = "x"
    ) |>

    mutate(
      molecular_variable = factor(
        molecular_variable,
        levels = MC_MOLECULES
      )
    )
}

mc_hc3 <- function(fit) {

  X <- model.matrix(fit)
  h <- hatvalues(fit)
  e <- residuals(fit)

  stopifnot(
    fit$rank == ncol(X),
    all(h < 1 - 1e-10)
  )

  bread <- solve(crossprod(X))
  scores <- X * (e / (1 - h))

  V <- bread %*%
    crossprod(scores) %*%
    bread

  V <- (V + t(V)) / 2

  dimnames(V) <- list(
    colnames(X),
    colnames(X)
  )

  V
}

mc_fit <- function(data, molecule, model = "E2") {

  d <- data |>
    filter(
      molecular_variable == molecule
    )

  formulas <- list(
    E0 = y ~ x,

    E1 = y ~
      x + group + age_centered + sex,

    E2 = y ~
      x * group + age_centered + sex,

    E3 = y ~
      x + group + age_centered + sex +
      hr_centered
  )

  fit <- lm(
    formulas[[model]],
    data = d,
    na.action = na.fail
  )

  stopifnot(
    nobs(fit) == 102L,
    fit$rank == length(coef(fit))
  )

  ref <- mc_read(
    "diagnostics", 81L
  ) |>

    filter(
      phenotype == "Recorded QTc",
      molecular_variable == molecule,
      .data$model == .env$model
    )

  stopifnot(
    nrow(ref) == 1L,

    abs(
      summary(fit)$r.squared -
        ref$r_squared
    ) < 1e-8,

    abs(
      max(cooks.distance(fit)) -
        ref$maximum_cooks_distance
    ) < 1e-8
  )

  fit
}
