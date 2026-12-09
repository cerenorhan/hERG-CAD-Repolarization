
# ============================================================
# WP4.1: Integrated regression figure utilities
# ============================================================

source("R/shared/qc_figure_export.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

IR_STATS <- "results/statistics/integrated_regression"
IR_FIGURES <- "results/figures/integrated_regression"

IR_MODELS <- c(
  "A0", "A1", "A2a", "A2b", "A2c",
  "A3", "A4", "A0H", "A1H", "A3H", "A5"
)

IR_LABELS <- c(
  A0 = "A0: Clinical",
  A1 = "A1: Genetic",
  A2a = "A2a: hERG1a",
  A2b = "A2b: hERG1b",
  A2c = "A2c: Isoform balance",
  A3 = "A3: Molecular",
  A4 = "A4: Integrated",
  A0H = "A0H: Clinical + HR",
  A1H = "A1H: Genetic + HR",
  A3H = "A3H: Molecular + HR",
  A5 = "A5: Integrated + HR"
)

IR_COLORS <- c(
  A0 = "#94A3B8",
  A1 = "#0072B2",
  A2a = "#009E73",
  A2b = "#009E73",
  A2c = "#009E73",
  A3 = "#009E73",
  A4 = "#7851A9",
  A0H = "#94A3B8",
  A1H = "#0072B2",
  A3H = "#009E73",
  A5 = "#7851A9"
)

IR_CLASS_COLORS <- c(
  Clinical = "#94A3B8",
  Genetic = "#0072B2",
  Molecular = "#009E73",
  Integrated = "#7851A9"
)

ir_read <- function(name, expected_rows) {

  path <- file.path(
    IR_STATS,
    paste0("integrated_regression_", name, ".csv")
  )

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(path, stringsAsFactors = FALSE)
  )

  stopifnot(nrow(d) == expected_rows)

  if ("n" %in% names(d)) {
    stopifnot(all(d$n == 102L))
  }

  if ("model" %in% names(d)) {

    d$model <- factor(
      d$model,
      levels = IR_MODELS
    )

    stopifnot(!anyNA(d$model))
  }

  d
}

ir_theme <- function(base_size = 9) {

  theme_qc(base_size) +

    theme(
      plot.caption = element_blank(),

      panel.grid.minor = element_blank(),

      plot.margin = margin(
        8, 12, 8, 12,
        unit = "pt"
      ),

      strip.background = element_rect(
        fill = "#EAF0F5",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        colour = "#243447"
      ),

      legend.position = "bottom"
    )
}

ir_validate_ci <- function(d) {

  stopifnot(
    all(is.finite(d$estimate)),
    all(is.finite(d$ci_lower)),
    all(is.finite(d$ci_upper)),
    all(d$ci_lower <= d$estimate),
    all(d$ci_upper >= d$estimate)
  )
}

ir_export <- function(
  p, name, width_mm, height_mm
) {

  dir.create(
    IR_FIGURES,
    recursive = TRUE,
    showWarnings = FALSE
  )

  paths <- file.path(
    IR_FIGURES,
    paste0(
      name,
      c(".pdf", ".svg", ".png", ".tiff")
    )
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
  cat(paste(paths, collapse = "\n"), "\n")
}

ir_classify_models <- function(d) {

  d |>

    mutate(

      model_class = case_when(
        model %in% c("A0", "A0H") ~ "Clinical",

        model %in% c("A1", "A1H") ~ "Genetic",

        model %in% c("A4", "A5") ~ "Integrated",

        TRUE ~ "Molecular"
      ),

      model_class = factor(
        model_class,
        levels = names(IR_CLASS_COLORS)
      ),

      hr_status = if_else(
        model %in% c("A0H", "A1H", "A3H", "A5"),
        "HR-conditional",
        "Without HR adjustment"
      ),

      hr_status = factor(
        hr_status,
        levels = c(
          "Without HR adjustment",
          "HR-conditional"
        )
      )
    )
}

ir_data <- function() {

  s <- as_tibble(
    readRDS(
      "data/processed/herg_cad_clean.rds"
    )
  )

  stopifnot(
    nrow(s) == 130L,
    !anyNA(s$record_id),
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

      genotype = factor(
        k897t_genotype,
        levels = c("AA", "AC", "CC")
      ),

      y = qtc_recorded_ms,

      a = log2(herg1a_expression),

      b = log2(herg1b_expression),

      age_centered =
        age_years - mean(age_years),

      hr_centered =
        heart_rate_bpm - mean(heart_rate_bpm)
    )

  stopifnot(
    nrow(d) == 102L,
    sum(d$group == "CAD") == 58L,
    sum(d$group == "Control") == 44L,
    !anyNA(d$group),
    !anyNA(d$sex),
    !anyNA(d$genotype),
    all(is.finite(d$age_centered)),
    all(is.finite(d$hr_centered))
  )

  d
}
