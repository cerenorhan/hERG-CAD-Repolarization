
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.2: Statistical expression figure utilities
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(scales)
})

source("R/shared/qc_figure_export.R")

Sys.umask("0077")
set.seed(897)

EXPRESSION_STATS_DIR <- "results/statistics/expression"
EXPRESSION_FIGURE_DIR <- "results/figures/expression"

dir.create(
  EXPRESSION_FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

EXPRESSION_ISOFORM_COLORS <- c(
  "hERG1a" = "#0072B2",
  "hERG1b" = "#7851A9"
)

EXPRESSION_MODEL_COLORS <- c(
  "M0" = "#94A3B8",
  "M1" = "#7851A9"
)

read_expression_stats <- function(filename) {

  path <- file.path(
    EXPRESSION_STATS_DIR,
    filename
  )

  stopifnot(file.exists(path))

  as_tibble(
    read.csv(path, stringsAsFactors = FALSE)
  )
}

read_expression_model_data <- function() {

  path <- "results/qc/expression_derived_PRIVATE.rds"

  stopifnot(file.exists(path))

  data <- as_tibble(readRDS(path))

  data <- data |>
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
        age_years - mean(age_years)
    )

  stopifnot(
    nrow(data) == 130L,
    sum(data$group == "CAD") == 58L,
    sum(data$group == "Control") == 72L,
    !anyNA(data$group),
    !anyNA(data$sex),
    all(is.finite(data$age_centered)),
    all(is.finite(data$herg1a_log2)),
    all(is.finite(data$herg1b_log2))
  )

  data
}

fit_expression_model <- function(
  data,
  isoform,
  adjusted = TRUE
) {

  stopifnot(
    isoform %in% c("hERG1a", "hERG1b")
  )

  outcome <- switch(
    isoform,
    "hERG1a" = "herg1a_log2",
    "hERG1b" = "herg1b_log2"
  )

  data$expression_outcome <- data[[outcome]]

  fit <- if (adjusted) {

    lm(
      expression_outcome ~
        group + age_centered + sex,
      data = data,
      na.action = na.fail
    )

  } else {

    lm(
      expression_outcome ~ group,
      data = data,
      na.action = na.fail
    )
  }

  stopifnot(
    inherits(fit, "lm"),
    nobs(fit) == nrow(data),
    fit$rank == length(coef(fit))
  )

  fit
}

expression_hc3 <- function(fit) {

  X <- model.matrix(fit)
  e <- residuals(fit)
  h <- hatvalues(fit)

  stopifnot(
    fit$rank == ncol(X),
    all(is.finite(e)),
    all(1 - h > 1e-10)
  )

  bread <- solve(crossprod(X))

  weights <- e^2 / (1 - h)^2

  covariance <- bread %*%
    crossprod(X, X * weights) %*%
    bread

  covariance <- (
    covariance + t(covariance)
  ) / 2

  dimnames(covariance) <- list(
    colnames(X),
    colnames(X)
  )

  covariance
}

verify_expression_fit <- function(
  fit,
  isoform,
  model = "M1"
) {

  reference <- read_expression_stats(
    "differential_expression_models.csv"
  )

  reference <- reference[
    reference$isoform == isoform &
      reference$model == model,
  ]

  stopifnot(
    nrow(reference) == 1L,

    abs(
      unname(coef(fit)["groupCAD"]) -
        reference$beta_log2
    ) < 1e-8,

    abs(
      sqrt(
        expression_hc3(fit)[
          "groupCAD", "groupCAD"
        ]
      ) -
        reference$robust_se
    ) < 1e-8
  )

  invisible(TRUE)
}

expression_forest_theme <- function() {

  theme_qc(base_size = 10) +

    theme(
      panel.grid.major.y = element_blank(),

      axis.line.y = element_blank(),

      axis.text.y = element_text(
        face = "bold",
        size = 9
      ),

      strip.background = element_rect(
        fill = "#F1F5F9",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        size = 11
      ),

      panel.spacing = grid::unit(
        5, "mm"
      ),

      legend.position = "bottom",

      plot.caption = ggplot2::element_blank()
    )
}

save_expression_statistics_figure <- function(
  plot,
  filename,
  width_mm = 150,
  height_mm = 120
) {

  paths <- file.path(
    EXPRESSION_FIGURE_DIR,
    paste0(
      filename,
      c(".pdf", ".svg", ".png", ".tiff")
    )
  )

  ggsave(
    paths[1], plot = plot,
    device = grDevices::cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggsave(
    paths[2], plot = plot,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggsave(
    paths[3], plot = plot,
    device = ragg::agg_png,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )

  ggsave(
    paths[4], plot = plot,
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
