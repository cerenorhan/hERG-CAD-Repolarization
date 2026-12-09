
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.5: Genotype-expression figure utilities
# Independent cohort: n = 130
# ============================================================

source("R/shared/qc_figure_export.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(scales)
})

set.seed(897)
Sys.umask("0077")

GE_OUTCOMES <- c(
  "hERG1a",
  "hERG1b",
  "Relative isoform balance"
)

GE_GENOTYPES <- c("AA", "AC", "CC")

GE_GROUPS <- c("CAD", "Control")

GE_CONTRASTS <- c(
  "AC vs AA",
  "CC vs AA",
  "AC vs CC"
)

GE_OUTCOME_COLORS <- setNames(
  c("#0072B2", "#7851A9", "#009E73"),
  GE_OUTCOMES
)

GE_SCOPE_COLORS <- c(
  Overall = "#7851A9",
  GROUP_COLORS
)

GE_STATS <- "results/statistics/genotype_expression"

GE_FIGURES <- "results/figures/genotype_expression"

GE_BREAKS <- 2^(-6:6)

# ------------------------------------------------------------
# Read and validate aggregate statistical results
# ------------------------------------------------------------

ge_read <- function(name, expected_rows) {

  path <- file.path(
    GE_STATS,
    paste0(
      "genotype_expression_",
      name,
      ".csv"
    )
  )

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )

  stopifnot(
    nrow(d) == expected_rows
  )

  if ("outcome" %in% names(d)) {

    d$outcome <- factor(
      d$outcome,
      levels = GE_OUTCOMES
    )

    stopifnot(!anyNA(d$outcome))
  }

  if ("group" %in% names(d)) {

    d$group <- factor(
      d$group,
      levels = GE_GROUPS
    )

    stopifnot(!anyNA(d$group))
  }

  if ("genotype" %in% names(d)) {

    d$genotype <- factor(
      d$genotype,
      levels = GE_GENOTYPES
    )

    stopifnot(!anyNA(d$genotype))
  }

  d
}

# ------------------------------------------------------------
# Shared graphical theme
# ------------------------------------------------------------

ge_theme <- function(base_size = 9) {

  theme_qc(base_size = base_size) +

    theme(

      strip.background = element_rect(
        fill = "#EEF3F8",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        colour = "#243447"
      ),

      axis.text = element_text(
        colour = "#243447"
      ),

      axis.title = element_text(
        face = "bold"
      ),

      legend.position = "bottom",

      plot.caption = element_blank(),

      panel.spacing = grid::unit(
        0.8, "lines"
      )
    )
}

# ------------------------------------------------------------
# Validate ratio estimates and confidence intervals
# ------------------------------------------------------------

ge_validate_ci <- function(est, lo, hi) {

  stopifnot(

    all(is.finite(est)),
    all(is.finite(lo)),
    all(is.finite(hi)),

    all(lo > 0),

    all(lo <= est),
    all(est <= hi)
  )

  invisible(TRUE)
}

ge_ratio_labels <- function(x) {

  vapply(x, function(z) format(z, trim = TRUE,
    scientific = FALSE, digits = 4), character(1))
}

# ------------------------------------------------------------
# Four-format figure export
# ------------------------------------------------------------

ge_export <- function(
  p,
  name,
  width_mm,
  height_mm
) {

  dir.create(
    GE_FIGURES,
    recursive = TRUE,
    showWarnings = FALSE
  )

  stem <- file.path(
    GE_FIGURES,
    name
  )

  paths <- paste0(
    stem,
    c(".pdf", ".svg", ".png", ".tiff")
  )

  args <- list(
    plot = p,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  do.call(
    ggsave,
    c(
      list(
        filename = paths[1],
        device = grDevices::cairo_pdf
      ),
      args
    )
  )

  do.call(
    ggsave,
    c(
      list(
        filename = paths[2],
        device = svglite::svglite
      ),
      args
    )
  )

  do.call(
    ggsave,
    c(
      list(
        filename = paths[3],
        device = ragg::agg_png,
        dpi = 300
      ),
      args
    )
  )

  do.call(
    ggsave,
    c(
      list(
        filename = paths[4],
        device = ragg::agg_tiff,
        dpi = 600,
        compression = "lzw"
      ),
      args
    )
  )

  stopifnot(
    all(file.exists(paths)),
    all(file.info(paths)$size > 0)
  )

  cat(
    "\nFIGURE EXPORT: PASS\n",
    paste(paths, collapse = "\n"),
    "\n",
    sep = ""
  )

  invisible(paths)
}

