
# ============================================================
# WP3.4: Genetic association figure utilities
# ============================================================

source("R/shared/qc_figure_export.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(scales)
})

set.seed(897)
Sys.umask("0077")

GENETIC_STATS_DIR <-
  "results/statistics/genetics"

GENETIC_FIGURE_DIR <-
  "results/figures/genetics"

dir.create(
  GENETIC_FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

GENOTYPE_COLORS <- c(
  AA = "#009E73",
  AC = "#E69F00",
  CC = "#7851A9"
)

CONTRAST_ORDER <- c(
  "AC vs AA",
  "CC vs AA",
  "AC + CC vs AA",
  "CC vs AA + AC",
  "Per additional C allele",
  "AC vs AA + CC"
)

CONTRAST_LABELS <- c(
  "AC vs AA" =
    "Codominant: AC vs AA",

  "CC vs AA" =
    "Codominant: CC vs AA",

  "AC + CC vs AA" =
    "Dominant",

  "CC vs AA + AC" =
    "Recessive",

  "Per additional C allele" =
    "Additive",

  "AC vs AA + CC" =
    "Overdominant"
)

OR_BREAKS <- c(
  0.25, 0.5, 1, 2, 4,
  8, 16, 32, 64
)

read_genetic_stats <- function(filename) {

  path <- file.path(
    GENETIC_STATS_DIR,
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

validate_or <- function(dat) {

  stopifnot(
    all(is.finite(dat$odds_ratio)),
    all(is.finite(dat$ci_lower)),
    all(is.finite(dat$ci_upper)),
    all(dat$odds_ratio > 0),
    all(dat$ci_lower > 0),
    all(dat$ci_lower <= dat$odds_ratio),
    all(dat$ci_upper >= dat$odds_ratio)
  )

  invisible(TRUE)
}

genetic_theme <- function(base_size = 10) {

  theme_qc(base_size = base_size) +

    theme(
      axis.text = element_text(
        colour = "#243447"
      ),

      axis.title = element_text(
        face = "bold"
      ),

      legend.position = "bottom",

      legend.title = element_text(
        face = "bold"
      ),

      strip.background = element_rect(
        fill = "#EEF3F8",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        colour = "#243447"
      ),

      plot.margin = margin(
        8, 10, 8, 8
      )
    )
}

save_genetic_figure <- function(
  plot,
  filename,
  width_mm = 150,
  height_mm = 110
) {

  paths <- file.path(
    GENETIC_FIGURE_DIR,
    paste0(
      filename,
      c(".pdf", ".svg", ".png", ".tiff")
    )
  )

  ggsave(
    filename = paths[1],
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggsave(
    filename = paths[2],
    plot = plot,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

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

  cat("\nFIGURE EXPORT: PASS\n")
  cat(paste(paths, collapse = "\n"))
  cat("\n")

  invisible(paths)
}
