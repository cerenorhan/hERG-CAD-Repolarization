
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: expression_figure_functions.R
# Purpose: Shared molecular expression plotting utilities
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggbeeswarm)
  library(ggdist)
  library(scales)
})

source("R/shared/qc_figure_export.R")

set.seed(897)
Sys.umask("0077")

ISOFORM_COLORS <- c(
  "hERG1a" = "#0072B2",
  "hERG1b" = "#7851A9",
  "Balance" = "#009E73"
)

read_expression_data <- function() {

  path <- "results/qc/expression_derived_PRIVATE.rds"

  stopifnot(file.exists(path))

  data <- as_tibble(readRDS(path)) |>
    mutate(
      group = factor(
        group,
        levels = c("CAD", "Control")
      ),

      k897t_genotype = factor(
        k897t_genotype,
        levels = c("AA", "AC", "CC")
      )
    )

  stopifnot(
    anyDuplicated(data$record_id) == 0L,
    !anyNA(data$group)
  )

  data
}

read_expression_qc <- function(filename) {

  path <- file.path("results/qc", filename)

  stopifnot(file.exists(path))

  as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )
}

# ------------------------------------------------------------
# Original and log2 expression distribution
# ------------------------------------------------------------

plot_isoform_distribution <- function(
  isoform,
  filename
) {

  stopifnot(isoform %in% c("herg1a", "herg1b"))

  data <- read_expression_data()

  original_variable <- paste0(
    isoform,
    "_expression"
  )

  log_variable <- paste0(
    isoform,
    "_log2"
  )

  isoform_label <- if (
    isoform == "herg1a"
  ) {
    "hERG1a"
  } else {
    "hERG1b"
  }

  plot_data <- bind_rows(

    data |>
      transmute(
        group,
        scale = "Original relative expression",
        value = .data[[original_variable]]
      ),

    data |>
      transmute(
        group,
        scale = "Log2 relative expression",
        value = .data[[log_variable]]
      )

  ) |>
    filter(is.finite(value)) |>
    mutate(
      scale = factor(
        scale,
        levels = c(
          "Original relative expression",
          "Log2 relative expression"
        )
      )
    )

  reference_data <- tibble(
    scale = factor(
      c(
        "Original relative expression",
        "Log2 relative expression"
      ),

      levels = levels(plot_data$scale)
    ),

    reference = c(1, 0)
  )

  group_sizes <- data |>
    count(group, name = "n")

  group_labels <- setNames(
    sprintf(
      "%s\n(n = %d)",
      group_sizes$group,
      group_sizes$n
    ),

    as.character(group_sizes$group)
  )

  p <- ggplot(
    plot_data,
    aes(
      x = group,
      y = value,
      colour = group,
      fill = group
    )
  ) +

    geom_hline(
      data = reference_data,
      aes(yintercept = reference),

      colour = "#94A3B8",
      linetype = "dashed",
      linewidth = 0.55
    ) +

    geom_boxplot(
      width = 0.33,
      alpha = 0.16,
      linewidth = 0.7,
      outlier.shape = NA
    ) +

    ggbeeswarm::geom_quasirandom(
      width = 0.23,
      size = 1.65,
      alpha = 0.68,
      shape = 21,
      stroke = 0.3
    ) +

    stat_summary(
      fun = median,
      geom = "point",
      shape = 23,
      fill = "white",
      size = 2.7,
      stroke = 0.8
    ) +

    facet_wrap(
      vars(scale),
      nrow = 1,
      scales = "free_y"
    ) +

    scale_colour_manual(
      values = GROUP_COLORS,
      guide = "none"
    ) +

    scale_fill_manual(
      values = GROUP_COLORS,
      guide = "none"
    ) +

    scale_x_discrete(
      labels = group_labels
    ) +

    scale_y_continuous(
      expand = expansion(
        mult = c(0.05, 0.09)
      )
    ) +

    labs(
      title = isoform_label,
      x = NULL,
      y = "Relative expression"
    ) +

    theme_qc(base_size = 10) +

    theme(

      plot.title = element_text(
        face = "bold",
        size = 13,
        hjust = 0.5,
        colour = ISOFORM_COLORS[[isoform_label]]
      ),

      strip.background = element_rect(
        fill = "#F1F5F9",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        size = 9.5,
        colour = "#243447",
        margin = margin(5, 3, 5, 3)
      ),

      panel.grid.major.x = element_blank(),

      panel.spacing = grid::unit(
        7, "mm"
      ),

      axis.text.x = element_text(
        face = "bold",
        size = 9,
        lineheight = 1.1
      ),

      legend.position = "none",

      plot.margin = margin(
        7, 8, 7, 7
      )
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 165,
    height_mm = 105
  )

  cat("\nEXPRESSION DISTRIBUTION SUMMARY\n")

  print(
    plot_data |>
      group_by(group, scale) |>
      summarise(
        n = n(),
        minimum = min(value),
        median = median(value),
        maximum = max(value),
        .groups = "drop"
      ),
    n = Inf,
    width = Inf
  )

  cat("\nEXPRESSION DISTRIBUTION FIGURE: PASS\n")
}
