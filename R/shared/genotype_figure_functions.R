
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: genotype_figure_functions.R
# Purpose: Shared genotype visualization utilities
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

GENOTYPE_LEVELS <- c("AA", "AC", "CC")
STUDY_GROUPS <- c("CAD", "Control")

GENOTYPE_COLORS <- c(
  "AA" = "#009E73",
  "AC" = "#E69F00",
  "CC" = "#7851A9"
)

ALLELE_COLORS <- c(
  "A" = "#009E73",
  "C" = "#7851A9"
)

read_genotype_qc <- function(filename) {

  path <- file.path("results/qc", filename)

  stopifnot(file.exists(path))

  as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )
}

format_p <- function(p) {

  ifelse(
    p < 0.001,
    "p < 0.001",
    sprintf("p = %.4f", p)
  )
}

# ------------------------------------------------------------
# Observed versus expected genotype frequencies
# ------------------------------------------------------------

plot_hwe_comparison <- function(
  selected_group,
  filename
) {

  stopifnot(selected_group %in% STUDY_GROUPS)

  data <- read_genotype_qc(
    "hwe_observed_expected.csv"
  ) |>
    filter(scope == selected_group) |>
    mutate(
      genotype = factor(
        genotype,
        levels = rev(GENOTYPE_LEVELS)
      ),
      y_position = as.integer(genotype)
    )

  hwe <- read_genotype_qc(
    "hardy_weinberg_summary.csv"
  ) |>
    filter(scope == selected_group)

  stopifnot(
    nrow(data) == 3L,
    nrow(hwe) == 1L,
    !anyNA(data$genotype)
  )

  group_colour <- GROUP_COLORS[[selected_group]]

  point_data <- bind_rows(

    data |>
      transmute(
        genotype,
        y_position,
        percentage = observed_percent,
        type = "Observed"
      ),

    data |>
      transmute(
        genotype,
        y_position,
        percentage = expected_percent,
        type = "HWE expected"
      )
  ) |>
    mutate(
      type = factor(
        type,
        levels = c(
          "Observed",
          "HWE expected"
        )
      ),
      label = sprintf("%.1f%%", percentage),
      label_position = y_position +
        if_else(type == "Observed", 0.20, -0.20)
    )

  p <- ggplot() +

    geom_segment(
      data = data,
      aes(
        x = expected_percent,
        xend = observed_percent,
        y = y_position,
        yend = y_position
      ),
      colour = "#B8C4D0",
      linewidth = 1.4,
      lineend = "round"
    ) +

    geom_point(
      data = point_data,
      aes(
        x = percentage,
        y = y_position,
        fill = type,
        shape = type
      ),
      colour = "#334155",
      size = 3.8,
      stroke = 0.6
    ) +

    geom_text(
      data = point_data,
      aes(
        x = percentage,
        y = label_position,
        label = label
      ),
      colour = "#243447",
      size = 3,
      family = "Liberation Sans",
      fontface = "bold"
    ) +

    scale_fill_manual(
      values = c(
        "Observed" = group_colour,
        "HWE expected" = "white"
      ),
      name = NULL
    ) +

    scale_shape_manual(
      values = c(
        "Observed" = 21,
        "HWE expected" = 23
      ),
      name = NULL
    ) +

    scale_x_continuous(
      breaks = seq(0, 70, by = 10),
      limits = c(0, 75),
      expand = expansion(mult = 0)
    ) +

    scale_y_continuous(
      breaks = 1:3,
      labels = rev(GENOTYPE_LEVELS),
      expand = expansion(add = 0.55)
    ) +

    labs(
      x = "Genotype frequency (%)",
      y = NULL,
      title = sprintf(
        "%s (n = %d)",
        selected_group,
        hwe$n_genotyped
      ),
      subtitle = paste(
        "HWE exact test:",
        format_p(hwe$hwe_exact_p)
      )
    ) +

    theme_qc(base_size = 10) +

    theme(
      plot.title = element_text(
        colour = group_colour,
        face = "bold",
        hjust = 0.5,
        size = 12
      ),

      plot.subtitle = element_text(
        colour = "#475569",
        hjust = 0.5,
        size = 9,
        margin = margin(b = 8)
      ),

      panel.grid.major.y = element_blank(),
      axis.line.y = element_blank(),

      axis.text.y = element_text(
        face = "bold",
        size = 11
      ),

      legend.position = "bottom"
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 120,
    height_mm = 90
  )

  print(data, n = Inf, width = Inf)
  print(hwe, n = Inf, width = Inf)

  cat("\nHWE COMPARISON FIGURE: PASS\n")
}

