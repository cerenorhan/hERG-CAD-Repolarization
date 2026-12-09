
# ============================================================
# Project: hERG-CAD-Repolarization
# Purpose: Shared ECG visualization functions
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

ECG_FILE <- "results/qc/ecg_derived_PRIVATE.rds"
COMPARISON_FILE <- "results/qc/qtc_comparison_PRIVATE.rds"

ECG_METHODS <- c(
  "Bazett", "Fridericia", "Framingham", "Hodges"
)

# ------------------------------------------------------------
# 1. ECG distribution plots
# ------------------------------------------------------------

plot_ecg_distribution <- function(
  variable,
  y_label,
  filename
) {

  data <- readRDS(ECG_FILE)

  plot_data <- data |>
    transmute(
      group = factor(
        group,
        levels = c("CAD", "Control")
      ),
      value = .data[[variable]]
    ) |>
    filter(is.finite(value), value > 0) |>
    mutate(
      x_position = as.integer(group)
    )

  stopifnot(
    nrow(plot_data) > 0L,
    n_distinct(plot_data$group) == 2L
  )

  frequency_data <- plot_data |>
    count(
      group,
      x_position,
      value,
      name = "n_records"
    )

  group_summary <- plot_data |>
    group_by(group) |>
    summarise(
      n = n(),
      n_unique = n_distinct(value),
      median = median(value),
      q1 = quantile(value, 0.25),
      q3 = quantile(value, 0.75),
      .groups = "drop"
    )

  axis_labels <- sprintf(
    "%s\n(n = %d)",
    group_summary$group,
    group_summary$n
  )

  size_breaks <- unique(
    c(
      1,
      2,
      4,
      8,
      max(frequency_data$n_records)
    )
  )

  size_breaks <- sort(
    size_breaks[
      size_breaks <= max(frequency_data$n_records)
    ]
  )

  p <- ggplot() +

    geom_boxplot(
      data = plot_data,
      aes(
        x = x_position + 0.13,
        y = value,
        group = group,
        fill = group,
        colour = group
      ),
      width = 0.22,
      alpha = 0.17,
      linewidth = 0.65,
      outlier.shape = NA
    ) +

    geom_point(
      data = frequency_data,
      aes(
        x = x_position - 0.15,
        y = value,
        fill = group,
        colour = group,
        size = n_records
      ),
      shape = 21,
      alpha = 0.70,
      stroke = 0.45
    ) +

    scale_fill_manual(
      values = GROUP_COLORS,
      guide = "none"
    ) +

    scale_colour_manual(
      values = GROUP_COLORS,
      guide = "none"
    ) +

    scale_size_area(
      name = "Records per value",
      max_size = 5.5,
      breaks = size_breaks
    ) +

    scale_x_continuous(
      breaks = c(1, 2),
      labels = axis_labels,
      limits = c(0.55, 2.45)
    ) +

    scale_y_continuous(
      breaks = scales::breaks_pretty(n = 6),
      expand = expansion(
        mult = c(0.06, 0.08)
      )
    ) +

    labs(
      x = NULL,
      y = y_label
    ) +

    guides(
      size = guide_legend(
        title.position = "top",
        title.hjust = 0.5,
        override.aes = list(
          shape = 21,
          fill = "#94A3B8",
          colour = "#475569",
          alpha = 0.85
        )
      )
    ) +

    theme_qc(base_size = 10) +

    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(
        face = "bold",
        size = 10,
        lineheight = 1.1
      ),
      legend.position = "bottom"
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 100,
    height_mm = 105
  )

  print(group_summary, n = Inf, width = Inf)

  cat("\nECG DISTRIBUTION FIGURE: PASS\n")
}

# ------------------------------------------------------------
# 2. Bland-Altman agreement plots
# ------------------------------------------------------------

plot_bland_altman <- function(
  method_name,
  filename
) {

  stopifnot(method_name %in% ECG_METHODS)

  all_data <- readRDS(COMPARISON_FILE)

  all_agreement <- as_tibble(
    read.csv(
      "results/qc/qtc_method_agreement.csv"
    )
  ) |>
    filter(scope %in% c("CAD", "Control"))

  plot_data <- all_data |>
    filter(
      method == method_name,
      is.finite(mean_qtc_ms),
      is.finite(signed_difference_ms)
    ) |>
    mutate(
      group = factor(
        group,
        levels = c("CAD", "Control")
      )
    )

  stopifnot(nrow(plot_data) > 0L)

  agreement <- all_agreement |>
    filter(method == method_name) |>
    mutate(
      group = factor(
        scope,
        levels = c("CAD", "Control")
      )
    )

  stopifnot(
    nrow(agreement) == 2L,
    sum(agreement$n_comparable) == nrow(plot_data)
  )

  # Aggregate overlapping points without changing
  # their original coordinates or frequencies.

  frequency_data <- plot_data |>
    count(
      group,
      mean_qtc_ms,
      signed_difference_ms,
      name = "n_records"
    )

  line_data <- agreement |>
    select(
      group,
      mean_bias_ms,
      lower_loa_ms,
      upper_loa_ms
    ) |>
    pivot_longer(
      cols = -group,
      names_to = "line_type",
      values_to = "difference"
    ) |>
    mutate(
      line_type = if_else(
        line_type == "mean_bias_ms",
        "Mean bias",
        "Limits of agreement"
      ),
      line_type = factor(
        line_type,
        levels = c(
          "Mean bias",
          "Limits of agreement"
        )
      )
    )

  # Common axes allow comparison between all four methods.

  x_range <- range(
    all_data$mean_qtc_ms,
    na.rm = TRUE
  )

  y_range <- range(
    c(
      all_data$signed_difference_ms,
      all_agreement$lower_loa_ms,
      all_agreement$upper_loa_ms,
      0
    ),
    na.rm = TRUE
  )

  x_limits <- c(
    floor(x_range[1] / 10) * 10 - 5,
    ceiling(x_range[2] / 10) * 10 + 5
  )

  y_limits <- c(
    floor(y_range[1] / 10) * 10 - 5,
    ceiling(y_range[2] / 10) * 10 + 5
  )

  size_breaks <- sort(
    unique(
      c(
        1,
        2,
        4,
        8,
        max(frequency_data$n_records)
      )
    )
  )

  size_breaks <- size_breaks[
    size_breaks <= max(frequency_data$n_records)
  ]

  p <- ggplot() +

    geom_hline(
      yintercept = 0,
      colour = "#A0AEC0",
      linewidth = 0.4
    ) +

    geom_hline(
      data = line_data,
      aes(
        yintercept = difference,
        colour = group,
        linetype = line_type
      ),
      linewidth = 0.65,
      alpha = 0.85
    ) +

    geom_point(
      data = frequency_data,
      aes(
        x = mean_qtc_ms,
        y = signed_difference_ms,
        colour = group,
        size = n_records
      ),
      alpha = 0.72
    ) +

    scale_colour_manual(
      values = GROUP_COLORS,
      name = NULL
    ) +

    scale_linetype_manual(
      values = c(
        "Mean bias" = "solid",
        "Limits of agreement" = "dashed"
      ),
      name = NULL
    ) +

    scale_size_area(
      name = "Overlapping records",
      max_size = 5.5,
      breaks = size_breaks
    ) +

    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 5)
    ) +

    scale_y_continuous(
      breaks = scales::breaks_pretty(n = 6)
    ) +

    coord_cartesian(
      xlim = x_limits,
      ylim = y_limits
    ) +

    labs(
      x = paste0(
        "Mean of recorded and ",
        method_name,
        " QTc (ms)"
      ),
      y = paste0(
        "Recorded - ",
        method_name,
        " QTc (ms)"
      )
    ) +

    guides(
      colour = guide_legend(
        order = 1,
        override.aes = list(
          size = 3,
          alpha = 1,
          linetype = 0
        )
      ),
      linetype = guide_legend(
        order = 2
      ),
      size = guide_legend(
        order = 3,
        title.position = "top",
        title.hjust = 0.5
      )
    ) +

    theme_qc(base_size = 9) +

    theme(
      legend.box = "vertical",
      legend.position = "bottom",
      legend.spacing.y = grid::unit(1, "mm")
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 120,
    height_mm = 125
  )

  print(
    agreement |>
      select(
        group,
        n_comparable,
        mean_bias_ms,
        lower_loa_ms,
        upper_loa_ms
      ),
    n = Inf,
    width = Inf
  )

  cat("\nBLAND-ALTMAN FIGURE: PASS\n")
}
