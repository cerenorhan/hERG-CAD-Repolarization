
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_agreement_plot_functions.R
# Purpose: Visualize QTc mean bias and limits of agreement
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(scales)
})

source("R/shared/qc_figure_export.R")

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Define plotting function
# ------------------------------------------------------------

plot_qtc_agreement <- function(
  selected_groups = c("CAD", "Control"),
  filename,
  width_mm = 150,
  height_mm = 100
) {

  input_file <- "results/qc/qtc_method_agreement.csv"

  stopifnot(file.exists(input_file))

  agreement <- read.csv(
    input_file,
    stringsAsFactors = FALSE
  ) |>
    as_tibble() |>
    filter(scope %in% selected_groups)

  method_order <- c(
    "Bazett",
    "Fridericia",
    "Framingham",
    "Hodges"
  )

  # ----------------------------------------------------------
  # 2. Prepare plotting data
  # ----------------------------------------------------------

  plot_data <- agreement |>
    mutate(

      group = factor(
        scope,
        levels = selected_groups
      ),

      method = factor(
        method,
        levels = rev(method_order)
      ),

      y_base = as.integer(method),

      y_position = if (
        length(selected_groups) == 2L
      ) {
        y_base + if_else(
          group == "CAD",
          0.16,
          -0.16
        )
      } else {
        as.numeric(y_base)
      }
    )

  stopifnot(
    nrow(plot_data) ==
      4L * length(selected_groups),

    !anyDuplicated(
      plot_data[c("group", "method")]
    ),

    !anyNA(plot_data$method),

    all(is.finite(plot_data$mean_bias_ms)),
    all(is.finite(plot_data$lower_loa_ms)),
    all(is.finite(plot_data$upper_loa_ms)),

    all(
      plot_data$lower_loa_ms <=
        plot_data$mean_bias_ms
    ),

    all(
      plot_data$upper_loa_ms >=
        plot_data$mean_bias_ms
    )
  )

  # ----------------------------------------------------------
  # 3. Define group labels
  # ----------------------------------------------------------

  group_sizes <- plot_data |>
    distinct(
      group,
      n_comparable
    ) |>
    arrange(group)

  stopifnot(
    nrow(group_sizes) == length(selected_groups)
  )

  group_labels <- setNames(

    sprintf(
      "%s (n = %d)",
      group_sizes$group,
      group_sizes$n_comparable
    ),

    as.character(group_sizes$group)
  )

  # ----------------------------------------------------------
  # 4. Determine axis limits
  # ----------------------------------------------------------

  axis_range <- range(
    c(
      plot_data$lower_loa_ms,
      plot_data$upper_loa_ms,
      0
    )
  )

  axis_step <- if (
    length(selected_groups) == 2L
  ) {
    25
  } else {
    10
  }

  x_limits <- c(

    floor(axis_range[1] / axis_step) * axis_step,

    ceiling(axis_range[2] / axis_step) * axis_step
  )

  # ----------------------------------------------------------
  # 5. Generate agreement plot
  # ----------------------------------------------------------

  p <- ggplot(
    plot_data,
    aes(colour = group)
  ) +

    # Zero difference reference line.

    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "#64748B",
      linewidth = 0.65
    ) +

    # Horizontal limits of agreement.

    geom_segment(
      aes(
        x = lower_loa_ms,
        xend = upper_loa_ms,
        y = y_position,
        yend = y_position
      ),
      linewidth = 0.85,
      lineend = "round"
    ) +

    # Lower limit end caps.

    geom_segment(
      aes(
        x = lower_loa_ms,
        xend = lower_loa_ms,
        y = y_position - 0.075,
        yend = y_position + 0.075
      ),
      linewidth = 0.65
    ) +

    # Upper limit end caps.

    geom_segment(
      aes(
        x = upper_loa_ms,
        xend = upper_loa_ms,
        y = y_position - 0.075,
        yend = y_position + 0.075
      ),
      linewidth = 0.65
    ) +

    # Mean bias estimates.

    geom_point(
      aes(
        x = mean_bias_ms,
        y = y_position
      ),
      shape = 21,
      fill = "white",
      size = 2.5,
      stroke = 0.9
    ) +

    scale_colour_manual(
      values = GROUP_COLORS,
      breaks = selected_groups,
      labels = group_labels,
      name = NULL
    ) +

    scale_x_continuous(
      breaks = seq(
        x_limits[1],
        x_limits[2],
        by = axis_step
      ),
      expand = expansion(
        mult = c(0.03, 0.04)
      )
    ) +

    scale_y_continuous(
      breaks = seq_along(method_order),
      labels = rev(method_order),
      expand = expansion(add = 0.5)
    ) +

    coord_cartesian(
      xlim = x_limits
    ) +

    labs(
      x = "Recorded - calculated QTc (ms)",
      y = NULL
    ) +

    guides(
      colour = guide_legend(
        override.aes = list(
          shape = 21,
          size = 3,
          fill = "white",
          linewidth = 0.8
        )
      )
    ) +

    theme_qc(base_size = 10) +

    theme(

      panel.grid.major.y = element_blank(),

      panel.grid.minor = element_blank(),

      axis.line.y = element_blank(),

      axis.ticks.y = element_blank(),

      axis.text.y = element_text(
        face = "bold",
        size = 10,
        colour = "#243447",
        margin = margin(r = 5)
      ),

      axis.text.x = element_text(
        size = 9,
        colour = "#243447"
      ),

      axis.title.x = element_text(
        size = 10,
        face = "bold",
        margin = margin(t = 6)
      ),

      legend.position = "bottom",

      legend.text = element_text(
        size = 9
      ),

      legend.key.width = grid::unit(
        9,
        "mm"
      ),

      plot.margin = margin(
        8, 8, 6, 7
      )
    )

  # ----------------------------------------------------------
  # 6. Export publication-quality figures
  # ----------------------------------------------------------

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = width_mm,
    height_mm = height_mm
  )

  # ----------------------------------------------------------
  # 7. Report agreement statistics
  # ----------------------------------------------------------

  cat("\nQTc AGREEMENT STATISTICS\n")

  print(

    plot_data |>
      select(
        group,
        method,
        n_comparable,
        mean_bias_ms,
        lower_loa_ms,
        upper_loa_ms
      ) |>
      mutate(
        loa_width_ms =
          upper_loa_ms - lower_loa_ms
      ),

    n = Inf,
    width = Inf
  )

  cat("\nPLOTTING NOTES\n")
  cat("- Points represent group-specific mean bias.\n")
  cat("- Horizontal intervals represent limits of agreement.\n")
  cat("- Limits of agreement are not confidence intervals.\n")
  cat("- All estimates are descriptive quality control results.\n")
  cat("- Recorded ECG measurements were not modified.\n")

  cat("\nQTc AGREEMENT SUMMARY FIGURE: PASS\n")
}

# ============================================================
# End of script
# ============================================================
