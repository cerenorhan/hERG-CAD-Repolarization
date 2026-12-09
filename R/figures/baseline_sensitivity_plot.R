
# ============================================================
# Script: baseline_sensitivity_plot.R
# Purpose: Sensitivity of clinical effects to flagged values
# ============================================================

source("R/shared/baseline_figure_functions.R")

data <- read_baseline(
  "baseline_clinical_sensitivity.csv"
) |>
  mutate(

    short_label = unname(
      BASELINE_LABELS[variable]
    ),

    variable_label = factor(
      short_label,
      levels = rev(
        c(
          "HbA1c",
          "Total cholesterol",
          "HDL-C",
          "LDL-C"
        )
      )
    ),

    y_position = as.integer(
      variable_label
    )
  )

stopifnot(
  nrow(data) == 4L,
  !anyNA(data$variable_label)
)

plot_data <- bind_rows(

  data |>
    transmute(
      variable_label,
      y_position,
      analysis = "All measurements",
      effect = primary_rank_biserial,
      p_value = primary_p_nominal,
      n_cad = primary_n_cad,
      n_control = primary_n_control
    ),

  data |>
    transmute(
      variable_label,
      y_position,
      analysis = "QC-filtered",
      effect = sensitivity_rank_biserial,
      p_value = sensitivity_p_nominal,
      n_cad = sensitivity_n_cad,
      n_control = sensitivity_n_control
    )

) |>
  mutate(

    analysis = factor(
      analysis,
      levels = c(
        "All measurements",
        "QC-filtered"
      )
    ),

    y_plot = y_position +
      if_else(
        analysis == "All measurements",
        0.16,
        -0.16
      ),

    effect_label = sprintf(
      "%+.3f",
      effect
    ),

    statistics_label = sprintf(
      "%d / %d     p = %s",
      n_cad,
      n_control,
      format_baseline_p(p_value)
    )
  )

stopifnot(
  nrow(plot_data) == 8L,
  all(is.finite(plot_data$effect))
)

analysis_colors <- c(
  "All measurements" = "#64748B",
  "QC-filtered" = "#7851A9"
)

p <- ggplot() +

  geom_vline(
    xintercept = 0,
    colour = "#94A3B8",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_segment(
    data = data,
    aes(
      x = primary_rank_biserial,
      xend = sensitivity_rank_biserial,
      y = y_position + 0.16,
      yend = y_position - 0.16
    ),
    colour = "#B8C4D0",
    linewidth = 1.1
  ) +

  geom_point(
    data = plot_data,
    aes(
      x = effect,
      y = y_plot,
      colour = analysis,
      shape = analysis
    ),
    size = 3.8,
    stroke = 1.1
  ) +

  geom_text(
    data = plot_data,
    aes(
      x = effect,
      y = y_plot,
      label = effect_label,
      hjust = if_else(
        effect < 0,
        1.2,
        -0.2
      )
    ),
    size = 3.0,
    colour = "#243447",
    fontface = "bold"
  ) +

  geom_text(
    data = plot_data,
    aes(
      x = 0.51,
      y = y_plot,
      label = statistics_label,
      colour = analysis
    ),
    hjust = 0,
    size = 2.8,
    family = "Liberation Sans",
    show.legend = FALSE
  ) +

  annotate(
    "text",
    x = 0.51,
    y = 4.62,
    label = "CAD / Control     Nominal p",
    hjust = 0,
    fontface = "bold",
    size = 2.8,
    colour = "#243447"
  ) +

  scale_colour_manual(
    values = analysis_colors,
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      "All measurements" = 1,
      "QC-filtered" = 19
    ),
    name = NULL
  ) +

  scale_y_continuous(
    breaks = 1:4,
    labels = levels(data$variable_label),
    limits = c(0.5, 4.85),
    expand = expansion(mult = 0)
  ) +

  scale_x_continuous(
    breaks = seq(-0.4, 0.4, by = 0.2),
    limits = c(-0.5, 1.08),
    expand = expansion(mult = 0)
  ) +

  labs(
    x = "Rank-biserial correlation",
    y = NULL,

    caption = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(

    panel.grid.major.y = element_blank(),

    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 10
    ),

    legend.position = "bottom",

    plot.caption = ggplot2::element_blank(),

    plot.margin = margin(
      8, 12, 8, 8
    )
  )

save_baseline_figure(
  plot = p,
  filename = "baseline_sensitivity_plot",
  width_mm = 180,
  height_mm = 110
)

cat("\nBASELINE CLINICAL SENSITIVITY\n")

print(
  plot_data |>
    select(
      variable_label,
      analysis,
      n_cad,
      n_control,
      effect,
      p_value
    ),
  n = Inf,
  width = Inf
)

cat("\nBASELINE SENSITIVITY FIGURE: PASS\n")
