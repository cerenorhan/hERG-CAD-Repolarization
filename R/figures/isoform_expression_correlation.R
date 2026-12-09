
# ============================================================
# Script: isoform_expression_correlation.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

data <- read_expression_data() |>
  filter(
    is.finite(herg1a_log2),
    is.finite(herg1b_log2)
  )

correlation_data <- read_expression_qc(
  "isoform_correlation_summary.csv"
) |>
  filter(
    scope %in% c("CAD", "Control"),
    expression_scale == "Log2"
  )

stopifnot(nrow(correlation_data) == 2L)

plot_data <- data |>
  count(
    group,
    herg1a_log2,
    herg1b_log2,
    name = "record_count"
  )

stopifnot(
  sum(plot_data$record_count) == nrow(data)
)

facet_labels <- setNames(
  sprintf(
    "%s (n = %d)\nPearson r = %.3f | Spearman rho = %.3f",
    correlation_data$scope,
    correlation_data$n_comparable,
    correlation_data$pearson_r,
    correlation_data$spearman_rho
  ),
  correlation_data$scope
)

p <- ggplot(
  plot_data,
  aes(
    x = herg1a_log2,
    y = herg1b_log2,
    colour = group
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "#CBD5E1",
    linewidth = 0.45,
    linetype = "dashed"
  ) +

  geom_vline(
    xintercept = 0,
    colour = "#CBD5E1",
    linewidth = 0.45,
    linetype = "dashed"
  ) +

  geom_point(
    aes(
      size = record_count,
      fill = group
    ),
    shape = 21,
    alpha = 0.72,
    stroke = 0.45
  ) +

  geom_smooth(
    data = data,
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.8
  ) +

  facet_wrap(
    vars(group),
    nrow = 1,
    labeller = as_labeller(facet_labels)
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_size_area(
    max_size = 4.8,
    breaks = sort(unique(plot_data$record_count)),
    name = "Records per coordinate"
  ) +

  guides(
    size = guide_legend(
      override.aes = list(
        colour = "#475569",
        fill = "#94A3B8",
        alpha = 0.8
      )
    )
  ) +

  labs(
    x = expression(
      "hERG1a relative expression (" * log[2] * ")"
    ),
    y = expression(
      "hERG1b relative expression (" * log[2] * ")"
    )
  ) +

  theme_qc(base_size = 10) +

  theme(
    strip.background = element_rect(
      fill = "#F1F5F9",
      colour = NA
    ),

    strip.text = element_text(
      face = "bold",
      size = 8.5,
      lineheight = 1.1
    ),

    panel.spacing = grid::unit(6, "mm"),
    legend.position = "bottom"
  )

save_qc_figure(
  plot = p,
  filename = "isoform_expression_correlation",
  width_mm = 175,
  height_mm = 110
)

cat("\nISOFORM CORRELATION SUMMARY\n")
print(
  correlation_data,
  n = Inf,
  width = Inf
)

cat("\nPLOTTING NOTES\n")
cat("- Point area represents the number of records.\n")
cat("- Regression lines are descriptive.\n")
cat("- Regression lines use all original observations.\n")
cat("- No confidence intervals are displayed.\n")

cat("\nISOFORM CORRELATION FIGURE: PASS\n")
