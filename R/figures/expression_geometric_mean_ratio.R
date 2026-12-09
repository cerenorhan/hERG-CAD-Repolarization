
# ============================================================
# Script: expression_geometric_mean_ratio.R
# ============================================================

source(
  "R/shared/expression_statistics_figure_functions.R"
)

data <- read_expression_stats(
  "differential_expression_models.csv"
) |>
  mutate(
    isoform = factor(
      isoform,
      levels = c("hERG1a", "hERG1b")
    ),

    model = factor(
      model,
      levels = c("M0", "M1")
    ),

    model_label = factor(
      model,
      levels = c("M1", "M0"),
      labels = c(
        "M1: Age + sex",
        "M0: Unadjusted"
      )
    ),

    ratio_label = sprintf("%.3f", ratio)
  )

stopifnot(
  nrow(data) == 4L,
  all(data$ratio > 0),
  all(data$ratio_ci_lower > 0),
  all(data$ratio_ci_lower <= data$ratio),
  all(data$ratio_ci_upper >= data$ratio)
)

p <- ggplot(
  data,
  aes(
    x = ratio,
    y = model_label,
    colour = model
  )
) +

  geom_vline(
    xintercept = 1,
    colour = "#64748B",
    linewidth = 0.7,
    linetype = "dashed"
  ) +

  geom_errorbar(
    aes(
      xmin = ratio_ci_lower,
      xmax = ratio_ci_upper
    ),
    orientation = "y",
    width = 0.12,
    linewidth = 0.9
  ) +

  geom_point(
    size = 3.8,
    shape = 21,
    fill = "white",
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = 1.13,
      label = ratio_label
    ),
    hjust = 0,
    fontface = "bold",
    size = 3.4
  ) +

  facet_wrap(
    vars(isoform),
    ncol = 1
  ) +

  scale_colour_manual(
    values = EXPRESSION_MODEL_COLORS,
    labels = c(
      "Unadjusted",
      "Age- and sex-adjusted"
    ),
    name = NULL
  ) +

  scale_x_continuous(
    trans = "log2",
    breaks = c(
      0.125, 0.25, 0.5, 1, 2
    ),
    labels = c(
      "0.125", "0.25", "0.5", "1", "2"
    ),
    limits = c(0.10, 2.1)
  ) +

  labs(
    x = "Geometric mean ratio (95% CI)",
    y = NULL,

    caption = NULL
  ) +

  expression_forest_theme()

save_expression_statistics_figure(
  plot = p,
  filename = "expression_geometric_mean_ratio",
  width_mm = 155,
  height_mm = 110
)

cat("\nGEOMETRIC MEAN RATIO FIGURE: PASS\n")
