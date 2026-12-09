
# ============================================================
# WP4.1: Integrated model performance
# ============================================================

source(
  "R/shared/integrated_regression_figure_functions.R"
)

d <- ir_read(
  "model_comparison", 11L
) |>
  ir_classify_models() |>

  select(
    model,
    model_class,
    hr_status,
    r_squared,
    adjusted_r_squared,
    rmse,
    mae
  ) |>

  pivot_longer(
    cols = c(
      r_squared,
      adjusted_r_squared,
      rmse,
      mae
    ),
    names_to = "metric",
    values_to = "value"
  ) |>

  mutate(

    metric = factor(
      metric,
      levels = c(
        "r_squared",
        "adjusted_r_squared",
        "rmse",
        "mae"
      )
    ),

    model = factor(
      model,
      levels = rev(IR_MODELS)
    ),

    label = if_else(
      metric %in% c(
        "r_squared",
        "adjusted_r_squared"
      ),
      sprintf("%.3f", value),
      sprintf("%.2f", value)
    )
  )

stopifnot(
  nrow(d) == 44L,
  all(is.finite(d$value))
)

metric_labels <- c(
  r_squared = "R-squared",
  adjusted_r_squared = "Adjusted R-squared",
  rmse = "RMSE (ms)",
  mae = "MAE (ms)"
)

p <- ggplot(
  d,
  aes(
    x = value,
    y = model,
    colour = model_class
  )
) +

  geom_point(
    aes(shape = hr_status),
    size = 3.1,
    stroke = 1.1
  ) +

  geom_text(
    aes(label = label),
    hjust = -0.25,
    size = 2.7,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ metric,
    ncol = 2,
    scales = "free_x",
    labeller = as_labeller(metric_labels)
  ) +

  scale_colour_manual(
    values = IR_CLASS_COLORS,
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      "Without HR adjustment" = 19,
      "HR-conditional" = 17
    ),
    name = NULL
  ) +

  scale_y_discrete(
    labels = IR_LABELS
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 4),

    expand = expansion(
      mult = c(0.10, 0.35)
    )
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  guides(
    colour = guide_legend(
      order = 1,
      nrow = 1
    ),

    shape = guide_legend(
      order = 2,
      nrow = 1
    )
  ) +

  ir_theme(8.5) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold"),
    legend.box = "vertical",

    panel.spacing = grid::unit(
      1.3, "lines"
    )
  )

ir_export(
  p,
  "integrated_regression_model_performance",
  190,
  205
)

cat("\nINTEGRATED MODEL PERFORMANCE: PASS\n")
