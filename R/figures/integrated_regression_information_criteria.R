
# ============================================================
# WP4.1: Model information criteria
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
    delta_AIC,
    delta_AICc,
    delta_BIC
  ) |>

  pivot_longer(
    cols = starts_with("delta_"),
    names_to = "criterion",
    values_to = "delta"
  ) |>

  mutate(

    criterion = factor(
      criterion,
      levels = c(
        "delta_AIC",
        "delta_AICc",
        "delta_BIC"
      )
    ),

    model = factor(
      model,
      levels = rev(IR_MODELS)
    ),

    label = sprintf("%.2f", delta)
  )

stopifnot(
  nrow(d) == 33L,
  all(d$delta >= 0)
)

criterion_labels <- c(
  delta_AIC = "Delta AIC",
  delta_AICc = "Delta AICc",
  delta_BIC = "Delta BIC"
)

upper <- max(d$delta) * 1.25

p <- ggplot(
  d,
  aes(
    x = delta,
    y = model,
    colour = model_class
  )
) +

  geom_vline(
    xintercept = 2,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_segment(
    aes(
      x = 0,
      xend = delta,
      yend = model
    ),
    linewidth = 0.9,
    alpha = 0.65
  ) +

  geom_point(
    aes(shape = hr_status),
    size = 3,
    stroke = 1
  ) +

  geom_text(
    aes(label = label),
    hjust = -0.25,
    size = 2.7,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ criterion,
    nrow = 1,
    labeller = as_labeller(
      criterion_labels
    )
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
    limits = c(-1, upper),
    breaks = seq(0, 40, 10)
  ) +

  labs(
    x = "Difference from minimum criterion",
    y = NULL
  ) +

  guides(
    colour = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  ) +

  ir_theme(8.5) +

  theme(
    axis.text.y = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    legend.box = "vertical"
  )

ir_export(
  p,
  "integrated_regression_information_criteria",
  190,
  145
)

cat("\nINTEGRATED INFORMATION CRITERIA: PASS\n")
