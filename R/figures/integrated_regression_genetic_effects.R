
# ============================================================
# WP4.1: Genetic effect stability
# ============================================================

source(
  "R/shared/integrated_regression_figure_functions.R"
)

model_order <- c(
  "A1", "A4", "A1H", "A5"
)

model_colors <- c(
  A1 = "#0072B2",
  A4 = "#7851A9",
  A1H = "#56B4E9",
  A5 = "#009E73"
)

d <- ir_read(
  "effects", 23L
) |>

  filter(
    effect_class == "Genetic",
    model %in% model_order
  ) |>

  mutate(

    model = factor(
      model,
      levels = rev(model_order)
    ),

    effect = factor(
      effect,
      levels = c(
        "AC vs AA",
        "CC vs AA",
        "AC vs CC"
      )
    ),

    significant = p_fdr < 0.05,

    label = sprintf(
      "%+.2f",
      estimate
    )
  )

stopifnot(nrow(d) == 12L)

ir_validate_ci(d)

label_x <- max(d$ci_upper) + 2

p <- ggplot(
  d,
  aes(
    x = estimate,
    y = model,
    colour = model
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#64748B",
    linewidth = 0.6
  ) +

  geom_errorbar(
    aes(
      xmin = ci_lower,
      xmax = ci_upper
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.85
  ) +

  geom_point(
    aes(shape = significant),
    size = 3.6,
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = label_x,
      label = label
    ),
    hjust = 0,
    size = 3.3,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ effect,
    ncol = 1
  ) +

  scale_colour_manual(
    values = model_colors,
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      "TRUE" = 19,
      "FALSE" = 1
    ),
    labels = c(
      "TRUE" = "FDR q < 0.05",
      "FALSE" = "FDR q >= 0.05"
    ),
    name = NULL
  ) +

  scale_y_discrete(
    labels = IR_LABELS
  ) +

  scale_x_continuous(
    limits = c(
      min(d$ci_lower) - 2,
      label_x + 7
    ),
    breaks = seq(-10, 20, 5)
  ) +

  labs(
    x = "Recorded QTc difference (ms; 95% CI)",
    y = NULL
  ) +

  ir_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

ir_export(
  p,
  "integrated_regression_genetic_effects",
  180,
  185
)

cat("\nINTEGRATED GENETIC EFFECTS: PASS\n")
