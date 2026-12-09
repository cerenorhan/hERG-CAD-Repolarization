
# ============================================================
# WP4.1: Molecular effect stability
# ============================================================

source(
  "R/shared/integrated_regression_figure_functions.R"
)

model_order <- c(
  "A2", "A3", "A4", "A3H", "A5"
)

model_labels <- c(
  A2 = "A2: Single isoform",
  A3 = "A3: Joint isoforms",
  A4 = "A4: Integrated",
  A3H = "A3H: Joint isoforms + HR",
  A5 = "A5: Integrated + HR"
)

model_colors <- c(
  A2 = "#94A3B8",
  A3 = "#0072B2",
  A4 = "#7851A9",
  A3H = "#56B4E9",
  A5 = "#009E73"
)

d <- ir_read(
  "effects", 23L
) |>

  filter(
    effect_class == "Molecular",
    effect %in% c("hERG1a", "hERG1b")
  ) |>

  mutate(

    model_display = if_else(
      model %in% c("A2a", "A2b"),
      "A2",
      as.character(model)
    ),

    model_display = factor(
      model_display,
      levels = rev(model_order)
    ),

    effect = factor(
      effect,
      levels = c("hERG1a", "hERG1b")
    ),

    significant = p_fdr < 0.05,

    label = sprintf(
      "%+.2f",
      estimate
    )
  )

stopifnot(
  nrow(d) == 10L,
  !anyNA(d$model_display)
)

ir_validate_ci(d)

label_x <- max(d$ci_upper) + 0.45

p <- ggplot(
  d,
  aes(
    x = estimate,
    y = model_display,
    colour = model_display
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
    size = 3.7,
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
    labels = model_labels
  ) +

  scale_x_continuous(
    limits = c(
      min(d$ci_lower) - 0.3,
      label_x + 0.95
    ),
    breaks = seq(-3, 2, 1)
  ) +

  labs(
    x = "QTc difference per doubling (ms; 95% CI)",
    y = NULL
  ) +

  ir_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

ir_export(
  p,
  "integrated_regression_molecular_effects",
  180,
  150
)

cat("\nINTEGRATED MOLECULAR EFFECTS: PASS\n")
