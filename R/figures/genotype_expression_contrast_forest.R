
# ============================================================
# WP3.5: Adjusted genotype contrast forest plot
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

d <- ge_read(
  "contrasts",
  36L
) |>

  filter(
    model %in% c("M1", "M2")
  )

stopifnot(

  nrow(d) == 27L,

  all(d$n == 130L),

  all(
    table(
      d$outcome,
      d$scope,
      d$contrast
    ) == 1L
  )
)

ge_validate_ci(
  d$ratio,
  d$ratio_ci_lower,
  d$ratio_ci_upper
)

d <- d |>

  mutate(

    scope = factor(
      scope,
      levels = c(
        "Overall",
        "CAD",
        "Control"
      )
    ),

    contrast = factor(
      contrast,
      levels = rev(GE_CONTRASTS)
    ),

    y_pos = as.integer(contrast) +

      case_when(
        scope == "Overall" ~ 0.23,
        scope == "CAD" ~ 0,
        TRUE ~ -0.23
      ),

    ratio_label = sprintf(
      "%.2f",
      ratio
    )
  )

label_x <- max(
  d$ratio_ci_upper
) * 1.17

p <- ggplot(

  d,

  aes(
    x = ratio,
    y = y_pos,
    colour = scope
  )

) +

  geom_vline(
    xintercept = 1,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_errorbar(

    aes(
      xmin = ratio_ci_lower,
      xmax = ratio_ci_upper
    ),

    orientation = "y",
    width = 0.11,
    linewidth = 0.75
  ) +

  geom_point(

    aes(shape = scope),

    size = 2.8,
    stroke = 0.9
  ) +

  geom_text(

    aes(
      x = label_x,
      label = ratio_label
    ),

    hjust = 0,
    size = 2.6,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ outcome,
    ncol = 1
  ) +

  scale_colour_manual(

    values = GE_SCOPE_COLORS,

    name = NULL,

    labels = c(
      Overall = "Overall (M1)",
      CAD = "CAD (M2)",
      Control = "Control (M2)"
    )
  ) +

  scale_shape_manual(

    values = c(
      Overall = 19,
      CAD = 1,
      Control = 1
    ),

    name = NULL,

    labels = c(
      Overall = "Overall (M1)",
      CAD = "CAD (M2)",
      Control = "Control (M2)"
    )
  ) +

  scale_y_continuous(

    breaks = 1:3,

    labels = rev(
      GE_CONTRASTS
    ),

    limits = c(
      0.55, 3.45
    )
  ) +

  scale_x_log10(

    breaks = 4^(-3:3),

    labels = ge_ratio_labels,

    limits = c(

      min(d$ratio_ci_lower) * 0.85,

      label_x * 1.65
    )
  ) +

  labs(
    x = "Geometric mean ratio (95% CI)",
    y = NULL
  ) +

  ge_theme(9) +

  theme(

    panel.grid.major.y = element_blank(),

    panel.grid.minor = element_blank(),

    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold"
    )
  )

ge_export(
  p,
  "genotype_expression_contrast_forest",
  width_mm = 175,
  height_mm = 190
)

cat("\nGENOTYPE EXPRESSION CONTRAST FOREST: PASS\n")
