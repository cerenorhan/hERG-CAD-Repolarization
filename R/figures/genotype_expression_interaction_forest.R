
# ============================================================
# WP3.5: Direct genotype-by-CAD interaction contrasts
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

d <- ge_read(
  "interaction",
  9L
)

stopifnot(

  all(d$n == 130L),

  all(
    table(
      d$outcome,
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

    contrast = factor(
      contrast,
      levels = rev(GE_CONTRASTS)
    ),

    ratio_label = sprintf(
      "%.2f",
      ratio
    )
  )

label_x <- max(
  d$ratio_ci_upper
) * 1.2

p <- ggplot(

  d,

  aes(
    x = ratio,
    y = contrast,
    colour = outcome
  )

) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "#64748B",
    linewidth = 0.6
  ) +

  geom_errorbar(

    aes(
      xmin = ratio_ci_lower,
      xmax = ratio_ci_upper
    ),

    orientation = "y",
    width = 0.14,
    linewidth = 0.8
  ) +

  geom_point(
    shape = 1,
    size = 3.3,
    stroke = 1.1
  ) +

  geom_text(

    aes(
      x = label_x,
      label = ratio_label
    ),

    hjust = 0,
    size = 3,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ outcome,
    ncol = 1
  ) +

  scale_colour_manual(
    values = GE_OUTCOME_COLORS,
    guide = "none"
  ) +

  scale_x_log10(

    breaks = 4^(-3:3),

    labels = ge_ratio_labels,

    limits = c(

      min(d$ratio_ci_lower) * 0.85,

      label_x * 1.5
    )
  ) +

  labs(
    x = "Ratio of genotype GMRs (CAD / Control; 95% CI)",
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
  "genotype_expression_interaction_forest",
  width_mm = 175,
  height_mm = 155
)

cat("\nGENOTYPE EXPRESSION INTERACTION FOREST: PASS\n")
