
# ============================================================
# WP4.2: Molecular interaction effect stability
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_read("effects", 75L) |>

  filter(phenotype == "Recorded QTc") |>

  mutate(
    model = factor(
      model,
      levels = rev(II_MODELS)
    ),

    label = paste0(
      sprintf("%+.2f", estimate),
      "  |  q = ",
      ii_format_q(p_fdr)
    )
  )

stopifnot(nrow(d) == 15L)

ir_validate_ci(d)

rng <- range(
  d$ci_lower,
  d$ci_upper,
  0
)

span <- diff(rng)

label_x <- rng[2] + 0.07 * span

p <- ggplot(
  d,

  aes(
    x = estimate,
    y = model,
    colour = molecule
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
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
    size = 3.4,
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = label_x,
      label = label
    ),
    hjust = 0,
    fontface = "bold",
    size = 2.7,
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ molecule,
    ncol = 1,

    labeller = as_labeller(
      II_MOLECULE_LABELS
    )
  ) +

  scale_colour_manual(
    values = II_COLORS,
    guide = "none"
  ) +

  ii_significance() +

  scale_y_discrete(
    labels = II_MODEL_LABELS
  ) +

  scale_x_continuous(
    limits = c(
      rng[1] - 1,
      label_x + 0.65 * span
    ),

    breaks = seq(-10, 10, 5)
  ) +

  labs(
    x = "CAD minus Control molecular slope (ms; 95% CI)",
    y = NULL
  ) +

  ii_theme(8.5) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

ii_export(
  p,
  "integrated_interaction_effect_stability",
  190,
  210
)

cat("\nINTERACTION EFFECT STABILITY: PASS\n")
