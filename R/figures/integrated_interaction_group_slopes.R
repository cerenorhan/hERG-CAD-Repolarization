
# ============================================================
# WP4.2: Group-specific molecular slopes
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_read("contrasts", 225L) |>

  filter(
    phenotype == "Recorded QTc",
    model %in% c("I3", "I4", "I5"),
    contrast != "CAD minus Control slope"
  ) |>

  mutate(
    group = factor(
      if_else(
        contrast == "CAD slope",
        "CAD",
        "Control"
      ),
      levels = c("CAD", "Control")
    ),

    model = factor(
      model,
      levels = c("I5", "I4", "I3")
    ),

    label = sprintf("%+.2f", estimate)
  )

stopifnot(nrow(d) == 18L)

ir_validate_ci(d)

pd <- position_dodge(width = 0.55)

p <- ggplot(
  d,

  aes(
    x = estimate,
    y = model,
    colour = group,
    group = group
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
    width = 0.12,
    linewidth = 0.85,
    position = pd
  ) +

  geom_point(
    aes(shape = significant),
    position = pd,
    size = 3.4,
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = 6.8,
      label = label
    ),
    position = pd,
    fontface = "bold",
    size = 3.1,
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
    values = GROUP_COLORS,
    name = NULL
  ) +

  ii_significance() +

  scale_y_discrete(
    labels = II_MODEL_LABELS
  ) +

  scale_x_continuous(
    breaks = seq(-10, 6, 2),

    limits = c(
      min(-10, min(d$ci_lower) - 0.5),
      max(8.5, max(d$ci_upper) + 1)
    )
  ) +

  labs(
    x = "QTc difference per doubling (ms; 95% CI)",
    y = NULL
  ) +

  guides(
    colour = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  ) +

  ii_theme(9) +

  theme(
    axis.text.y = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    legend.box = "vertical"
  )

ii_export(
  p,
  "integrated_interaction_group_slopes",
  185,
  170
)

cat("\nINTEGRATED GROUP SLOPES: PASS\n")
