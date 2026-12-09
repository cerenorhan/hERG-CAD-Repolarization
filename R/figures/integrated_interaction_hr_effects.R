
# ============================================================
# WP4.2: Group-dependent heart rate effects
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_read("hr_effects", 45L) |>

  mutate(
    phenotype = factor(
      phenotype,
      levels = rev(II_PHENOTYPES)
    )
  )

ir_validate_ci(d)

slopes <- d |>

  filter(
    contrast !=
      "CAD minus Control HR slope"
  ) |>

  mutate(
    group = factor(

      if_else(
        contrast == "CAD HR slope",
        "CAD",
        "Control"
      ),

      levels = c("CAD", "Control")
    )
  )

interactions <- d |>

  filter(
    contrast ==
      "CAD minus Control HR slope"
  )

stopifnot(
  nrow(slopes) == 30L,
  nrow(interactions) == 15L
)

pd <- position_dodge(
  width = 0.55
)

common_limits <- c(
  min(d$ci_lower, 0) - 0.2,
  max(d$ci_upper, 0) + 0.2
)

p1 <- ggplot(
  slopes,

  aes(
    x = estimate,
    y = phenotype,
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
    position = pd,
    width = 0.13,
    linewidth = 0.75
  ) +

  geom_point(
    aes(shape = significant),
    position = pd,
    size = 2.8,
    stroke = 1.0
  ) +

  facet_wrap(
    ~ molecule,
    nrow = 1,

    labeller = as_labeller(
      II_MOLECULE_LABELS
    )
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  ii_significance() +

  scale_x_continuous(
    limits = common_limits,
    breaks = seq(-2, 3, 1)
  ) +

  labs(
    title = "Group-specific heart rate slopes",
    x = "QTc difference per bpm (ms; 95% CI)",
    y = NULL
  ) +

  guides(
    colour = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  ) +

  ii_theme(8.5) +

  theme(
    panel.grid.major.y = element_blank(),
    legend.box = "vertical"
  )

p2 <- ggplot(
  interactions,

  aes(
    x = estimate,
    y = phenotype,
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
    linewidth = 0.8
  ) +

  geom_point(
    aes(shape = significant),
    size = 3.1,
    stroke = 1
  ) +

  facet_wrap(
    ~ molecule,
    nrow = 1,

    labeller = as_labeller(
      II_MOLECULE_LABELS
    )
  ) +

  scale_colour_manual(
    values = II_COLORS,
    guide = "none"
  ) +

  ii_significance() +

  scale_x_continuous(
    limits = common_limits,
    breaks = seq(-2, 3, 1)
  ) +

  labs(
    title = "Direct heart rate x CAD interaction",
    x = "CAD minus Control HR slope (ms/bpm; 95% CI)",
    y = NULL
  ) +

  ii_theme(8.5) +

  theme(
    panel.grid.major.y = element_blank(),

    legend.position = "none"
  )

p <- ii_stack(
  list(p1, p2),

  heights = c(1.2, 1)
)

ii_export(
  p,
  "integrated_interaction_hr_effects",
  190,
  180
)

cat("\nGROUP-DEPENDENT HEART RATE EFFECTS: PASS\n")
