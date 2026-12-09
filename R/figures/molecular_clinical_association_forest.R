
# ============================================================
# WP3.7: Recorded QTc molecular association forest
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_read(
  "regression_effects", 123L
) |>

  filter(
    phenotype == "Recorded QTc",
    model %in% c("E0", "E1", "E3"),
    scope == "Overall"
  )

stopifnot(
  nrow(d) == 9L,
  all(d$n == 102L)
)

ecg_validate_ci(
  d$estimate,
  d$ci_lower,
  d$ci_upper
)

d <- d |>

  mutate(
    molecular_variable = factor(
      molecular_variable,
      levels = rev(MC_MOLECULES)
    ),

    model = factor(
      model,
      levels = c("E0", "E1", "E3")
    ),

    significant =
      p_fdr < 0.05
  )

pd <- position_dodge(
  width = 0.65
)

p <- ggplot(
  d,
  aes(
    x = estimate,
    y = molecular_variable,
    colour = model,
    group = model
  )
) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_errorbar(
    aes(
      xmin = ci_lower,
      xmax = ci_upper
    ),
    orientation = "y",
    position = pd,
    width = 0.13,
    linewidth = 0.8
  ) +

  geom_point(
    aes(shape = significant),
    position = pd,
    size = 3.5,
    stroke = 1
  ) +

  scale_colour_manual(
    values = MC_MODEL_COLORS,
    labels = MC_MODEL_LABELS,
    name = NULL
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
    labels = MC_SHORT_LABELS
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(
      n = 7
    ),

    expand = expansion(
      mult = c(0.08, 0.08)
    )
  ) +

  labs(
    x = "QTc difference per doubling (ms; 95% CI)",
    y = NULL
  ) +

  guides(
    colour = guide_legend(
      order = 1,
      nrow = 2
    ),

    shape = guide_legend(
      order = 2,
      nrow = 1
    )
  ) +

  mc_theme(10) +

  theme(
    panel.grid.major.y =
      element_blank(),

    axis.text.y =
      element_text(face = "bold"),

    legend.box = "vertical"
  )

mc_export(
  p,
  "molecular_clinical_association_forest",
  175,
  120
)

cat(
  "\nMOLECULAR CLINICAL ASSOCIATION FOREST: PASS\n"
)
