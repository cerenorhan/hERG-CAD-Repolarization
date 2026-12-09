
# ============================================================
# WP3.7: Molecular interaction sensitivity across QTc formulas
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_read(
  "regression_effects", 123L
) |>

  filter(
    model == "E2",
    scope == "CAD minus Control",
    phenotype %in% ECG_QTC
  )

stopifnot(
  nrow(d) == 15L,
  all(d$n == 102L)
)

ecg_validate_ci(
  d$estimate,
  d$ci_lower,
  d$ci_upper
)

d <- d |>

  mutate(
    phenotype = factor(
      phenotype,
      levels = rev(ECG_QTC)
    ),

    significant =
      p_fdr < 0.05,

    effect_label = sprintf(
      "%+.2f",
      estimate
    )
  )

label_x <- max(d$ci_upper) + 3

p <- ggplot(
  d,
  aes(
    x = estimate,
    y = phenotype,
    colour = molecular_variable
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
    width = 0.13,
    linewidth = 0.85
  ) +

  geom_point(
    aes(shape = significant),
    size = 3.4,
    stroke = 1
  ) +

  geom_text(
    aes(
      x = label_x,
      label = effect_label
    ),
    hjust = 0,
    size = 3,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ molecular_variable,
    ncol = 1,
    labeller = as_labeller(
      MC_SHORT_LABELS
    )
  ) +

  scale_colour_manual(
    values = MC_COLORS,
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

  scale_x_continuous(
    limits = c(
      min(d$ci_lower) - 3,
      label_x + 12
    ),

    breaks = scales::breaks_pretty(
      n = 7
    )
  ) +

  labs(
    x = paste0(
      "CAD minus Control molecular slope",
      " (ms; 95% CI)"
    ),

    y = NULL
  ) +

  mc_theme(9) +

  theme(
    panel.grid.major.y =
      element_blank(),

    axis.text.y =
      element_text(face = "bold")
  )

mc_export(
  p,
  "molecular_clinical_qtc_sensitivity",
  180,
  205
)

cat(
  "\nMOLECULAR CLINICAL QTC SENSITIVITY: PASS\n"
)
