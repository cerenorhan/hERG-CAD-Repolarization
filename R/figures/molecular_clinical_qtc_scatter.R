
# ============================================================
# WP3.7: Observed molecular expression and recorded QTc
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_long_data()

stopifnot(
  nrow(d) == 306L
)

cor_ref <- mc_read(
  "correlations", 42L
) |>

  filter(
    phenotype == "Recorded QTc",
    method == "Pearson"
  )

# Confirm that the displayed observations
# reproduce the exported correlations.

for (m in MC_MOLECULES) {

  a <- d |>
    filter(molecular_variable == m)

  r <- cor_ref$correlation[
    cor_ref$molecular_variable == m
  ]

  stopifnot(
    length(r) == 1L,
    abs(cor(a$x, a$y) - r) < 1e-8
  )
}

strip_labels <- setNames(

  sprintf(
    "%s\nPooled Pearson r = %.3f",
    MC_SHORT_LABELS[
      as.character(cor_ref$molecular_variable)
    ],
    cor_ref$correlation
  ),

  as.character(cor_ref$molecular_variable)
)

p <- ggplot(
  d,
  aes(x = x, y = y)
) +

  # Pooled unadjusted OLS fit.

  geom_smooth(
    aes(group = 1),
    method = "lm",
    formula = y ~ x,
    colour = "#64748B",
    linewidth = 0.7,
    linetype = "dashed",
    se = FALSE
  ) +

  geom_point(
    aes(
      colour = group,
      shape = group
    ),
    size = 2.0,
    alpha = 0.65,
    stroke = 0.7
  ) +

  facet_wrap(
    ~ molecular_variable,
    nrow = 1,
    scales = "free_x",
    labeller = as_labeller(
      strip_labels
    )
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL,
    breaks = c("CAD", "Control")
  ) +

  scale_shape_manual(
    values = c(
      CAD = 19,
      Control = 17
    ),
    name = NULL,
    breaks = c("CAD", "Control")
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5)
  ) +

  labs(
    x = "Log2 molecular expression / relative ratio",
    y = "Recorded QTc (ms)"
  ) +

  mc_theme(9) +

  theme(
    panel.spacing = grid::unit(
      1.1, "lines"
    ),

    legend.position = "bottom"
  )

mc_export(
  p,
  "molecular_clinical_qtc_scatter",
  180,
  105
)

cat("\nMOLECULAR CLINICAL QTC SCATTER: PASS\n")
