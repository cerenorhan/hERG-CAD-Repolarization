
# ============================================================
# WP3.7: Molecular-clinical correlation heatmap
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_read(
  "correlations", 42L
)

stopifnot(
  all(d$n == 102L),
  all(abs(d$correlation) <= 1),
  all(is.finite(d$p_fdr))
)

d <- d |>

  mutate(

    phenotype = factor(
      phenotype,
      levels = rev(ECG_PHENOTYPES)
    ),

    method = factor(
      method,
      levels = c("Pearson", "Spearman")
    ),

    label = paste0(
      sprintf("%.3f", correlation),
      if_else(p_fdr < 0.05, "*", "")
    )
  )

# Symmetric colour scale across both methods.

colour_limit <- max(
  0.40,
  ceiling(
    max(abs(d$correlation)) * 10
  ) / 10
)

text_threshold <- colour_limit * 0.70

p <- ggplot(
  d,
  aes(
    x = molecular_variable,
    y = phenotype,
    fill = correlation
  )
) +

  geom_tile(
    width = 0.96,
    height = 0.93,
    colour = "white",
    linewidth = 0.7
  ) +

  geom_text(
    aes(
      label = label,
      colour =
        abs(correlation) > text_threshold
    ),
    size = 3.1,
    fontface = "bold"
  ) +

  facet_wrap(
    ~ method,
    nrow = 1
  ) +

  scale_fill_gradient2(
    low = "#0072B2",
    mid = "#F5F7FA",
    high = "#D55E00",
    midpoint = 0,
    limits = c(
      -colour_limit,
      colour_limit
    ),
    name = "Correlation (* FDR q < 0.05)"
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "#243447"
    ),
    guide = "none"
  ) +

  scale_x_discrete(
    labels = c(
      "hERG1a" = "hERG1a",
      "hERG1b" = "hERG1b",
      "Relative isoform balance" =
        "Isoform\nbalance"
    )
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  mc_theme(9) +

  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(
      face = "bold"
    ),
    panel.spacing = grid::unit(
      1.0, "lines"
    )
  )

mc_export(
  p,
  "molecular_clinical_correlation_heatmap",
  180,
  130
)

cat(
  "\nMOLECULAR CLINICAL CORRELATION HEATMAP: PASS\n"
)
