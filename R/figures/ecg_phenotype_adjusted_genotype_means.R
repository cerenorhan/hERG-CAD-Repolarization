
# ============================================================
# WP3.6: Adjusted genotype-specific QTc estimates
# Revised genotype labels and figure layout
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

d <- ecg_read(
  "adjusted_means",
  44L
) |>
  filter(model == "G2")

stopifnot(
  nrow(d) == 30L,
  all(d$model_n == 102L),
  all(d$reference_n == 102L),
  all(
    table(
      droplevels(d$phenotype),
      d$group,
      d$genotype
    ) == 1L
  )
)

ecg_validate_ci(
  d$adjusted_mean,
  d$ci_lower,
  d$ci_upper
)

d <- d |>
  mutate(
    phenotype = factor(
      phenotype,
      levels = ECG_QTC
    ),

    genotype = factor(
      genotype,
      levels = GE_GENOTYPES
    ),

    cell_status = if_else(
      observed_cell_n < 5,
      "Sparse cell (n < 5)",
      "Cell n >= 5"
    )
  )

# ------------------------------------------------------------
# Generate genotype labels from observed sample sizes
# ------------------------------------------------------------

counts <- d |>
  distinct(
    genotype,
    group,
    observed_cell_n
  ) |>
  pivot_wider(
    names_from = group,
    values_from = observed_cell_n
  ) |>
  arrange(genotype)

stopifnot(
  nrow(counts) == 3L,
  sum(counts$CAD) == 58L,
  sum(counts$Control) == 44L
)

genotype_labels <- setNames(
  sprintf(
    "%s\nCAD: n=%d\nControl: n=%d",
    counts$genotype,
    counts$CAD,
    counts$Control
  ),
  as.character(counts$genotype)
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

pd <- position_dodge(width = 0.45)

p <- ggplot(
  d,
  aes(
    x = genotype,
    y = adjusted_mean,
    colour = group,
    group = group
  )
) +

  geom_errorbar(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),
    position = pd,
    width = 0.15,
    linewidth = 0.7
  ) +

  geom_point(
    aes(shape = cell_status),
    position = pd,
    size = 3.4,
    stroke = 1
  ) +

  facet_wrap(
    ~ phenotype,
    ncol = 2,
    axes = "all_x",
    axis.labels = "all_x"
  ) +

  scale_x_discrete(
    labels = genotype_labels
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      "Cell n >= 5" = 19,
      "Sparse cell (n < 5)" = 1
    ),
    name = NULL
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(
      mult = c(0.06, 0.08)
    )
  ) +

  labs(
    x = "K897T genotype",
    y = "Adjusted QTc (ms; 95% CI)"
  ) +

  ge_theme(9) +

  theme(
    panel.grid.major.x = element_blank(),

    panel.grid.minor = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 7.5,
      lineheight = 0.95
    ),

    panel.spacing = grid::unit(
      1.0, "lines"
    ),

    plot.margin = margin(
      8, 10, 8, 10,
      unit = "pt"
    ),

    plot.caption = element_blank()
  )

# ------------------------------------------------------------
# Export
# ------------------------------------------------------------

ecg_export(
  p,
  "ecg_phenotype_adjusted_genotype_means",
  180,
  225
)

cat(
  "\nECG PHENOTYPE ADJUSTED GENOTYPE MEANS: PASS\n"
)

