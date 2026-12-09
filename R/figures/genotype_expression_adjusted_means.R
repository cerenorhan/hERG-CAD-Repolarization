
# ============================================================
# WP3.5: Adjusted genotype-specific geometric means
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

d <- ge_read(
  "adjusted_means",
  18L
)

stopifnot(

  all(d$model_n == 130L),

  all(d$reference_n == 130L),

  all(
    table(
      d$outcome,
      d$group,
      d$genotype
    ) == 1L
  )
)

ge_validate_ci(
  d$adjusted_geometric_mean,
  d$ci_lower,
  d$ci_upper
)

d <- d |>

  mutate(

    cell_label = paste0(
      genotype,
      "\n(n = ",
      observed_cell_n,
      ")"
    )
  )

cell_levels <- d |>

  filter(outcome == "hERG1a") |>

  arrange(group, genotype) |>

  pull(cell_label)

stopifnot(
  length(unique(cell_levels)) == 6L
)

d$cell <- factor(
  d$cell_label,
  levels = cell_levels
)

p <- ggplot(

  d,

  aes(
    x = cell,
    y = adjusted_geometric_mean,
    colour = group
  )

) +

  geom_errorbar(

    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),

    width = 0.18,
    linewidth = 0.8
  ) +

  geom_point(
    size = 3.5
  ) +

  geom_text(

    aes(
      y = ci_upper,

      label = sprintf(
        "%.2f",
        adjusted_geometric_mean
      )
    ),

    vjust = -0.65,
    size = 2.7,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_grid(
    outcome ~ group,
    scales = "free_x",
    space = "free_x"
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_discrete(
    drop = TRUE
  ) +

  scale_y_log10(

    breaks = GE_BREAKS,

    labels = ge_ratio_labels,

    expand = expansion(
      mult = c(0.06, 0.17)
    )
  ) +

  labs(
    x = "K897T genotype",
    y = "Adjusted geometric mean (95% CI)"
  ) +

  ge_theme(9) +

  theme(

    panel.grid.major.x = element_blank(),

    panel.grid.minor = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 8
    )
  )

ge_export(
  p,
  "genotype_expression_adjusted_means",
  width_mm = 175,
  height_mm = 180
)

cat("\nGENOTYPE EXPRESSION ADJUSTED MEANS: PASS\n")
