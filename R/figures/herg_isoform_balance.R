
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: herg_isoform_balance.R
# Purpose: Visualize relative hERG isoform balance
# ============================================================

source("R/shared/expression_figure_functions.R")

data <- read_expression_data() |>
  filter(
    is.finite(herg_isoform_balance_log2)
  ) |>
  mutate(
    balance = herg_isoform_balance_log2
  )

group_sizes <- data |>
  count(group, name = "n")

axis_labels <- setNames(
  sprintf(
    "%s\n(n = %d)",
    group_sizes$group,
    group_sizes$n
  ),

  as.character(group_sizes$group)
)

p <- ggplot(
  data,
  aes(
    x = group,
    y = balance,
    fill = group,
    colour = group
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  ggdist::stat_halfeye(
    adjust = 0.8,
    width = 0.55,
    justification = -0.20,
    .width = 0,
    point_colour = NA,
    slab_alpha = 0.25,
    slab_colour = NA
  ) +

  geom_boxplot(
    width = 0.15,
    alpha = 0.20,
    linewidth = 0.75,
    outlier.shape = NA
  ) +

  ggbeeswarm::geom_quasirandom(
    width = 0.13,
    size = 1.8,
    alpha = 0.70,
    shape = 21,
    stroke = 0.3
  ) +

  stat_summary(
    fun = median,
    geom = "point",
    shape = 23,
    size = 2.8,
    fill = "white",
    stroke = 0.8
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_discrete(
    labels = axis_labels,
    expand = expansion(add = c(0.5, 0.75))
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 8),
    expand = expansion(
      mult = c(0.05, 0.06)
    )
  ) +

  labs(
    x = NULL,

    y = expression(
      log[2] * "(hERG1b / hERG1a)"
    )
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid.major.x = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 10,
      lineheight = 1.1
    ),

    legend.position = "none",

    plot.margin = margin(
      8, 9, 7, 7
    )
  )

save_qc_figure(
  plot = p,
  filename = "herg_isoform_balance",
  width_mm = 115,
  height_mm = 115
)

cat("\nISOFORM BALANCE SUMMARY\n")

print(

  data |>
    group_by(group) |>
    summarise(
      n = n(),
      mean = mean(balance),
      sd = sd(balance),
      median = median(balance),
      q1 = quantile(balance, 0.25),
      q3 = quantile(balance, 0.75),
      minimum = min(balance),
      maximum = max(balance),
      .groups = "drop"
    ),

  n = Inf,
  width = Inf
)

cat("\nPLOTTING NOTES\n")
cat("- All finite expression balance values are retained.\n")
cat("- Zero represents equal normalized relative expression values.\n")
cat("- The ratio does not represent absolute isoform stoichiometry.\n")
cat("- No inferential group comparison was performed.\n")

cat("\nISOFORM BALANCE FIGURE: PASS\n")
