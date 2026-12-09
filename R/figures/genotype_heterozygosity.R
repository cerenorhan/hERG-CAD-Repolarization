
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: genotype_heterozygosity.R
# Purpose: Visualize heterozygosity deviation
# ============================================================

source("R/shared/genotype_figure_functions.R")

data <- read_genotype_qc(
  "genotype_heterozygosity_summary.csv"
) |>
  filter(scope %in% STUDY_GROUPS) |>
  mutate(
    group = factor(
      scope,
      levels = rev(STUDY_GROUPS)
    ),

    F_coefficient =
      heterozygosity_deviation_F,

    value_label = sprintf(
      "%+.3f",
      F_coefficient
    )
  )

stopifnot(
  nrow(data) == 2L,
  all(is.finite(data$F_coefficient))
)

axis_labels <- setNames(
  sprintf(
    "%s (n = %d)",
    data$scope,
    data$n_genotyped
  ),
  data$scope
)

axis_limit <- max(
  0.5,
  ceiling(
    max(abs(data$F_coefficient)) * 10
  ) / 10 + 0.1
)

p <- ggplot(
  data,
  aes(
    x = F_coefficient,
    y = group,
    fill = group
  )
) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_col(
    width = 0.43,
    orientation = "y"
  ) +

  geom_text(
    aes(
      label = value_label,
      hjust = if_else(
        F_coefficient < 0,
        1.15,
        -0.15
      )
    ),
    fontface = "bold",
    family = "Liberation Sans",
    size = 3.7,
    colour = "#243447"
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_y_discrete(
    labels = axis_labels
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 6),
    expand = expansion(mult = 0)
  ) +

  coord_cartesian(
    xlim = c(-axis_limit, axis_limit)
  ) +

  labs(
    x = "Heterozygosity deviation (F)",
    y = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid.major.y = element_blank(),

    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 10
    ),

    legend.position = "none"
  )

save_qc_figure(
  plot = p,
  filename = "genotype_heterozygosity",
  width_mm = 125,
  height_mm = 70
)

print(
  data |>
    select(
      group,
      observed_heterozygosity,
      expected_heterozygosity,
      heterozygosity_difference,
      F_coefficient
    ),
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE HETEROZYGOSITY FIGURE: PASS\n")
