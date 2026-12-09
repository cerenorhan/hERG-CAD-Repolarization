
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: genotype_composition.R
# Purpose: Compare KCNH2 genotype composition
# ============================================================

source("R/shared/genotype_figure_functions.R")

data <- read_genotype_qc(
  "genotype_frequency.csv"
) |>
  filter(scope %in% STUDY_GROUPS) |>
  mutate(
    group = factor(
      scope,
      levels = STUDY_GROUPS
    ),

    genotype = factor(
      genotype,
      levels = GENOTYPE_LEVELS
    ),

    segment_label = sprintf(
      "%.1f%%\n(n = %d)",
      percentage,
      count
    ),

    text_colour = if_else(
      genotype == "AC",
      "#182433",
      "white"
    )
  )

stopifnot(
  nrow(data) == 6L,
  !anyNA(data$genotype)
)

group_sizes <- data |>
  distinct(group, n_genotyped)

axis_labels <- setNames(
  sprintf(
    "%s\n(n = %d)",
    group_sizes$group,
    group_sizes$n_genotyped
  ),
  as.character(group_sizes$group)
)

p <- ggplot(
  data,
  aes(
    x = group,
    y = percentage,
    fill = genotype,
    group = genotype
  )
) +

  geom_col(
    width = 0.63,
    colour = "white",
    linewidth = 0.8,
    position = position_stack(reverse = TRUE)
  ) +

  geom_text(
    aes(
      label = segment_label,
      colour = text_colour
    ),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    size = 3.2,
    lineheight = 0.95,
    fontface = "bold",
    family = "Liberation Sans"
  ) +

  scale_colour_identity() +

  scale_fill_manual(
    values = GENOTYPE_COLORS,
    breaks = GENOTYPE_LEVELS,
    name = "K897T genotype"
  ) +

  scale_x_discrete(
    labels = axis_labels
  ) +

  scale_y_continuous(
    breaks = seq(0, 100, by = 20),
    labels = scales::label_number(suffix = "%"),
    expand = expansion(mult = c(0, 0.03))
  ) +

  labs(
    x = NULL,
    y = "Genotype composition"
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid.major.x = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 10,
      lineheight = 1.1
    ),

    legend.position = "bottom"
  )

save_qc_figure(
  plot = p,
  filename = "genotype_composition",
  width_mm = 110,
  height_mm = 115
)

print(data, n = Inf, width = Inf)

cat("\nGENOTYPE COMPOSITION: PASS\n")
