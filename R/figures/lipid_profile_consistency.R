
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: lipid_profile_consistency.R
# Purpose: Visualize lipid profile consistency differences
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggbeeswarm)
})

source("R/shared/qc_figure_export.R")

set.seed(897)
Sys.umask("0077")

data <- readRDS(
  "data/processed/herg_cad_clean.rds"
)

lipid_tolerance <- 1

plot_data <- data |>
  transmute(
    group = factor(
      group,
      levels = c("CAD", "Control")
    ),

    tc = total_cholesterol_mg_dl,
    hdl = hdl_mg_dl,
    ldl = ldl_mg_dl
  ) |>
  filter(
    is.finite(tc),
    is.finite(hdl),
    is.finite(ldl),
    tc > 0,
    hdl > 0,
    ldl > 0
  ) |>
  mutate(
    lipid_difference = hdl + ldl - tc,

    above_tolerance =
      lipid_difference > lipid_tolerance
  )

stopifnot(nrow(plot_data) > 0L)

group_summary <- plot_data |>
  group_by(group) |>
  summarise(
    n = n(),
    n_flagged = sum(above_tolerance),
    percent_flagged = 100 * mean(above_tolerance),
    .groups = "drop"
  )

axis_labels <- setNames(
  sprintf(
    "%s (n = %d)\nFlagged: %d (%.1f%%)",
    group_summary$group,
    group_summary$n,
    group_summary$n_flagged,
    group_summary$percent_flagged
  ),
  as.character(group_summary$group)
)

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = lipid_difference,
    fill = group,
    colour = group
  )
) +

  geom_hline(
    yintercept = lipid_tolerance,
    linetype = "dashed",
    colour = "#A61B46",
    linewidth = 0.65
  ) +

  geom_boxplot(
    width = 0.25,
    alpha = 0.15,
    linewidth = 0.6,
    outlier.shape = NA
  ) +

  ggbeeswarm::geom_quasirandom(
    width = 0.22,
    size = 1.9,
    alpha = 0.72
  ) +

  annotate(
    "text",
    x = 1.5,
    y = lipid_tolerance,
    label = "+1 mg/dL tolerance",
    vjust = -0.7,
    colour = "#A61B46",
    family = "Liberation Sans",
    size = 2.7
  ) +

  scale_colour_manual(
    values = GROUP_COLORS
  ) +

  scale_fill_manual(
    values = GROUP_COLORS
  ) +

  scale_x_discrete(
    labels = axis_labels
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 6),
    expand = expansion(
      mult = c(0.06, 0.09)
    )
  ) +

  labs(
    x = NULL,
    y = "HDL + LDL - total cholesterol (mg/dL)"
  ) +

  theme_qc(base_size = 10) +

  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 9,
      lineheight = 1.1
    )
  )

save_qc_figure(
  plot = p,
  filename = "lipid_profile_consistency",
  width_mm = 110,
  height_mm = 105
)

cat("\nLIPID CONSISTENCY SUMMARY\n")
print(group_summary)
