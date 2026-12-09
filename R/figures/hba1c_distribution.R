
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: hba1c_distribution.R
# Purpose: Visualize HbA1c with transparent display limits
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

plot_data <- data |>
  transmute(
    group = factor(
      group,
      levels = c("CAD", "Control")
    ),
    hba1c = hba1c_percent
  ) |>
  filter(is.finite(hba1c))

stopifnot(nrow(plot_data) > 0L)

# Display limits affect visualization only.
# All available measurements contribute to boxplot statistics.

display_lower <- 3.8
display_upper <- 10.5

outside_data <- plot_data |>
  filter(
    hba1c < display_lower |
      hba1c > display_upper
  )

outside_summary <- outside_data |>
  group_by(group) |>
  summarise(
    n_outside = n(),
    recorded_values = paste(
      sort(unique(hba1c)),
      collapse = ", "
    ),
    .groups = "drop"
  )

annotation_text <- paste(
  sprintf(
    "%s: %d record(s) outside view (%s%%)",
    outside_summary$group,
    outside_summary$n_outside,
    outside_summary$recorded_values
  ),
  collapse = "\n"
)

group_sizes <- plot_data |>
  count(group) |>
  arrange(group)

axis_labels <- setNames(
  paste0(
    group_sizes$group,
    "\n(n = ",
    group_sizes$n,
    ")"
  ),
  as.character(group_sizes$group)
)

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = hba1c,
    colour = group,
    fill = group
  )
) +

  geom_boxplot(
    width = 0.28,
    alpha = 0.15,
    linewidth = 0.6,
    outlier.shape = NA
  ) +

  ggbeeswarm::geom_quasirandom(
    width = 0.21,
    size = 1.7,
    alpha = 0.68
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
    breaks = seq(4, 10, by = 1),
    expand = expansion(mult = 0)
  ) +

  coord_cartesian(
    ylim = c(
      display_lower,
      display_upper
    )
  ) +

  labs(
    x = NULL,
    y = "HbA1c (%)"
  ) +

  theme_qc(base_size = 10) +

  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 10,
      lineheight = 1.1
    )
  )

if (nrow(outside_data) > 0L) {

  p <- p +

    annotate(
      "text",
      x = 1.5,
      y = 10.15,
      label = annotation_text,
      colour = "#A61B46",
      size = 2.8,
      fontface = "bold",
      family = "Liberation Sans"
    )
}

save_qc_figure(
  plot = p,
  filename = "hba1c_distribution",
  width_mm = 110,
  height_mm = 100
)

cat("\nHBА1C DISPLAY AUDIT\n")
cat("Total available records:", nrow(plot_data), "\n")
cat("Records outside display:", nrow(outside_data), "\n")
cat("No measurements modified or excluded.\n")

print(outside_summary)
