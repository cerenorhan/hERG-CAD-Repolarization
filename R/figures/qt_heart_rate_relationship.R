
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qt_heart_rate_relationship.R
# Purpose: Visualize the relationship between QT and heart rate
# ============================================================

source("R/shared/ecg_figure_functions.R")

data <- readRDS(ECG_FILE)

plot_data <- data |>
  filter(
    comparison_eligible,
    is.finite(qt_ms),
    is.finite(heart_rate_bpm)
  ) |>
  mutate(
    group = factor(
      group,
      levels = c("CAD", "Control")
    )
  )

stopifnot(nrow(plot_data) > 0L)

frequency_data <- plot_data |>
  count(
    group,
    heart_rate_bpm,
    qt_ms,
    name = "n_records"
  )

group_summary <- plot_data |>
  group_by(group) |>
  summarise(
    n = n(),
    pearson_r = cor(
      heart_rate_bpm,
      qt_ms,
      method = "pearson"
    ),
    .groups = "drop"
  )

group_labels <- setNames(
  sprintf(
    "%s (n = %d; r = %.3f)",
    group_summary$group,
    group_summary$n,
    group_summary$pearson_r
  ),
  as.character(group_summary$group)
)

size_breaks <- sort(
  unique(
    c(
      1, 2, 4, 8,
      max(frequency_data$n_records)
    )
  )
)

size_breaks <- size_breaks[
  size_breaks <= max(frequency_data$n_records)
]

p <- ggplot() +

  geom_smooth(
    data = plot_data,
    aes(
      x = heart_rate_bpm,
      y = qt_ms,
      colour = group
    ),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.85
  ) +

  geom_point(
    data = frequency_data,
    aes(
      x = heart_rate_bpm,
      y = qt_ms,
      colour = group,
      size = n_records
    ),
    alpha = 0.72
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    labels = group_labels,
    name = NULL
  ) +

  scale_size_area(
    name = "Overlapping records",
    max_size = 6,
    breaks = size_breaks
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 6)
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 6)
  ) +

  labs(
    x = "Heart rate (bpm)",
    y = "QT interval (ms)"
  ) +

  guides(
    colour = guide_legend(
      order = 1,
      nrow = 2,
      override.aes = list(
        size = 3,
        alpha = 1
      )
    ),
    size = guide_legend(
      order = 2,
      title.position = "top"
    )
  ) +

  theme_qc(base_size = 10) +

  theme(
    legend.box = "vertical",
    legend.position = "bottom"
  )

save_qc_figure(
  plot = p,
  filename = "qt_heart_rate_relationship",
  width_mm = 115,
  height_mm = 115
)

print(group_summary, n = Inf, width = Inf)

cat("\nQT-HEART RATE RELATIONSHIP: PASS\n")
