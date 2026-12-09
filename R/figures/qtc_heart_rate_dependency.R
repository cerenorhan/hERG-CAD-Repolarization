
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_heart_rate_dependency.R
# Purpose: Visualize residual heart rate dependency
# ============================================================

source("R/shared/ecg_figure_functions.R")

data <- as_tibble(
  read.csv(
    "results/qc/qtc_heart_rate_dependency.csv"
  )
)

method_order <- c(
  "Uncorrected QT",
  "Recorded QTc",
  "Bazett",
  "Fridericia",
  "Framingham",
  "Hodges"
)

plot_data <- data |>
  mutate(
    scope = factor(
      scope,
      levels = c("CAD", "Control", "Overall")
    ),

    method = factor(
      method,
      levels = rev(method_order)
    ),

    cell_label = if_else(
      is.finite(pearson_r),
      sprintf("%.2f", pearson_r),
      "NA"
    ),

    text_colour = if_else(
      !is.na(pearson_r) & abs(pearson_r) >= 0.65,
      "white",
      "#243447"
    )
  )

stopifnot(
  nrow(plot_data) == 18L,
  !anyNA(plot_data$scope),
  !anyNA(plot_data$method)
)

group_sizes <- plot_data |>
  distinct(
    scope,
    n_comparable
  ) |>
  arrange(scope)

stopifnot(nrow(group_sizes) == 3L)

axis_labels <- setNames(
  sprintf(
    "%s\n(n = %d)",
    group_sizes$scope,
    group_sizes$n_comparable
  ),
  as.character(group_sizes$scope)
)

p <- ggplot(
  plot_data,
  aes(
    x = scope,
    y = method,
    fill = pearson_r
  )
) +

  geom_tile(
    width = 0.95,
    height = 0.92,
    colour = "white",
    linewidth = 0.5
  ) +

  geom_text(
    aes(
      label = cell_label,
      colour = text_colour
    ),
    size = 3.4,
    fontface = "bold",
    family = "Liberation Sans"
  ) +

  scale_colour_identity() +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    na.value = "#D1D5DB",
    name = "Pearson correlation (r)"
  ) +

  scale_x_discrete(
    position = "top",
    labels = axis_labels,
    expand = expansion(add = 0.02)
  ) +

  scale_y_discrete(
    expand = expansion(add = 0.05)
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(55, "mm"),
      barheight = grid::unit(3, "mm")
    )
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 9.5,
      lineheight = 1.1,
      margin = margin(b = 5)
    ),

    axis.text.y = element_text(
      size = 9.5
    ),

    legend.position = "bottom"
  )

save_qc_figure(
  plot = p,
  filename = "qtc_heart_rate_dependency",
  width_mm = 120,
  height_mm = 85
)

cat("\nQTc HEART RATE DEPENDENCY: PASS\n")
