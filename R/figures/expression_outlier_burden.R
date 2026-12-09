
# ============================================================
# Script: expression_outlier_burden.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

variable_labels <- c(
  "herg1a_expression" = "hERG1a - Original",
  "herg1b_expression" = "hERG1b - Original",
  "herg1a_log2" = "hERG1a - Log2",
  "herg1b_log2" = "hERG1b - Log2",
  "herg1b_1a_ratio" = "hERG1b/hERG1a ratio",
  "herg_isoform_balance_log2" = "Log2 balance"
)

data <- read_expression_qc(
  "expression_outlier_summary.csv"
) |>
  filter(scope %in% c("CAD", "Control")) |>
  mutate(

    group = factor(
      scope,
      levels = c("CAD", "Control")
    ),

    variable_label = factor(
      unname(variable_labels[variable]),
      levels = rev(
        unname(variable_labels)
      )
    ),

    percentage = total_outlier_percent,

    cell_label = if_else(
      assessable,
      sprintf(
        "%.1f%%\nM: %d | E: %d",
        percentage,
        n_moderate_only,
        n_extreme_outliers
      ),
      "NA"
    )
  )

stopifnot(
  nrow(data) == 12L,
  !anyNA(data$variable_label)
)

upper_limit <- max(
  15,
  ceiling(
    max(data$percentage, na.rm = TRUE) / 5
  ) * 5
)

data <- data |>
  mutate(
    text_colour = if_else(
      !is.na(percentage) &
        percentage >= upper_limit * 0.65,
      "white",
      "#243447"
    )
  )

group_sizes <- data |>
  group_by(group) |>
  summarise(
    n = max(n_total),
    .groups = "drop"
  )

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
    y = variable_label,
    fill = percentage
  )
) +

  geom_tile(
    width = 0.94,
    height = 0.92,
    colour = "white",
    linewidth = 0.6
  ) +

  geom_text(
    aes(
      label = cell_label,
      colour = text_colour
    ),
    size = 3.15,
    fontface = "bold",
    lineheight = 1
  ) +

  scale_colour_identity() +

  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#A61B46",
    limits = c(0, upper_limit),
    na.value = "#E2E8F0",
    name = "Outlier frequency (%)"
  ) +

  scale_x_discrete(
    position = "top",
    labels = axis_labels
  ) +

  labs(
    x = NULL,
    y = NULL,
    caption = NULL
  ) +

  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(65, "mm"),
      barheight = grid::unit(3.5, "mm")
    )
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 10
    ),

    axis.text.y = element_text(
      face = "bold",
      size = 9
    ),

    legend.position = "bottom",

    plot.caption = ggplot2::element_blank()
  )

save_qc_figure(
  plot = p,
  filename = "expression_outlier_burden",
  width_mm = 145,
  height_mm = 125
)

cat("\nEXPRESSION OUTLIER BURDEN\n")

print(
  data |>
    select(
      group,
      variable,
      n_finite,
      n_moderate_only,
      n_extreme_outliers,
      percentage
    ),
  n = Inf,
  width = Inf
)

cat("\nEXPRESSION OUTLIER FIGURE: PASS\n")
