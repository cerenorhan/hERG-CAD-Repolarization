
# ============================================================
# Script: baseline_smd_plot.R
# Purpose: Signed standardized mean differences
# ============================================================

source("R/shared/baseline_figure_functions.R")

data <- read_baseline(
  "baseline_group_comparisons.csv"
) |>
  filter(
    is.finite(standardized_mean_difference)
  ) |>
  mutate(

    short_label = unname(
      BASELINE_LABELS[variable]
    ),

    smd = standardized_mean_difference,

    direction = case_when(
      smd > 0 ~ "Higher in CAD",
      smd < 0 ~ "Higher in Control",
      TRUE ~ "No difference"
    ),

    value_label = sprintf(
      "%+.3f",
      smd
    )
  ) |>
  arrange(
    desc(abs(smd))
  ) |>
  mutate(
    short_label = factor(
      short_label,
      levels = rev(short_label)
    )
  )

stopifnot(
  nrow(data) == 13L,
  !anyNA(data$short_label)
)

direction_colors <- c(
  "Higher in CAD" = GROUP_COLORS[["CAD"]],
  "Higher in Control" = GROUP_COLORS[["Control"]],
  "No difference" = "#94A3B8"
)

axis_limit <- max(
  0.5,
  ceiling(
    max(abs(data$smd)) * 2
  ) / 2 + 0.1
)

p <- ggplot(
  data,
  aes(
    x = smd,
    y = short_label,
    colour = direction
  )
) +

  annotate(
    "rect",
    xmin = -0.1,
    xmax = 0.1,
    ymin = -Inf,
    ymax = Inf,
    fill = "#E2E8F0",
    alpha = 0.55
  ) +

  geom_vline(
    xintercept = c(-0.1, 0.1),
    colour = "#94A3B8",
    linetype = "dotted",
    linewidth = 0.55
  ) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_segment(
    aes(
      x = 0,
      xend = smd,
      yend = short_label
    ),
    linewidth = 1.05,
    alpha = 0.7
  ) +

  geom_point(
    size = 3.7,
    shape = 21,
    fill = "white",
    stroke = 1.0
  ) +

  geom_text(
    aes(
      label = value_label,
      hjust = if_else(
        smd < 0,
        1.25,
        -0.25
      )
    ),
    colour = "#243447",
    size = 3,
    fontface = "bold"
  ) +

  scale_colour_manual(
    values = direction_colors,
    name = NULL
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 8)
  ) +

  coord_cartesian(
    xlim = c(-axis_limit, axis_limit)
  ) +

  labs(
    x = "Standardized mean difference",
    y = NULL,

    caption = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(

    panel.grid.major.y = element_blank(),

    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 9.5
    ),

    legend.position = "bottom",

    plot.caption = ggplot2::element_blank()
  )

save_baseline_figure(
  plot = p,
  filename = "baseline_smd_plot",
  width_mm = 160,
  height_mm = 150
)

cat("\nSTANDARDIZED MEAN DIFFERENCES\n")

print(
  data |>
    select(
      short_label,
      smd,
      n_cad,
      n_control
    ),
  n = Inf,
  width = Inf
)

cat("\nBASELINE SMD FIGURE: PASS\n")
