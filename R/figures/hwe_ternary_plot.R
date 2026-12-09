
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: hwe_ternary_plot.R
# Purpose: Visualize genotype frequencies relative to HWE
# ============================================================

source("R/shared/genotype_figure_functions.R")

# ------------------------------------------------------------
# 1. Import genotype frequencies
# ------------------------------------------------------------

data <- read_genotype_qc(
  "hwe_observed_expected.csv"
) |>
  filter(scope %in% STUDY_GROUPS)

stopifnot(nrow(data) == 6L)

plot_data <- data |>
  select(
    scope,
    genotype,
    observed_frequency,
    expected_frequency
  ) |>
  pivot_longer(
    cols = c(
      observed_frequency,
      expected_frequency
    ),
    names_to = "type",
    values_to = "frequency"
  ) |>
  mutate(
    type = recode(
      type,
      observed_frequency = "Observed",
      expected_frequency = "HWE expected"
    )
  ) |>
  pivot_wider(
    names_from = genotype,
    values_from = frequency
  ) |>
  mutate(
    group = factor(
      scope,
      levels = STUDY_GROUPS
    ),

    type = factor(
      type,
      levels = c("Observed", "HWE expected")
    )
  )

stopifnot(
  nrow(plot_data) == 4L,

  all(
    abs(
      plot_data$AA +
      plot_data$AC +
      plot_data$CC - 1
    ) < 1e-10
  )
)

# ------------------------------------------------------------
# 2. Barycentric to Cartesian transformation
# ------------------------------------------------------------

# Triangle vertices:
#
# AA = (0, 0)
# CC = (1, 0)
# AC = (0.5, sqrt(3)/2)

triangle_height <- sqrt(3) / 2

plot_data <- plot_data |>
  mutate(
    x = CC + AC / 2,
    y = triangle_height * AC
  )

# ------------------------------------------------------------
# 3. Theoretical Hardy-Weinberg equilibrium curve
# ------------------------------------------------------------

hwe_curve <- tibble(
  q = seq(0, 1, length.out = 1001)
) |>
  mutate(
    p = 1 - q,

    AA = p^2,
    AC = 2 * p * q,
    CC = q^2,

    x = CC + AC / 2,
    y = triangle_height * AC
  )

# ------------------------------------------------------------
# 4. Triangle outline and internal grid
# ------------------------------------------------------------

triangle <- tibble(
  x = c(0, 0.5, 1, 0),
  y = c(0, triangle_height, 0, 0)
)

grid_values <- c(0.25, 0.50, 0.75)

grid_data <- bind_rows(

  tibble(
    x = grid_values / 2,
    y = triangle_height * grid_values,
    xend = 1 - grid_values / 2,
    yend = triangle_height * grid_values
  ),

  tibble(
    x = grid_values,
    y = 0,
    xend = (1 + grid_values) / 2,
    yend = triangle_height * (1 - grid_values)
  ),

  tibble(
    x = 1 - grid_values,
    y = 0,
    xend = (1 - grid_values) / 2,
    yend = triangle_height * (1 - grid_values)
  )
)

tick_data <- tibble(
  x = grid_values / 2 - 0.025,
  y = triangle_height * grid_values,
  label = sprintf(
    "%.0f%%",
    grid_values * 100
  )
)

# ------------------------------------------------------------
# 5. Connect observed and expected genotype frequencies
# ------------------------------------------------------------

connection_data <- plot_data |>
  select(group, type, x, y) |>
  pivot_wider(
    names_from = type,
    values_from = c(x, y),
    names_sep = "_"
  )

observed_data <- plot_data |>
  filter(type == "Observed")

expected_data <- plot_data |>
  filter(type == "HWE expected")

# ------------------------------------------------------------
# 6. Generate ternary diagram
# ------------------------------------------------------------

p <- ggplot() +

  geom_polygon(
    data = triangle,
    aes(x = x, y = y),
    fill = "#F8FAFC",
    colour = NA
  ) +

  geom_segment(
    data = grid_data,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    colour = "#D6DEE7",
    linewidth = 0.4
  ) +

  geom_path(
    data = triangle,
    aes(x = x, y = y),
    colour = "#64748B",
    linewidth = 0.65
  ) +

  geom_path(
    data = hwe_curve,
    aes(
      x = x,
      y = y,
      linetype = "HWE curve"
    ),
    colour = "#475569",
    linewidth = 0.85
  ) +

  geom_segment(
    data = connection_data,
    aes(
      x = x_Observed,
      y = y_Observed,
      xend = .data[["x_HWE expected"]],
      yend = .data[["y_HWE expected"]],
      colour = group
    ),
    linewidth = 0.9,
    show.legend = FALSE
  ) +

  geom_point(
    data = plot_data,
    aes(
      x = x,
      y = y,
      colour = group,
      shape = type
    ),
    size = 3.7,
    stroke = 1
  ) +

  geom_text(
    data = observed_data,
    aes(
      x = x,
      y = y,
      label = group,
      colour = group
    ),
    nudge_x = 0.035,
    nudge_y = 0.018,
    hjust = 0,
    size = 3.5,
    fontface = "bold",
    family = "Liberation Sans",
    show.legend = FALSE
  ) +

  geom_text(
    data = tick_data,
    aes(
      x = x,
      y = y,
      label = label
    ),
    hjust = 1,
    size = 2.6,
    colour = "#64748B",
    family = "Liberation Sans"
  ) +

  annotate(
    "text",
    x = -0.015,
    y = -0.045,
    label = "AA",
    size = 4.2,
    fontface = "bold",
    colour = GENOTYPE_COLORS[["AA"]]
  ) +

  annotate(
    "text",
    x = 1.015,
    y = -0.045,
    label = "CC",
    size = 4.2,
    fontface = "bold",
    colour = GENOTYPE_COLORS[["CC"]]
  ) +

  annotate(
    "text",
    x = 0.5,
    y = triangle_height + 0.045,
    label = "AC",
    size = 4.2,
    fontface = "bold",
    colour = "#B47C00"
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      "Observed" = 19,
      "HWE expected" = 1
    ),
    name = NULL
  ) +

  scale_linetype_manual(
    values = c(
      "HWE curve" = "dashed"
    ),
    name = NULL
  ) +

  coord_equal(
    xlim = c(-0.10, 1.10),
    ylim = c(-0.08, triangle_height + 0.08),
    expand = FALSE,
    clip = "off"
  ) +

  guides(
    colour = guide_legend(
      order = 1,
      override.aes = list(shape = 19)
    ),

    shape = guide_legend(
      order = 2,
      override.aes = list(colour = "#475569")
    ),

    linetype = guide_legend(
      order = 3
    )
  ) +

  theme_void(
    base_size = 10,
    base_family = "Liberation Sans"
  ) +

  theme(
    legend.position = "bottom",
    legend.box = "vertical",

    legend.spacing.y = grid::unit(
      1, "mm"
    ),

    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),

    plot.margin = margin(
      7, 7, 7, 7
    )
  )

save_qc_figure(
  plot = p,
  filename = "hwe_ternary_plot",
  width_mm = 125,
  height_mm = 125
)

print(
  plot_data |>
    select(
      group,
      type,
      AA,
      AC,
      CC,
      x,
      y
    ),
  n = Inf,
  width = Inf
)

cat("\nPLOTTING NOTES\n")
cat("- Genotype frequencies sum to one.\n")
cat("- The dashed curve represents theoretical HWE.\n")
cat("- Filled points represent observed frequencies.\n")
cat("- Open points represent HWE expected frequencies.\n")
cat("- Connections preserve group-specific allele frequencies.\n")
cat("- No additional genotype filtering was performed.\n")

cat("\nHWE TERNARY PLOT: PASS\n")
