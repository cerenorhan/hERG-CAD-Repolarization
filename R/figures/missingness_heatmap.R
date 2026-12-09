
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: missingness_heatmap.R
# Purpose: Visualize group-specific data missingness
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Input and output configuration
# ------------------------------------------------------------

overall_file <- "results/qc/missingness_overall.csv"
group_file <- "results/qc/missingness_by_group.csv"

output_dir <- "results/figures/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(overall_file),
  file.exists(group_file)
)

overall_data <- read.csv(
  overall_file,
  stringsAsFactors = FALSE
)

group_data <- read.csv(
  group_file,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 2. Prepare aggregate plotting data
# ------------------------------------------------------------

plot_data <- bind_rows(

  group_data,

  overall_data |>
    mutate(group = "Overall")
) |>
  mutate(

    group = factor(
      group,
      levels = c("CAD", "Control", "Overall")
    ),

    label = factor(
      label,
      levels = rev(overall_data$label)
    ),

    cell_label = sprintf(
      "%.1f%%",
      missing_percent
    ),

    text_colour = if_else(
      missing_percent >= 35,
      "white",
      "#243447"
    )
  )

stopifnot(
  !anyNA(plot_data$label),
  !anyNA(plot_data$group),
  all(plot_data$missing_percent >= 0),
  all(plot_data$missing_percent <= 100)
)

group_sizes <- plot_data |>
  distinct(
    group,
    n_total
  ) |>
  arrange(group)

stopifnot(
  nrow(group_sizes) == 3L
)

axis_labels <- setNames(
  paste0(
    group_sizes$group,
    "\n(n = ",
    group_sizes$n_total,
    ")"
  ),
  as.character(group_sizes$group)
)

# ------------------------------------------------------------
# 3. Generate the heatmap
# ------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = label,
    fill = missing_percent
  )
) +

  geom_tile(
    width = 0.95,
    height = 0.91,
    colour = "white",
    linewidth = 0.4
  ) +

  geom_text(
    aes(
      label = cell_label,
      colour = text_colour
    ),
    size = 2.7,
    family = "Liberation Sans",
    fontface = "bold"
  ) +

  scale_colour_identity() +

  scale_fill_gradientn(

    colours = c(
      "#F0F4F8",
      "#C9DEED",
      "#9BC9E1",
      "#3979B8",
      "#163A65"
    ),

    values = scales::rescale(
      c(0, 10, 20, 35, 100)
    ),

    limits = c(0, 100),

    breaks = c(
      0, 25, 50, 75, 100
    ),

    name = "Missing observations (%)"
  ) +

  scale_x_discrete(
    position = "top",
    labels = axis_labels,
    expand = expansion(add = 0.02)
  ) +

  scale_y_discrete(
    expand = expansion(add = 0.1)
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(45, "mm"),
      barheight = grid::unit(2.5, "mm"),
      ticks.colour = "#526577",
      frame.colour = "#D1D9E0"
    )
  ) +

  theme_minimal(
    base_size = 9,
    base_family = "Liberation Sans"
  ) +

  theme(

    panel.grid = element_blank(),

    axis.text.x = element_text(
      colour = "#182433",
      face = "bold",
      size = 9,
      margin = margin(b = 5)
    ),

    axis.text.y = element_text(
      colour = "#243447",
      size = 8.5
    ),

    axis.ticks = element_blank(),

    legend.position = "bottom",

    legend.title = element_text(
      size = 8.5,
      face = "bold",
      colour = "#243447"
    ),

    legend.text = element_text(
      size = 7.5,
      colour = "#243447"
    ),

    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),

    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),

    plot.margin = margin(
      6, 6, 6, 6
    )
  )

# ------------------------------------------------------------
# 4. Export publication-quality figures
# ------------------------------------------------------------

file_base <- file.path(
  output_dir,
  "missingness_heatmap"
)

width_mm <- 110
height_mm <- 145

ggsave(
  filename = paste0(file_base, ".pdf"),
  plot = p,
  device = grDevices::cairo_pdf,
  width = width_mm,
  height = height_mm,
  units = "mm",
  bg = "white"
)

ggsave(
  filename = paste0(file_base, ".svg"),
  plot = p,
  device = svglite::svglite,
  width = width_mm,
  height = height_mm,
  units = "mm",
  bg = "white"
)

ggsave(
  filename = paste0(file_base, ".png"),
  plot = p,
  device = ragg::agg_png,
  width = width_mm,
  height = height_mm,
  units = "mm",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = paste0(file_base, ".tiff"),
  plot = p,
  device = ragg::agg_tiff,
  width = width_mm,
  height = height_mm,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# ------------------------------------------------------------
# 5. Verify exported files
# ------------------------------------------------------------

expected_files <- paste0(
  file_base,
  c(".pdf", ".svg", ".png", ".tiff")
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

cat("\nFIGURE EXPORT\n")

print(
  file.info(expected_files)[, "size", drop = FALSE]
)

cat("\nMISSINGNESS HEATMAP: PASS\n")

# ============================================================
# End of script
# ============================================================
