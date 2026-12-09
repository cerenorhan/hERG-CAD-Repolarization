
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_discrepancy_profile.R
# Purpose: Visualize QTc discrepancy frequencies
# ============================================================

source("R/shared/ecg_figure_functions.R")

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Import agreement statistics
# ------------------------------------------------------------

input_file <- "results/qc/qtc_method_agreement.csv"

stopifnot(file.exists(input_file))

data <- read.csv(
  input_file,
  stringsAsFactors = FALSE
) |>
  as_tibble() |>
  filter(scope %in% c("CAD", "Control"))

threshold_order <- c(5, 10, 20, 30)

# ------------------------------------------------------------
# 2. Prepare plotting data
# ------------------------------------------------------------

plot_data <- data |>
  select(
    scope,
    method,
    n_comparable,
    n_difference_above_5,
    n_difference_above_10,
    n_difference_above_20,
    n_difference_above_30
  ) |>
  pivot_longer(
    cols = starts_with("n_difference_above_"),
    names_to = "threshold",
    names_prefix = "n_difference_above_",
    values_to = "n_flagged"
  ) |>
  mutate(

    group = factor(
      scope,
      levels = c("CAD", "Control")
    ),

    threshold = as.numeric(threshold),

    x_position = match(
      threshold,
      threshold_order
    ),

    percentage =
      100 * n_flagged / n_comparable,

    method_position = match(
      method,
      rev(ECG_METHODS)
    ),

    y_position = method_position +
      if_else(
        group == "CAD",
        0.23,
        -0.23
      ),

    cell_label = sprintf(
      "%.1f%%",
      percentage
    ),

    label_colour = if_else(
      percentage == 0,
      "#64748B",
      "#243447"
    )
  )

stopifnot(
  nrow(plot_data) == 32L,
  !anyNA(plot_data$x_position),
  !anyNA(plot_data$method_position),
  all(plot_data$n_comparable > 0),
  all(plot_data$percentage >= 0),
  all(plot_data$percentage <= 100),
  !anyDuplicated(
    plot_data[c("group", "method", "threshold")]
  )
)

# ------------------------------------------------------------
# 3. Prepare group and percentage labels
# ------------------------------------------------------------

group_labels <- plot_data |>
  distinct(
    group,
    method,
    y_position
  )

nonzero_data <- plot_data |>
  filter(percentage > 0)

zero_data <- plot_data |>
  filter(percentage == 0)

# ------------------------------------------------------------
# 4. Generate the bubble matrix
# ------------------------------------------------------------

p <- ggplot() +

  # Separate correction methods.

  geom_hline(
    yintercept = seq(1.5, 3.5, by = 1),
    colour = "#E5EAF0",
    linewidth = 0.45
  ) +

  # Bubble area is proportional to discrepancy frequency.

  geom_point(
    data = nonzero_data,
    aes(
      x = x_position,
      y = y_position,
      fill = group,
      colour = group,
      size = percentage
    ),
    shape = 21,
    alpha = 0.78,
    stroke = 0.4
  ) +

  # Place non-zero percentages beside the bubbles.

  geom_text(
    data = nonzero_data,
    aes(
      x = x_position + 0.22,
      y = y_position,
      label = cell_label
    ),
    hjust = 0,
    size = 2.8,
    colour = "#243447",
    fontface = "bold",
    family = "Liberation Sans"
  ) +

  # Explicitly display zero discrepancy frequencies.

  geom_text(
    data = zero_data,
    aes(
      x = x_position + 0.22,
      y = y_position,
      label = cell_label
    ),
    hjust = 0,
    size = 2.8,
    colour = "#64748B",
    family = "Liberation Sans"
  ) +

  # Group labels.

  geom_text(
    data = group_labels,
    aes(
      x = 0.25,
      y = y_position,
      label = group,
      colour = group
    ),
    hjust = 1,
    size = 2.9,
    fontface = "bold",
    family = "Liberation Sans"
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_size_area(
    max_size = 7,
    limits = c(0, 100),
    guide = "none"
  ) +

  # Thresholds are displayed as equally spaced categories.

  scale_x_continuous(
    position = "top",
    breaks = seq_along(threshold_order),
    labels = paste0(
      "> ",
      threshold_order,
      " ms"
    ),
    limits = c(-0.45, 4.65),
    expand = expansion(mult = 0)
  ) +

  scale_y_continuous(
    breaks = seq_along(ECG_METHODS),
    labels = rev(ECG_METHODS),
    expand = expansion(add = 0.55)
  ) +

  labs(
    x = "Absolute recorded-calculated QTc difference",
    y = NULL,
    caption = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(

    panel.grid = element_blank(),

    axis.line = element_blank(),

    axis.ticks = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 9.5,
      margin = margin(b = 8)
    ),

    axis.text.y = element_text(
      face = "bold",
      size = 9.5,
      margin = margin(r = 5)
    ),

    plot.caption = ggplot2::element_blank(),

    plot.margin = margin(
      8, 8, 8, 8
    )
  )

# ------------------------------------------------------------
# 5. Export publication-quality figures
# ------------------------------------------------------------

save_qc_figure(
  plot = p,
  filename = "qtc_discrepancy_profile",
  width_mm = 160,
  height_mm = 110
)

# ------------------------------------------------------------
# 6. Console reporting
# ------------------------------------------------------------

cat("\nQTc DISCREPANCY STATISTICS\n")

print(
  plot_data |>
    select(
      group,
      method,
      threshold,
      n_comparable,
      n_flagged,
      percentage
    ) |>
    arrange(
      method,
      group,
      threshold
    ),
  n = Inf,
  width = Inf
)

cat("\nPLOTTING NOTES\n")
cat("- Bubble areas represent discrepancy percentages.\n")
cat("- Thresholds are equally spaced categories.\n")
cat("- All percentages are explicitly labelled.\n")
cat("- Zero percentages are retained.\n")
cat("- Original analytical results remain unchanged.\n")

cat("\nQTc DISCREPANCY PROFILE: PASS\n")

# ============================================================
# End of script
# ============================================================
