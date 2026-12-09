
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: clinical_outlier_burden.R
# Purpose: Visualize group-specific Tukey outlier burden
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

source("R/shared/qc_figure_export.R")

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Input configuration
# ------------------------------------------------------------

input_file <- "results/qc/clinical_outlier_summary.csv"

stopifnot(file.exists(input_file))

qc <- read.csv(
  input_file,
  stringsAsFactors = FALSE
) |>
  filter(
    scope %in% c("CAD", "Control")
  )

stopifnot(
  all(qc$assessable),
  all(qc$n_finite > 0)
)

# ------------------------------------------------------------
# 2. Define variable order
# ------------------------------------------------------------

variable_order <- c(
  "Age",
  "Body weight",
  "Body height",
  "Body mass index",
  "Total cholesterol",
  "HDL cholesterol",
  "LDL cholesterol",
  "Triglycerides",
  "HbA1c",
  "Glucose",
  "ALT",
  "AST"
)

stopifnot(
  all(qc$label %in% variable_order),
  nrow(qc) == 2L * length(variable_order),
  !anyDuplicated(qc[c("scope", "label")])
)

# ------------------------------------------------------------
# 3. Prepare plotting data
# ------------------------------------------------------------

plot_data <- qc |>
  tibble::as_tibble() |>
  mutate(

    group = factor(
      scope,
      levels = c("CAD", "Control")
    ),

    y_base = match(
      label,
      rev(variable_order)
    ),

    y_position = y_base +
      if_else(
        group == "CAD",
        0.19,
        -0.19
      ),

    moderate_percent =
      100 * n_moderate_only / n_finite,

    extreme_percent =
      100 * n_extreme_outliers / n_finite,

    total_percent =
      moderate_percent + extreme_percent,

    total_label = sprintf(
      "%.1f%%",
      total_percent
    ),

    label_colour = if_else(
      total_percent == 0,
      "#94A3B8",
      "#243447"
    )
  )

stopifnot(
  !anyNA(plot_data$y_position),

  all(plot_data$total_percent >= 0),

  all(plot_data$total_percent <= 100),

  all(
    plot_data$n_moderate_only +
      plot_data$n_extreme_outliers ==
      plot_data$n_outside_1_5_iqr
  )
)

# ------------------------------------------------------------
# 4. Prepare stacked bar components
# ------------------------------------------------------------

moderate_data <- plot_data |>
  transmute(

    group,

    label,

    y_position,

    severity = "Moderate",

    xmin = 0,

    xmax = moderate_percent
  )

extreme_data <- plot_data |>
  transmute(

    group,

    label,

    y_position,

    severity = "Extreme",

    xmin = moderate_percent,

    xmax = total_percent
  )

bar_data <- bind_rows(
  moderate_data,
  extreme_data
) |>
  filter(
    xmax > xmin
  ) |>
  mutate(

    severity = factor(
      severity,
      levels = c(
        "Moderate",
        "Extreme"
      )
    )
  )

# ------------------------------------------------------------
# 5. Define graphical limits
# ------------------------------------------------------------

upper_limit <- max(

  20,

  ceiling(
    max(plot_data$total_percent) / 5
  ) * 5
)

# ------------------------------------------------------------
# 6. Generate the figure
# ------------------------------------------------------------

p <- ggplot() +

  # Moderate and extreme outlier segments.

  geom_rect(

    data = bar_data,

    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = y_position - 0.14,
      ymax = y_position + 0.14,
      fill = severity
    ),

    colour = NA
  ) +

  # Group labels positioned before the zero reference line.

  geom_text(

    data = plot_data,

    aes(
      x = -0.6,
      y = y_position,
      label = group,
      colour = group
    ),

    hjust = 1,

    size = 2.6,

    fontface = "bold",

    family = "Liberation Sans"
  ) +

  # Non-zero outlier percentages.

  geom_text(

    data = filter(
      plot_data,
      total_percent > 0
    ),

    aes(
      x = total_percent + 0.5,
      y = y_position,
      label = total_label
    ),

    hjust = 0,

    size = 2.6,

    colour = "#243447",

    family = "Liberation Sans"
  ) +

  # Explicitly display zero outlier percentages.
  # Zero indicates that no outliers were detected.

  geom_text(

    data = filter(
      plot_data,
      total_percent == 0
    ),

    aes(
      x = 0.5,
      y = y_position,
      label = total_label
    ),

    hjust = 0,

    size = 2.6,

    colour = "#94A3B8",

    family = "Liberation Sans"
  ) +

  # Zero reference line.

  geom_vline(

    xintercept = 0,

    colour = "#B8C4D0",

    linewidth = 0.45
  ) +

  # Outlier severity colours.

  scale_fill_manual(

    values = OUTLIER_COLORS,

    breaks = c(
      "Moderate",
      "Extreme"
    ),

    name = "Outlier category",

    drop = FALSE
  ) +

  # Consistent study group colours.

  scale_colour_manual(

    values = GROUP_COLORS,

    guide = "none"
  ) +

  # Percentage axis.

  scale_x_continuous(

    breaks = seq(
      0,
      upper_limit,
      by = 5
    ),

    limits = c(
      -6,
      upper_limit + 4
    ),

    expand = expansion(
      mult = 0
    )
  ) +

  # Clinical variable axis.

  scale_y_continuous(

    breaks = seq_along(
      variable_order
    ),

    labels = rev(
      variable_order
    ),

    expand = expansion(
      add = 0.5
    )
  ) +

  labs(

    x = "Flagged observations (%)",

    y = NULL
  ) +

  # Shared publication theme.

  theme_qc(
    base_size = 9
  ) +

  theme(

    panel.grid.major.y =
      element_blank(),

    panel.grid.minor =
      element_blank(),

    axis.line.y =
      element_blank(),

    axis.ticks.y =
      element_blank(),

    axis.text.y = element_text(
      size = 9,
      colour = "#243447",
      margin = margin(r = 5)
    ),

    axis.text.x = element_text(
      size = 9,
      colour = "#243447"
    ),

    axis.title.x = element_text(
      size = 10,
      face = "bold",
      margin = margin(t = 5)
    ),

    legend.position = "bottom",

    legend.box = "horizontal",

    legend.title = element_text(
      size = 9,
      face = "bold"
    ),

    legend.text = element_text(
      size = 9
    ),

    legend.key.size = grid::unit(
      4,
      "mm"
    ),

    legend.spacing.x = grid::unit(
      2,
      "mm"
    ),

    plot.margin = margin(
      7, 9, 7, 7
    )
  )

# ------------------------------------------------------------
# 7. Export publication-quality figures
# ------------------------------------------------------------

save_qc_figure(

  plot = p,

  filename = "clinical_outlier_burden",

  width_mm = 135,

  height_mm = 150
)

# ------------------------------------------------------------
# 8. Report plotting statistics
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("CLINICAL OUTLIER BURDEN\n")
cat("========================================\n")

print(

  plot_data |>
    select(
      group,
      label,
      n_finite,
      n_moderate_only,
      n_extreme_outliers,
      total_percent
    ),

  n = Inf,

  width = Inf
)

cat("\nZERO-OUTLIER VARIABLES\n")

print(

  plot_data |>
    filter(total_percent == 0) |>
    select(
      group,
      label,
      n_finite,
      total_percent
    ),

  n = Inf,

  width = Inf
)

cat("\nPLOTTING NOTES\n")

cat("- All 12 clinical variables are displayed.\n")
cat("- Zero outlier frequencies are explicitly labelled.\n")
cat("- Percentages use available observations as denominators.\n")
cat("- Moderate and extreme outliers are mutually exclusive.\n")
cat("- No clinical measurements were modified.\n")
cat("- No records were excluded.\n")

cat("\nCLINICAL OUTLIER BURDEN: PASS\n")

# ============================================================
# End of script
# ============================================================
