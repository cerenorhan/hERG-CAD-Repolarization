
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.6: ECG availability by CAD status and genotype
# Revised horizontal stacked bar plot
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

# ------------------------------------------------------------
# 1. Read and validate data
# ------------------------------------------------------------

d <- ecg_read(
  "availability_genotype",
  6L
)

stopifnot(
  sum(d$n_total) == 130L,
  sum(d$n_available) == 102L,
  sum(d$n_missing) == 28L,

  all(
    d$n_available + d$n_missing ==
      d$n_total
  ),

  all(
    abs(
      d$available_percent -
        100 * d$n_available / d$n_total
    ) < 1e-8
  )
)

# ------------------------------------------------------------
# 2. Prepare graphical variables
# ------------------------------------------------------------

d <- d |>
  mutate(

    genotype = factor(
      genotype,
      levels = rev(GE_GENOTYPES)
    ),

    group = factor(
      group,
      levels = c("CAD", "Control")
    ),

    count_label = sprintf(
      "%d/%d",
      n_available,
      n_total
    ),

    percent_label = sprintf(
      "%.1f%%",
      available_percent
    )
  )

# ------------------------------------------------------------
# 3. Plot
# ------------------------------------------------------------

p <- ggplot(
  d,
  aes(y = genotype)
) +

  # Full denominator

  geom_col(
    aes(x = 100),
    orientation = "y",
    fill = "#E2E8F0",
    width = 0.65
  ) +

  # Available ECG measurements

  geom_col(
    aes(
      x = available_percent,
      fill = group
    ),
    orientation = "y",
    width = 0.65
  ) +

  # Count labels in a separate aligned column

  geom_text(
    aes(
      x = 105,
      label = count_label
    ),
    hjust = 0,
    fontface = "bold",
    colour = "#243447",
    size = 3.2
  ) +

  # Percentage labels

  geom_text(
    aes(
      x = 125,
      label = percent_label
    ),
    hjust = 0,
    fontface = "bold",
    colour = "#243447",
    size = 3.2
  ) +

  facet_wrap(
    ~ group,
    ncol = 1
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_continuous(

    breaks = seq(
      0, 100, by = 25
    ),

    labels = function(x) {
      paste0(x, "%")
    },

    limits = c(0, 147),

    expand = expansion(
      mult = c(0, 0.01)
    )
  ) +

  scale_y_discrete(
    drop = FALSE,
    expand = expansion(
      add = c(0.55, 0.55)
    )
  ) +

  labs(
    x = "ECG availability",
    y = "K897T genotype"
  ) +

  ge_theme(10) +

  theme(

    panel.grid.major.y =
      element_blank(),

    panel.grid.minor =
      element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 10
    ),

    axis.text.x = element_text(
      size = 9
    ),

    strip.text = element_text(
      face = "bold",
      size = 11,
      colour = "#243447"
    ),

    panel.spacing = grid::unit(
      1.0, "lines"
    ),

    plot.margin = margin(
      t = 7,
      r = 12,
      b = 7,
      l = 7,
      unit = "pt"
    ),

    legend.position = "none",

    plot.caption = element_blank()
  )

# ------------------------------------------------------------
# 4. Export
# ------------------------------------------------------------

ecg_export(
  p,
  "ecg_phenotype_availability",
  width_mm = 165,
  height_mm = 125
)

cat("\nECG PHENOTYPE AVAILABILITY: PASS\n")

# ============================================================
# End of script
# ============================================================
