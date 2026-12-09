
# ============================================================
# Script: isoform_balance_absolute_deviation.R
# Purpose: Visualize median-centered absolute deviations
# ============================================================

source(
  "R/shared/isoform_balance_figure_functions.R"
)

dat <- read_balance_data() |>
  group_by(group) |>
  mutate(
    group_median = median(balance),

    absolute_deviation =
      abs(balance - group_median)
  ) |>
  ungroup()

mean_summary <- dat |>
  group_by(group) |>
  summarise(
    n = n(),

    mean_deviation =
      mean(absolute_deviation),

    median_deviation =
      median(absolute_deviation),

    .groups = "drop"
  )

reference <- read_balance_stats(
  "isoform_balance_dispersion_test.csv"
)

hypotheses <- read_balance_stats(
  "isoform_balance_hypothesis_summary.csv"
)

dispersion_q <- hypotheses$p_fdr[
  hypotheses$hypothesis ==
    "Dispersion difference"
]

cad_mean <- mean_summary$mean_deviation[
  mean_summary$group == "CAD"
]

control_mean <- mean_summary$mean_deviation[
  mean_summary$group == "Control"
]

stopifnot(
  nrow(dat) == 130L,
  all(is.finite(dat$absolute_deviation)),
  all(dat$absolute_deviation >= 0),

  length(dispersion_q) == 1L,

  abs(
    cad_mean -
      reference$mean_absolute_deviation_cad
  ) < 1e-8,

  abs(
    control_mean -
      reference$mean_absolute_deviation_control
  ) < 1e-8
)

group_labels <- c(
  "CAD" = "CAD\n(n = 58)",
  "Control" = "Control\n(n = 72)"
)

subtitle_text <- sprintf(
  paste0(
    "Brown-Forsythe F(%d, %d) = %.2f",
    "\nFDR q = %s"
  ),
  as.integer(reference$df1),
  as.integer(reference$df2),
  reference$f_statistic,
  format_balance_p(dispersion_q)
)

p <- ggplot(
  dat,
  aes(
    x = group,
    y = absolute_deviation,
    colour = group,
    fill = group
  )
) +

  geom_boxplot(
    width = 0.25,
    alpha = 0.17,
    outlier.shape = NA,
    linewidth = 0.9
  ) +

  ggbeeswarm::geom_quasirandom(
    width = 0.20,
    size = 2.15,
    alpha = 0.65,
    shape = 21,
    stroke = 0.45
  ) +

  geom_point(
    data = mean_summary,

    aes(
      x = group,
      y = mean_deviation,
      colour = group
    ),

    inherit.aes = FALSE,
    shape = 23,
    fill = "white",
    size = 4.2,
    stroke = 1.1
  ) +

  geom_text(
    data = mean_summary,

    aes(
      x = group,
      y = mean_deviation,
      label = sprintf(
        "%.2f",
        mean_deviation
      ),
      colour = group
    ),

    inherit.aes = FALSE,
    nudge_x = 0.28,
    size = 3.5,
    hjust = 0,
    fontface = "bold",
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_discrete(
    labels = group_labels,
    expand = expansion(
      add = c(0.45, 0.65)
    )
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(
      n = 6
    ),

    expand = expansion(
      mult = c(0.025, 0.08)
    )
  ) +

  labs(
    x = NULL,

    y = "Median-centered absolute deviation (log2)",

    subtitle = subtitle_text,

    caption = NULL
  ) +

  balance_theme() +

  theme(
    panel.grid.major.x = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 11
    ),

    plot.subtitle = element_text(
      hjust = 0.5,
      face = "bold",
      size = 10,
      lineheight = 1.2
    )
  )

save_balance_figure(
  p,
  "isoform_balance_absolute_deviation",
  width_mm = 125,
  height_mm = 125
)

cat("\nMEDIAN-CENTERED ABSOLUTE DEVIATIONS\n")

print(
  mean_summary,
  n = Inf,
  width = Inf
)

cat("\nBROWN-FORSYTHE REFERENCE\n")

print(
  reference,
  n = Inf,
  width = Inf
)

cat("\nISOFORM BALANCE ABSOLUTE DEVIATION: PASS\n")
