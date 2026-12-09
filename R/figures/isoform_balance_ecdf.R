
# ============================================================
# Script: isoform_balance_ecdf.R
# Purpose: Empirical cumulative distribution
# ============================================================

source(
  "R/shared/isoform_balance_figure_functions.R"
)

dat <- read_balance_data()

group_labels <- c(
  "CAD" = "CAD (n = 58)",
  "Control" = "Control (n = 72)"
)

p <- ggplot(
  dat,
  aes(
    x = balance,
    colour = group
  )
) +

  geom_hline(
    yintercept = c(
      0.10,
      0.50,
      0.90
    ),
    colour = "#94A3B8",
    linetype = "dotted",
    linewidth = 0.5
  ) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.55
  ) +

  stat_ecdf(
    geom = "step",
    pad = TRUE,
    linewidth = 1.15
  ) +

  geom_rug(
    aes(colour = group),
    sides = "b",
    alpha = 0.45,
    linewidth = 0.45,
    length = grid::unit(
      0.025,
      "npc"
    ),
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    breaks = c("CAD", "Control"),
    labels = group_labels,
    name = NULL
  ) +

  scale_x_continuous(
    breaks = seq(-8, 8, 2),
    expand = expansion(
      mult = 0.04
    )
  ) +

  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = scales::label_percent(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(0.025, 0.025)
    )
  ) +

  labs(
    x = balance_axis_label,
    y = "Cumulative proportion",

    caption = NULL
  ) +

  balance_theme()

save_balance_figure(
  p,
  "isoform_balance_ecdf",
  width_mm = 145,
  height_mm = 115
)

cat("\nISOFORM BALANCE ECDF: PASS\n")
