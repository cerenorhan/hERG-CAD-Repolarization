
# ============================================================
# Script: expression_skewness_comparison.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

data <- read_expression_qc(
  "expression_transformation_summary.csv"
) |>
  filter(scope %in% c("CAD", "Control")) |>
  select(
    scope,
    variable,
    raw_skewness,
    log2_skewness
  ) |>
  pivot_longer(
    cols = c(raw_skewness, log2_skewness),
    names_to = "scale",
    values_to = "skewness"
  ) |>
  mutate(
    group = factor(
      scope,
      levels = c("CAD", "Control")
    ),

    isoform = if_else(
      variable == "herg1a_expression",
      "hERG1a",
      "hERG1b"
    ),

    scale = factor(
      scale,
      levels = c("raw_skewness", "log2_skewness"),
      labels = c("Original", "Log2")
    ),

    y_position = if_else(
      isoform == "hERG1a",
      2,
      1
    ) + if_else(
      scale == "Original",
      0.18,
      -0.18
    ),

    value_label = sprintf(
      "%+.2f",
      skewness
    )
  )

stopifnot(
  nrow(data) == 8L,
  all(is.finite(data$skewness))
)

p <- ggplot(
  data,
  aes(
    x = skewness,
    y = y_position,
    fill = scale
  )
) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_col(
    orientation = "y",
    width = 0.30
  ) +

  geom_text(
    aes(
      label = value_label,
      hjust = if_else(
        skewness < 0,
        1.15,
        -0.15
      )
    ),
    size = 3,
    colour = "#243447",
    fontface = "bold"
  ) +

  facet_wrap(
    vars(group),
    ncol = 1
  ) +

  scale_fill_manual(
    values = c(
      "Original" = "#94A3B8",
      "Log2" = "#009E73"
    ),
    name = NULL
  ) +

  scale_y_continuous(
    breaks = c(1, 2),
    labels = c("hERG1b", "hERG1a"),
    expand = expansion(add = 0.55)
  ) +

  scale_x_continuous(
    breaks = seq(-1.5, 1.5, by = 0.5),
    expand = expansion(mult = 0.12)
  ) +

  coord_cartesian(
    xlim = c(-1.9, 1.9)
  ) +

  labs(
    x = "Skewness",
    y = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(
    strip.background = element_rect(
      fill = "#F1F5F9",
      colour = NA
    ),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    axis.text.y = element_text(
      face = "bold"
    ),

    panel.grid.major.y = element_blank(),
    legend.position = "bottom"
  )

save_qc_figure(
  plot = p,
  filename = "expression_skewness_comparison",
  width_mm = 145,
  height_mm = 120
)

cat("\nEXPRESSION SKEWNESS FIGURE: PASS\n")
