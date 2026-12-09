
# ============================================================
# Script: baseline_effect_size_forest.R
# Purpose: Rank-biserial effects with bootstrap 95% CIs
# ============================================================

source("R/shared/baseline_figure_functions.R")

data <- read_baseline(
  "baseline_group_comparisons.csv"
) |>
  filter(
    effect_measure == "Rank-biserial correlation",
    is.finite(effect_estimate),
    is.finite(ci_lower),
    is.finite(ci_upper),
    is.finite(p_fdr)
  ) |>
  mutate(

    short_label = unname(
      BASELINE_LABELS[variable]
    ),

    display_label = sprintf(
      "%s\n(%d / %d)",
      short_label,
      n_cad,
      n_control
    ),

    result = case_when(

      p_fdr >= 0.05 ~
        "Not significant",

      effect_estimate > 0 ~
        "Higher ranks in CAD",

      effect_estimate < 0 ~
        "Higher ranks in Control",

      TRUE ~ "Not significant"
    ),

    result = factor(
      result,
      levels = c(
        "Higher ranks in CAD",
        "Higher ranks in Control",
        "Not significant"
      )
    )
  ) |>
  arrange(
    desc(abs(effect_estimate))
  ) |>
  mutate(
    display_label = factor(
      display_label,
      levels = rev(display_label)
    )
  )

stopifnot(
  nrow(data) == 12L,
  !anyNA(data$short_label),
  all(abs(data$effect_estimate) <= 1),
  all(data$ci_lower <= data$ci_upper)
)

effect_colors <- c(
  "Higher ranks in CAD" = GROUP_COLORS[["CAD"]],
  "Higher ranks in Control" = GROUP_COLORS[["Control"]],
  "Not significant" = "#94A3B8"
)

p <- ggplot(
  data,
  aes(
    x = effect_estimate,
    y = display_label,
    colour = result
  )
) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_segment(
    aes(
      x = ci_lower,
      xend = ci_upper,
      yend = display_label
    ),
    linewidth = 0.9
  ) +

  geom_point(
    size = 3.2,
    shape = 21,
    fill = "white",
    stroke = 1.0
  ) +

  scale_colour_manual(
    values = effect_colors,
    name = "FDR-adjusted comparison"
  ) +

  scale_x_continuous(
    breaks = seq(-1, 1, by = 0.25),
    limits = c(-1, 1),
    expand = expansion(mult = 0.03)
  ) +

  labs(
    x = "Rank-biserial correlation (95% CI)",
    y = NULL,

    caption = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(
    panel.grid.major.y = element_blank(),

    axis.line.y = element_blank(),

    axis.text.y = element_text(
      size = 9,
      face = "bold",
      lineheight = 1.0
    ),

    legend.position = "bottom",

    legend.box = "vertical",

    plot.caption = ggplot2::element_blank()
  ) +

  guides(
    colour = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      nrow = 2,
      byrow = TRUE
    )
  )

save_baseline_figure(
  plot = p,
  filename = "baseline_effect_size_forest",
  width_mm = 165,
  height_mm = 175
)

cat("\nBASELINE EFFECT SIZE SUMMARY\n")

print(
  data |>
    select(
      short_label,
      n_cad,
      n_control,
      effect_estimate,
      ci_lower,
      ci_upper,
      p_fdr
    ),
  n = Inf,
  width = Inf
)

cat("\nBASELINE FOREST PLOT: PASS\n")
