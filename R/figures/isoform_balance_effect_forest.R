
# ============================================================
# Script: isoform_balance_effect_forest.R
# ============================================================

source(
  "R/shared/isoform_balance_figure_functions.R"
)

dat <- read_balance_stats("isoform_balance_models.csv") |>
  mutate(
    display_label = factor(if_else(model == "M0", "M0: Unadjusted", "M1: Age + sex"),
      levels = c("M1: Age + sex", "M0: Unadjusted")),
    role = factor(if_else(model == "M1", "Primary", "Supportive"),
      levels = c("Primary", "Supportive")),
    ratio_label = sprintf("%.3f", ratio)
  )
stopifnot(nrow(dat) == 2L, all(dat$n == 130L), !anyNA(dat$display_label),
  all(dat$ratio_ci_lower > 0), all(dat$ratio_ci_lower <= dat$ratio),
  all(dat$ratio_ci_upper >= dat$ratio))
role_colors <- c(Primary = "#7851A9", Supportive = "#94A3B8")

p <- ggplot(
  dat,
  aes(
    x = ratio,
    y = display_label,
    colour = role
  )
) +

  geom_vline(
    xintercept = 1,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.7
  ) +

  geom_errorbar(
    aes(
      xmin = ratio_ci_lower,
      xmax = ratio_ci_upper
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.85
  ) +

  geom_point(
    aes(shape = role),
    size = 3.7,
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = 2.15,
      label = ratio_label
    ),
    size = 3.5,
    fontface = "bold",
    hjust = 0,
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = role_colors,
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      "Primary" = 19,
      "Supportive" = 1
    ),
    name = NULL
  ) +

  scale_x_continuous(
    trans = "log2",
    breaks = c(
      0.125, 0.25, 0.5, 1, 2
    ),
    labels = c(
      "0.125", "0.25", "0.5", "1", "2"
    ),
    limits = c(0.125, 3)
  ) +

  labs(
    x = "Relative isoform balance ratio (95% CI)",
    y = NULL,

    caption = NULL
  ) +

  balance_theme() +

  theme(
    panel.grid.major.y = element_blank(),
    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 9
    )
  )

save_balance_figure(
  p,
  "isoform_balance_effect_forest",
  width_mm = 170,
  height_mm = 80
)

print(
  dat |>
    select(
      display_label,
      ratio,
      ratio_ci_lower,
      ratio_ci_upper,
      p_value
    ),
  n = Inf,
  width = Inf
)

cat("\nISOFORM BALANCE EFFECT FOREST: PASS\n")
