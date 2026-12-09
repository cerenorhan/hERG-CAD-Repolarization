
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "model_robustness_mm_effects.csv",
  ROB_DIR
)

stopifnot(
  nrow(d) == 28L,
  all(d$mm_converged),
  all(is.finite(d$mm_estimate))
)

d <- prepare_contrasts(d)

long <- d |>
  pivot_longer(
    cols = c(ols_estimate, mm_estimate),
    names_to = "estimator",
    values_to = "estimate"
  ) |>
  mutate(
    estimator = factor(
      estimator,
      levels = c(
        "ols_estimate",
        "mm_estimate"
      ),
      labels = c(
        "OLS",
        "Robust MM"
      )
    )
  )

p <- ggplot() +

  geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "#64748B"
  ) +

  geom_segment(
    data = d,
    aes(
      x = ols_estimate,
      xend = mm_estimate,
      y = row_key,
      yend = row_key
    ),
    colour = "#94A3B8",
    linewidth = 0.7
  ) +

  geom_point(
    data = long,
    aes(
      x = estimate,
      y = row_key,
      colour = estimator,
      shape = estimator
    ),
    size = 2.6
  ) +

  facet_grid(
    section ~ .,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_y_discrete(
    labels = short_contrast_label
  ) +

  scale_colour_manual(
    values = c(
      OLS = PAL[["Purple"]],
      "Robust MM" = PAL[["Green"]]
    )
  ) +

  scale_shape_manual(
    values = c(
      OLS = 1,
      "Robust MM" = 16
    )
  ) +

  labs(
    x = "Recorded QTc coefficient (ms)",
    y = NULL,
    colour = NULL,
    shape = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank()
  )

save_robust_figure(
  p,
  "robustness_mm_effect_comparison",
  175, 220
)

cat("MM EFFECT COMPARISON: PASS\n")
