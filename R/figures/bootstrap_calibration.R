
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "bootstrap_calibration.csv",
  BOOT_DIR
)

stopifnot(
  nrow(d) == 34L,
  all(d$valid_repetitions == 2000L)
)

d <- d |>
  mutate(
    model_label = model_factor(model_id),

    metric = factor(
      metric,

      levels = c(
        "Calibration_slope",
        "Calibration_in_the_large_ms"
      ),

      labels = c(
        "Calibration slope",
        "Calibration-in-the-large (ms)"
      )
    )
  )

reference <- d |>
  distinct(
    metric,
    ideal_value
  )

p <- ggplot(
  d,
  aes(
    x = optimism_corrected,
    y = model_label
  )
) +

  geom_vline(
    data = reference,

    aes(
      xintercept = ideal_value
    ),

    linetype = 2,
    colour = "#64748B"
  ) +

  geom_segment(
    aes(
      x = ideal_value,
      xend = optimism_corrected,
      yend = model_label
    ),

    colour = "#94A3B8",
    linewidth = 0.7
  ) +

  geom_point(
    colour = PAL[["Green"]],
    size = 2.7
  ) +

  facet_wrap(
    ~metric,
    nrow = 1,
    scales = "free_x"
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.10, 0.10)
    )
  ) +

  labs(
    x = "Optimism-corrected calibration",
    y = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank()
  )

save_robust_figure(
  p,
  "bootstrap_calibration",
  175, 165
)

cat("BOOTSTRAP CALIBRATION: PASS\n")
