
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "bootstrap_performance.csv",
  BOOT_DIR
)

stopifnot(
  nrow(d) == 85L,
  all(d$valid_repetitions == 2000L)
)

d <- d |>
  filter(
    metric %in% names(METRIC_LABELS)
  ) |>

  mutate(
    model_label = model_factor(model_id),

    metric = factor(
      metric,
      levels = names(METRIC_LABELS),
      labels = unname(METRIC_LABELS)
    )
  )

stopifnot(nrow(d) == 51L)

long <- d |>
  pivot_longer(
    cols = c(
      apparent,
      optimism_corrected
    ),

    names_to = "performance_type",
    values_to = "value"
  ) |>

  mutate(
    performance_type = factor(
      performance_type,

      levels = c(
        "apparent",
        "optimism_corrected"
      ),

      labels = c(
        "Apparent",
        "Optimism-corrected"
      )
    )
  )

p <- ggplot() +

  geom_segment(
    data = d,

    aes(
      x = apparent,
      xend = optimism_corrected,
      y = model_label,
      yend = model_label
    ),

    colour = "#AAB7C8",
    linewidth = 0.9
  ) +

  geom_point(
    data = long,

    aes(
      x = value,
      y = model_label,
      colour = performance_type,
      shape = performance_type
    ),

    size = 2.8,
    stroke = 0.9
  ) +

  facet_wrap(
    ~metric,
    nrow = 1,
    scales = "free_x"
  ) +

  scale_colour_manual(
    values = c(
      Apparent = PAL[["Gray"]],

      "Optimism-corrected" =
        PAL[["Purple"]]
    )
  ) +

  scale_shape_manual(
    values = c(
      Apparent = 1,
      "Optimism-corrected" = 16
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.08, 0.08)
    )
  ) +

  labs(
    x = NULL,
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
  "bootstrap_corrected_performance",
  180, 165
)

cat("CORRECTED PERFORMANCE: PASS\n")
