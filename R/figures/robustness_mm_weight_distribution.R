
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "model_robustness_mm_weights.csv",
  ROB_DIR
)

stopifnot(
  nrow(d) == 16L,
  all(d$converged),
  all(d$n_zero_weight == 0L)
)

d <- d |>
  mutate(
    model_label = model_factor(model_id),

    weight_label = paste0(
      "n(<0.5) = ",
      n_weight_below_0_5
    ),

    group = factor(
      group,
      levels = c("CAD", "Control")
    )
  )

long <- d |>
  pivot_longer(
    cols = c(
      minimum_weight,
      mean_weight,
      median_weight
    ),

    names_to = "statistic",

    values_to = "weight"
  ) |>

  mutate(
    statistic = factor(
      statistic,

      levels = c(
        "minimum_weight",
        "mean_weight",
        "median_weight"
      ),

      labels = c(
        "Minimum",
        "Mean",
        "Median"
      )
    )
  )

p <- ggplot() +

  geom_vline(
    xintercept = 0.5,
    linetype = 2,
    colour = PAL[["Red"]]
  ) +

  geom_segment(
    data = d,
    aes(
      x = minimum_weight,
      xend = median_weight,
      y = model_label,
      yend = model_label,
      colour = group
    ),
    linewidth = 0.6,
    alpha = 0.45
  ) +

  geom_point(
    data = long,
    aes(
      x = weight,
      y = model_label,
      colour = group,
      shape = statistic
    ),
    size = 2.7,
    stroke = 0.8
  ) +

  geom_text(
    data = d,
    aes(
      x = 1.04,
      y = model_label,
      label = weight_label
    ),
    hjust = 0,
    size = 3,
    colour = PAL[["Dark"]]
  ) +

  facet_wrap(
    ~group,
    nrow = 1
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      Minimum = 4,
      Mean = 17,
      Median = 16
    )
  ) +

  scale_x_continuous(
    limits = c(0, 1.48),

    breaks = c(
      0, 0.25, 0.5, 0.75, 1
    )
  ) +

  labs(
    x = "Robust regression weight",
    y = NULL,
    shape = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank()
  )

save_robust_figure(
  p,
  "robustness_mm_weight_distribution",
  190, 120
)

cat("MM WEIGHT SUMMARY: PASS\n")
