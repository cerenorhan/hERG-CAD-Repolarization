
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "bootstrap_contrasts.csv",
  BOOT_DIR
)

stopifnot(
  nrow(d) == 28L,
  all(d$valid_repetitions == 2000L)
)

d <- prepare_contrasts(d)

long <- bind_rows(

  d |>
    transmute(
      section,
      row_key,
      estimate = ols_estimate,
      lower = ols_ci_lower,
      upper = ols_ci_upper,
      interval = "OLS-HC3"
    ),

  d |>
    transmute(
      section,
      row_key,
      estimate = ols_estimate,
      lower = bootstrap_ci_lower,
      upper = bootstrap_ci_upper,
      interval = "Bootstrap percentile"
    )
) |>

  mutate(
    interval = factor(
      interval,

      levels = c(
        "OLS-HC3",
        "Bootstrap percentile"
      )
    )
  )

stopifnot(
  all(long$lower <= long$upper)
)

xrange <- range(
  c(long$lower, long$upper),
  finite = TRUE
)

span <- diff(xrange)

d$label_x <- xrange[2] + span * 0.16

d$stability_label <- sprintf(
  "%.2f%%",
  100 * d$sign_stability
)

pd <- position_dodge(
  width = 0.55
)

p <- ggplot(
  long,
  aes(
    x = estimate,
    y = row_key,
    colour = interval,
    shape = interval,
    group = interval
  )
) +

  geom_vline(
    xintercept = 0,
    colour = "#64748B",
    linetype = 2
  ) +

  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper
    ),
    orientation = "y",
    width = 0.15,
    position = pd,
    linewidth = 0.65
  ) +

  geom_point(
    position = pd,
    size = 2.3,
    stroke = 0.8
  ) +

  geom_text(
    data = d,

    aes(
      x = label_x,
      y = row_key,
      label = stability_label
    ),

    inherit.aes = FALSE,
    hjust = 0.5,
    colour = PAL[["Dark"]],
    fontface = "bold",
    size = 2.7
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
      "OLS-HC3" = PAL[["Purple"]],

      "Bootstrap percentile" =
        PAL[["Green"]]
    )
  ) +

  scale_shape_manual(
    values = c(
      "OLS-HC3" = 1,
      "Bootstrap percentile" = 16
    )
  ) +

  scale_x_continuous(
    breaks = function(limits) {
      b <- scales::breaks_pretty(n = 5)(limits)
      b[b <= xrange[2]]
    },
    sec.axis = dup_axis(breaks = unique(d$label_x),
      labels = "Sign stability (%)", name = NULL)
  ) +

  coord_cartesian(
    xlim = c(
      xrange[1] - span * 0.06,
      xrange[2] + span * 0.34
    )
  ) +

  labs(
    x = "Recorded QTc coefficient (ms; 95% CI)",
    y = NULL,
    colour = NULL,
    shape = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.x.top = element_text(size = 7.5, face = "bold"),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  )

save_robust_figure(
  p,
  "bootstrap_coefficient_stability",
  180, 225
)

cat("BOOTSTRAP COEFFICIENT STABILITY: PASS\n")
