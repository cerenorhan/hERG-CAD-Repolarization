
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "model_robustness_nonlinearity.csv",
  ROB_DIR
)

stopifnot(
  nrow(d) == 8L,
  all(d$p_fdr > 0),
  all(d$p_fdr <= 1)
)

d <- d |>
  mutate(
    model_label = model_factor(model_id),

    delta_r2_pp = 100 * incremental_r_squared,

    neglog_q = -log10(p_fdr)
  )

metric_labels <- c(
  delta_r2_pp = "Incremental R-squared (pp)",
  delta_AIC = "Delta AIC (quadratic - linear)",
  delta_BIC = "Delta BIC (quadratic - linear)",
  neglog_q = "-log10(FDR q)"
)

long <- d |>
  pivot_longer(
    cols = all_of(names(metric_labels)),
    names_to = "metric",
    values_to = "value"
  ) |>

  mutate(
    metric = factor(
      metric,
      levels = names(metric_labels),
      labels = unname(metric_labels)
    )
  )

reference <- tibble(
  metric = factor(
    unname(metric_labels),
    levels = unname(metric_labels)
  ),

  threshold = c(
    0, 0, 0, -log10(0.05)
  )
)

p <- ggplot(
  long,
  aes(
    x = value,
    y = model_label
  )
) +

  geom_vline(
    data = reference,
    aes(xintercept = threshold),
    linetype = 2,
    colour = "#64748B"
  ) +

  geom_segment(
    aes(
      x = 0,
      xend = value,
      yend = model_label
    ),
    colour = PAL[["Gray"]],
    linewidth = 0.7
  ) +

  geom_point(
    colour = PAL[["Purple"]],
    size = 2.7
  ) +

  facet_wrap(
    ~metric,
    ncol = 2,
    scales = "free_x"
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.08, 0.12)
    )
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank()
  )

save_robust_figure(
  p,
  "robustness_nonlinearity_assessment",
  180, 145
)

cat("NONLINEARITY ASSESSMENT: PASS\n")
