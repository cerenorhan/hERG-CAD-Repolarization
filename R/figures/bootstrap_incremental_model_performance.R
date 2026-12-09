
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "bootstrap_model_comparisons.csv",
  BOOT_DIR
)

stopifnot(
  nrow(d) == 39L,
  all(d$valid_repetitions == 2000L)
)

comparison_order <- unique(
  paste(
    d$reference_model,
    d$candidate_model,
    sep = " -> "
  )
)

d <- d |>
  mutate(
    comparison_label = factor(
      paste(
        reference_model,
        candidate_model,
        sep = " -> "
      ),

      levels = rev(comparison_order)
    )
  )

long <- d |>
  pivot_longer(
    cols = c(
      apparent_improvement,
      optimism_corrected_improvement
    ),

    names_to = "performance_type",
    values_to = "value"
  ) |>

  mutate(
    value = ifelse(
      metric == "R_squared",
      value * 100,
      value
    ),

    metric = factor(
      metric,

      levels = c(
        "R_squared",
        "RMSE_ms",
        "MAE_ms"
      ),

      labels = c(
        "R-squared gain (pp)",
        "RMSE reduction (ms)",
        "MAE reduction (ms)"
      )
    ),

    performance_type = factor(
      performance_type,

      levels = c(
        "apparent_improvement",
        "optimism_corrected_improvement"
      ),

      labels = c(
        "Apparent",
        "Optimism-corrected"
      )
    )
  )

p <- ggplot(
  long,
  aes(
    x = value,
    y = comparison_label,
    fill = performance_type
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "#64748B"
  ) +

  geom_col(
    position = position_dodge(
      width = 0.76
    ),

    width = 0.65
  ) +

  scale_y_discrete(labels = function(x) {
    x <- gsub("I3_hERG1b", "I3: hERG1b", x, fixed = TRUE)
    x <- gsub("I3_Balance", "I3: Balance", x, fixed = TRUE)
    gsub(" -> ", " to ", x, fixed = TRUE)
  }) +

  facet_wrap(
    ~metric,
    nrow = 1,
    scales = "free_x"
  ) +

  scale_fill_manual(
    values = c(
      Apparent = PAL[["Gray"]],

      "Optimism-corrected" =
        PAL[["Purple"]]
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.08, 0.10)
    )
  ) +

  labs(
    x = "Performance improvement",
    y = NULL,
    fill = NULL
  ) +

  robust_theme(9) +

  theme(
    panel.grid.major.y = element_blank()
  )

save_robust_figure(
  p,
  "bootstrap_incremental_model_performance",
  180, 145
)

cat("INCREMENTAL PERFORMANCE: PASS\n")
