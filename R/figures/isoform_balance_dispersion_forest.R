
# ============================================================
# Script: isoform_balance_dispersion_forest.R
# ============================================================

source(
  "R/shared/isoform_balance_figure_functions.R"
)

measure_names <- c(
  "sd_ratio" = "Standard deviation",
  "iqr_ratio" = "Interquartile range",
  "mad_ratio" = "Median absolute deviation",
  "interdecile_range_ratio" = "Interdecile range"
)

dat <- read_balance_stats("isoform_balance_dispersion_effects.csv") |>
  filter(effect_measure %in% names(measure_names)) |>
  mutate(measure_label = factor(unname(measure_names[effect_measure]),
    levels = rev(unname(measure_names))),
    y_base = as.integer(measure_label),
    estimate_label = sprintf("%.2fx", estimate))
stopifnot(nrow(dat) == 4L, all(dat$bootstrap_method == "Individual"),
  all(dat$ci_available), all(dat$valid_replicates == 5000L),
  all(dat$ci_lower > 0), all(is.finite(dat$ci_upper)))
p <- ggplot(dat, aes(x = estimate, y = y_base)) +
  geom_vline(xintercept = 1, colour = "#64748B", linetype = "dashed", linewidth = 0.7) +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y",
    width = 0.14, linewidth = 0.85, colour = "#D55E00") +
  geom_point(size = 3.7, colour = "#D55E00") +
  geom_text(aes(x = 4.5, label = estimate_label), hjust = 0, size = 3.6,
    fontface = "bold", colour = "#243447") +

  scale_y_continuous(
    breaks = 1:4,
    labels = rev(unname(measure_names)),
    limits = c(0.5, 4.5)
  ) +

  scale_x_continuous(
    trans = "log2",
    breaks = c(0.5, 1, 2, 4),
    labels = c("0.5", "1", "2", "4"),
    limits = c(0.5, 6)
  ) +

  labs(
    x = "Dispersion ratio (CAD / Control; 95% CI)",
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
  "isoform_balance_dispersion_forest",
  width_mm = 175,
  height_mm = 100
)

print(
  dat |>
    select(
      measure_label,
      bootstrap_method,
      estimate,
      ci_lower,
      ci_upper
    ),
  n = Inf,
  width = Inf
)

cat("\nISOFORM BALANCE DISPERSION FOREST: PASS\n")
