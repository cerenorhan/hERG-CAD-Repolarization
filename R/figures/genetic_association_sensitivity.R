
# ============================================================
# Genetic association: sensitivity analysis forest plots
# ============================================================

source(
  "R/shared/genetic_association_figure_functions.R"
)

analysis_levels <- c("Firth (n = 130)", "Logistic MLE (n = 130)")
dat <- read_genetic_stats("genetic_association_sensitivity.csv") |>
  mutate(
    analysis_label = case_when(
      estimator == "Firth" ~ "Firth (n = 130)",
      estimator == "Logistic MLE" ~ "Logistic MLE (n = 130)"
    ),
    analysis_label = factor(
      analysis_label,
      levels = rev(analysis_levels)
    ),

    contrast_label = factor(
      unname(CONTRAST_LABELS[contrast]),
      levels = unname(
        CONTRAST_LABELS[CONTRAST_ORDER]
      )
    ),

    role = factor(
      if_else(
        analysis_role == "Primary reference",
        "Primary",
        "Sensitivity"
      ),
      levels = c("Primary", "Sensitivity")
    ),

    model_colour = case_when(
      contrast == "AC vs AA" ~ "#E69F00",
      contrast == "CC vs AA" ~ "#7851A9",
      inheritance_model == "Recessive" ~ "#94A3B8",
      TRUE ~ "#0072B2"
    )
  )

stopifnot(
  nrow(dat) == 12L,
  all(dat$n == 130L),
  !anyNA(dat$analysis_label),
  !anyNA(dat$contrast_label),
  all(table(dat$contrast_label) == 2L)
)

validate_or(dat)

p <- ggplot(
  dat,
  aes(
    x = odds_ratio,
    y = analysis_label
  )
) +

  geom_vline(
    xintercept = 1,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_errorbar(
    aes(
      xmin = ci_lower,
      xmax = ci_upper,
      colour = model_colour
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.7,
    show.legend = FALSE
  ) +

  geom_point(
    aes(
      shape = role,
      colour = model_colour
    ),
    size = 2.9,
    stroke = 1.0
  ) +

  scale_colour_identity(
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      Primary = 19,
      Sensitivity = 1
    ),
    name = NULL
  ) +

  scale_x_log10(
    breaks = OR_BREAKS,
    labels = function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE),
    limits = c(
      min(0.25, min(dat$ci_lower) * 0.9),
      max(64, max(dat$ci_upper) * 1.1)
    )
  ) +

  facet_wrap(
    ~ contrast_label,
    ncol = 2,
    scales = "fixed"
  ) +

  labs(
    x = "CAD case-status odds ratio (95% CI)",
    y = NULL
  ) +

  genetic_theme(base_size = 9) +

  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.y = element_blank(),

    strip.text = element_text(
      size = 9,
      face = "bold"
    ),

    axis.text.y = element_text(
      size = 8
    ),

    panel.spacing = grid::unit(
      1.0, "lines"
    )
  )

save_genetic_figure(
  p,
  "genetic_association_sensitivity",
  width_mm = 180,
  height_mm = 130
)

cat("\nGENETIC ASSOCIATION SENSITIVITY: PASS\n")
