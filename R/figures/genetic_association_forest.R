
# ============================================================
# Genetic association: unadjusted and adjusted Firth models
# ============================================================

source(
  "R/shared/genetic_association_figure_functions.R"
)

dat <- read_genetic_stats(
  "genetic_association_firth.csv"
) |>
  mutate(

    contrast = factor(
      contrast,
      levels = rev(CONTRAST_ORDER)
    ),

    adjustment = factor(
      adjustment,
      levels = c("M0", "M1")
    ),

    y_base = as.integer(contrast),

    y_position = y_base +
      if_else(adjustment == "M0", 0.16, -0.16),

    or_label = sprintf("%.2f", odds_ratio)
  )

stopifnot(
  nrow(dat) == 12L,
  !anyNA(dat$contrast),
  !anyNA(dat$adjustment),
  all(dat$n == 130L)
)

validate_or(dat)

label_x <- max(dat$ci_upper) * 1.35

p <- ggplot(
  dat,
  aes(
    x = odds_ratio,
    y = y_position,
    colour = adjustment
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
      xmin = ci_lower,
      xmax = ci_upper
    ),
    orientation = "y",
    width = 0.11,
    linewidth = 0.85
  ) +

  geom_point(
    aes(shape = adjustment),
    size = 3.5,
    stroke = 1.1
  ) +

  geom_text(
    aes(
      x = label_x,
      label = or_label
    ),
    hjust = 0,
    size = 3.2,
    fontface = "bold",
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = c(
      M0 = "#94A3B8",
      M1 = "#7851A9"
    ),
    labels = c(
      M0 = "Unadjusted",
      M1 = "Age- and sex-adjusted"
    ),
    name = NULL
  ) +

  scale_shape_manual(
    values = c(
      M0 = 1,
      M1 = 19
    ),
    labels = c(
      M0 = "Unadjusted",
      M1 = "Age- and sex-adjusted"
    ),
    name = NULL
  ) +

  scale_x_log10(
    breaks = OR_BREAKS,
    labels = function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE),
    limits = c(
      min(0.25, min(dat$ci_lower) * 0.9),
      label_x * 1.6
    )
  ) +

  scale_y_continuous(
    breaks = 1:6,
    labels = unname(
      CONTRAST_LABELS[rev(CONTRAST_ORDER)]
    ),
    limits = c(0.5, 6.5)
  ) +

  labs(
    x = "CAD case-status odds ratio (95% CI)",
    y = NULL
  ) +

  genetic_theme() +

  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.y = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 9
    )
  )

save_genetic_figure(
  p,
  "genetic_association_forest",
  width_mm = 175,
  height_mm = 145
)

cat("\nGENETIC ASSOCIATION FOREST: PASS\n")
