
# ============================================================
# WP3.6: Recorded QTc genotype and interaction contrasts
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

g <- ecg_read(
  "genetic_contrasts",
  60L
) |>

  filter(
    phenotype == "Recorded QTc",
    model != "G0"
  )

interaction <- ecg_read(
  "interaction",
  15L
) |>

  filter(phenotype == "Recorded QTc") |>

  mutate(scope = "Interaction")

d <- bind_rows(g, interaction)

stopifnot(
  nrow(d) == 12L,
  all(d$n == 102L)
)

ecg_validate_ci(
  d$estimate,
  d$ci_lower,
  d$ci_upper
)

d <- d |>
  mutate(

    scope = factor(
      scope,
      levels = c(
        "Overall",
        "CAD",
        "Control",
        "Interaction"
      )
    ),

    contrast = factor(
      contrast,
      levels = rev(GE_CONTRASTS)
    ),

    sparse_contrast =
      scope %in% c("Control", "Interaction") &
      grepl("CC", contrast),

    label = sprintf(
      "%.1f",
      estimate
    )
  )

label_x <- max(d$ci_upper) + 5

p <- ggplot(
  d,
  aes(
    x = estimate,
    y = contrast,
    colour = scope
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#64748B",
    linewidth = 0.6
  ) +

  geom_errorbar(
    aes(
      xmin = ci_lower,
      xmax = ci_upper
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.8
  ) +

  geom_point(
    aes(shape = sparse_contrast),
    size = 3.2,
    stroke = 1
  ) +

  geom_text(
    aes(
      x = label_x,
      label = label
    ),
    hjust = 0,
    size = 3,
    fontface = "bold",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ scope,
    ncol = 1,
    labeller = as_labeller(c(
      Overall = "Overall genotype contrasts (G1)",
      CAD = "CAD genotype contrasts (G2)",
      Control = "Control genotype contrasts (G2)",
      Interaction = "Direct genotype x CAD interaction"
    ))
  ) +

  scale_colour_manual(
    values = ECG_SCOPE_COLORS,
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      "TRUE" = 1,
      "FALSE" = 19
    ),
    labels = c(
      "TRUE" = "Contrast involving Control-CC (n = 2)",
      "FALSE" = "Other contrasts"
    ),
    name = NULL
  ) +

  scale_x_continuous(
    limits = c(
      min(d$ci_lower) - 5,
      label_x + 9
    ),
    breaks = scales::breaks_pretty(n = 6)
  ) +

  labs(
    x = "Recorded QTc difference (ms; 95% CI)",
    y = NULL
  ) +

  ge_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

ecg_export(
  p,
  "ecg_phenotype_genotype_forest",
  175,
  190
)

cat("\nECG PHENOTYPE GENOTYPE FOREST: PASS\n")
