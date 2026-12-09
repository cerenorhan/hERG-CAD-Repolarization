
# ============================================================
# WP4.2: Interaction variance contribution
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_read("block_tests", 75L) |>

  filter(
    phenotype == "Recorded QTc"
  ) |>

  select(
    molecule,
    model,
    incremental_r_squared,
    partial_r_squared,
    significant
  ) |>

  pivot_longer(

    cols = c(
      incremental_r_squared,
      partial_r_squared
    ),

    names_to = "metric",

    values_to = "value"
  ) |>

  mutate(

    metric = factor(
      metric,

      levels = c(
        "incremental_r_squared",
        "partial_r_squared"
      )
    ),

    molecule = factor(
      molecule,
      levels = rev(II_MOLECULES)
    ),

    percent = 100 * value,

    label = sprintf(
      "%.2f%%",
      percent
    )
  )

stopifnot(
  nrow(d) == 30L,
  all(is.finite(d$percent)),
  all(d$percent >= -1e-8)
)

pd <- position_dodge(
  width = 0.83
)

upper <- max(d$percent) * 1.25

p <- ggplot(
  d,

  aes(
    x = percent,
    y = molecule,
    fill = model,
    group = model
  )
) +

  geom_col(
    width = 0.75,
    orientation = "y",
    position = pd
  ) +

  geom_text(
    aes(label = label),

    position = pd,

    hjust = -0.18,

    size = 2.8,

    fontface = "bold",

    colour = "#243447"
  ) +

  facet_wrap(
    ~ metric,
    ncol = 1,

    labeller = as_labeller(

      c(
        incremental_r_squared =
          "Incremental R-squared",

        partial_r_squared =
          "Partial R-squared"
      )
    )
  ) +

  scale_fill_manual(
    values = II_MODEL_COLORS,
    labels = II_MODEL_LABELS,
    name = NULL
  ) +

  scale_y_discrete(
    labels = II_MOLECULE_LABELS
  ) +

  scale_x_continuous(
    limits = c(0, upper),

    breaks = seq(0, 12, 3),

    labels = function(x) {
      paste0(x, "%")
    },

    expand = expansion(
      mult = c(0, 0)
    )
  ) +

  labs(
    x = "Explained variance contribution of interaction",
    y = NULL
  ) +

  guides(
    fill = guide_legend(
      ncol = 2,
      byrow = TRUE
    )
  ) +

  ii_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),

    axis.text.y = element_text(
      face = "bold"
    ),

    legend.text = element_text(
      size = 8
    )
  )

ii_export(
  p,
  "integrated_interaction_variance_contribution",
  185,
  190
)

cat("\nINTERACTION VARIANCE CONTRIBUTION: PASS\n")
