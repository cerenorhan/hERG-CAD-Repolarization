
# ============================================================
# WP3.7: Molecular contribution to explained variance
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_read(
  "diagnostics", 81L
) |>

  filter(
    phenotype == "Recorded QTc",
    model %in% c("E1", "E2", "E3")
  )

stopifnot(
  nrow(d) == 9L,
  all(d$n == 102L),

  all(
    d$partial_r_squared >= 0 &
      d$partial_r_squared <= 1
  ),

  all(
    abs(
      d$r_squared -
        d$reduced_model_r_squared -
        d$incremental_r_squared
    ) < 1e-8
  )
)

d <- d |>

  select(
    molecular_variable,
    model,
    incremental_r_squared,
    partial_r_squared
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

    molecular_variable = factor(
      molecular_variable,
      levels = rev(MC_MOLECULES)
    ),

    model = factor(
      model,
      levels = c("E1", "E2", "E3")
    ),

    metric = factor(
      metric,
      levels = c(
        "incremental_r_squared",
        "partial_r_squared"
      )
    ),

    value_percent =
      100 * value,

    label = sprintf(
      "%.2f%%",
      value_percent
    )
  )

pd <- position_dodge(
  width = 0.75
)

upper <- max(
  d$value_percent
) * 1.35

p <- ggplot(
  d,
  aes(
    x = value_percent,
    y = molecular_variable,
    fill = model
  )
) +

  geom_col(
    orientation = "y",
    position = pd,
    width = 0.62
  ) +

  geom_text(
    aes(label = label),
    position = pd,
    hjust = -0.15,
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
    values = MC_MODEL_COLORS,

    labels = c(
      E1 = "E1: Molecular predictor",
      E2 = "E2: Expression x CAD interaction",
      E3 = "E3: Molecular predictor (HR-adjusted)"
    ),

    name = NULL
  ) +

  scale_y_discrete(
    labels = MC_SHORT_LABELS
  ) +

  scale_x_continuous(
    limits = c(0, upper),

    labels = function(x) {
      paste0(x, "%")
    },

    expand = expansion(
      mult = c(0, 0)
    )
  ) +

  labs(
    x = "Explained variance contribution",
    y = NULL
  ) +

  guides(
    fill = guide_legend(
      ncol = 1
    )
  ) +

  mc_theme(9) +

  theme(
    panel.grid.major.y =
      element_blank(),

    axis.text.y = element_text(
      face = "bold"
    )
  )

mc_export(
  p,
  "molecular_clinical_variance_contribution",
  175,
  160
)

cat(
  "\nMOLECULAR CLINICAL VARIANCE CONTRIBUTION: PASS\n"
)
