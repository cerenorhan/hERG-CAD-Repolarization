
# ============================================================
# WP3.5: Genotype-dependent expression dispersion
# Descriptive analysis
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

d <- ge_read(
  "dispersion",
  18L
)

stopifnot(

  all(
    table(
      d$outcome,
      d$group,
      d$genotype
    ) == 1L
  ),

  all(
    tapply(
      d$n,
      d$outcome,
      sum
    ) == 130L
  )
)

d <- d |>

  pivot_longer(

    cols = c(
      sd_log2,
      iqr_log2,
      mad_log2
    ),

    names_to = "metric",

    values_to = "value"
  ) |>

  mutate(

    metric = factor(

      metric,

      levels = c(
        "sd_log2",
        "iqr_log2",
        "mad_log2"
      ),

      labels = c(
        "SD",
        "IQR",
        "MAD"
      )
    ),

    cell_label = paste0(
      genotype,
      "\n(n = ",
      n,
      ")"
    )
  )

stopifnot(
  nrow(d) == 54L,
  all(is.finite(d$value)),
  all(d$value >= 0)
)

cell_levels <- d |>

  filter(
    outcome == "hERG1a",
    metric == "SD"
  ) |>

  arrange(
    group,
    genotype
  ) |>

  pull(cell_label)

d$cell <- factor(
  d$cell_label,
  levels = cell_levels
)

text_threshold <- max(d$value) * 0.55

p <- ggplot(

  d,

  aes(
    x = cell,
    y = metric,
    fill = value
  )

) +

  geom_tile(
    width = 0.96,
    height = 0.93,
    colour = "white",
    linewidth = 0.6
  ) +

  geom_text(

    aes(

      label = sprintf(
        "%.2f",
        value
      ),

      colour = value > text_threshold
    ),

    size = 3.2,
    fontface = "bold"
  ) +

  scale_colour_manual(

    values = c(
      "TRUE" = "white",
      "FALSE" = "#243447"
    ),

    guide = "none"
  ) +

  scale_fill_gradient(

    low = "#EEF3F8",

    high = "#A61B46",

    limits = c(
      0,
      max(d$value)
    ),

    name = "Dispersion (log2 scale)"
  ) +

  facet_grid(
    outcome ~ group,
    scales = "free_x",
    space = "free_x"
  ) +

  scale_y_discrete(
    limits = rev(
      levels(d$metric)
    )
  ) +

  labs(
    x = "K897T genotype",
    y = NULL
  ) +

  ge_theme(9) +

  theme(

    panel.grid = element_blank(),

    axis.line = element_blank(),

    axis.ticks = element_blank(),

    axis.text = element_text(
      face = "bold",
      size = 8
    )
  )

ge_export(
  p,
  "genotype_expression_dispersion_heatmap",
  width_mm = 175,
  height_mm = 145
)

cat("\nGENOTYPE EXPRESSION DISPERSION HEATMAP: PASS\n")
