
# ============================================================
# WP3.5: Omnibus genotype-expression hypothesis heatmap
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

levels_test <- c(
  "M0: Genotype",
  "M1: Adjusted genotype",
  "M2: Genotype x CAD",
  "M2: CAD genotype",
  "M2: Control genotype"
)

d <- ge_read(
  "omnibus",
  15L
) |>

  mutate(

    test_label = case_when(

      model == "M0" ~
        levels_test[1],

      model == "M1" ~
        levels_test[2],

      model == "M2" &
        scope == "Overall" ~
        levels_test[3],

      model == "M2" &
        scope == "CAD" ~
        levels_test[4],

      model == "M2" &
        scope == "Control" ~
        levels_test[5]
    ),

    test_label = factor(
      test_label,
      levels = rev(levels_test)
    ),

    score = -log10(p_fdr),

    q_label = if_else(

      p_fdr < 0.001,

      formatC(
        p_fdr,
        format = "e",
        digits = 2
      ),

      sprintf(
        "%.4f",
        p_fdr
      )
    ),

    significance = p_fdr < 0.05
  )

stopifnot(

  all(d$n == 130L),

  all(
    d$p_fdr > 0 &
      d$p_fdr <= 1
  ),

  !anyNA(d$test_label),

  all(
    table(
      d$outcome,
      d$test_label
    ) == 1L
  )
)

p <- ggplot(

  d,

  aes(
    x = outcome,
    y = test_label,
    fill = score
  )

) +

  geom_tile(
    width = 0.96,
    height = 0.93,
    colour = "white",
    linewidth = 0.6
  ) +

  geom_tile(

    data = d |>
      filter(significance),

    width = 0.96,
    height = 0.93,
    fill = NA,
    colour = "#243447",
    linewidth = 1
  ) +

  geom_text(

    aes(
      label = q_label,
      colour = score > 1
    ),

    size = 3.6,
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

    high = "#7851A9",

    limits = c(
      0,
      max(1.5, max(d$score))
    ),

    name = expression(
      -log[10] * "(FDR q)"
    )
  ) +

  scale_x_discrete(

    position = "top",

    labels = c(

      "hERG1a" = "hERG1a",

      "hERG1b" = "hERG1b",

      "Relative isoform balance" =
        "Isoform balance"
    )
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  ge_theme(9) +

  theme(

    panel.grid = element_blank(),

    axis.line = element_blank(),

    axis.ticks = element_blank(),

    axis.text = element_text(
      face = "bold"
    )
  )

ge_export(
  p,
  "genotype_expression_omnibus_heatmap",
  width_mm = 165,
  height_mm = 105
)

cat("\nGENOTYPE EXPRESSION OMNIBUS HEATMAP: PASS\n")
