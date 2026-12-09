
# ============================================================
# WP3.6: QTc genetic hypothesis heatmap
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

test_levels <- c(
  "G0: Genotype",
  "G1: Adjusted genotype",
  "G2: Genotype x CAD",
  "G2: CAD genotype",
  "G2: Control genotype"
)

d <- ecg_read(
  "genetic_omnibus",
  25L
) |>
  mutate(

    phenotype = factor(
      phenotype,
      levels = rev(ECG_QTC)
    ),

    test_label = case_when(

      model == "G0" ~ test_levels[1],

      model == "G1" ~ test_levels[2],

      model == "G2" &
        scope == "Overall" ~ test_levels[3],

      model == "G2" &
        scope == "CAD" ~ test_levels[4],

      model == "G2" &
        scope == "Control" ~ test_levels[5]
    ),

    test_label = factor(
      test_label,
      levels = test_levels
    ),

    score = -log10(p_fdr),

    q_label = if_else(
      p_fdr < 0.001,
      formatC(
        p_fdr,
        format = "e",
        digits = 2
      ),
      sprintf("%.4f", p_fdr)
    )
  )

stopifnot(
  all(d$n == 102L),
  all(d$p_fdr > 0 & d$p_fdr <= 1),
  !anyNA(d$test_label)
)

text_threshold <- max(d$score) * 0.50

p <- ggplot(
  d,
  aes(
    x = test_label,
    y = phenotype,
    fill = score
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
      label = q_label,
      colour = score > text_threshold
    ),
    size = 3,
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
    limits = c(0, max(d$score)),
    name = expression(-log[10] * "(FDR q)")
  ) +

  scale_x_discrete(
    position = "top",
    labels = c(
      "G0: Genotype" =
        "G0\nGenotype",

      "G1: Adjusted genotype" =
        "G1\nAdjusted",

      "G2: Genotype x CAD" =
        "G2\nInteraction\nControl CC n=2",

      "G2: CAD genotype" =
        "G2\nCAD",

      "G2: Control genotype" =
        "G2\nControl\nCC n=2"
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
    axis.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 7.5, lineheight = 0.95)
  )

ecg_export(
  p,
  "ecg_phenotype_genetic_heatmap",
  185,
  120
)

cat("\nECG PHENOTYPE GENETIC HEATMAP: PASS\n")
