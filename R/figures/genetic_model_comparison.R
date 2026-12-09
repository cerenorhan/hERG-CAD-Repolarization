
# ============================================================
# Genetic model comparison: adjusted omnibus FDR
# ============================================================

source(
  "R/shared/genetic_association_figure_functions.R"
)

dat <- read_genetic_stats(
  "genetic_association_omnibus.csv"
) |>
  filter(adjustment == "M1") |>
  arrange(p_fdr) |>
  mutate(

    model_label = factor(
      inheritance_model,
      levels = rev(inheritance_model)
    ),

    significance = if_else(
      p_fdr < 0.05,
      "FDR q < 0.05",
      "Not significant"
    ),

    neg_log10_fdr = -log10(p_fdr),

    fdr_label = if_else(
      p_fdr < 0.001,
      formatC(
        p_fdr,
        format = "e",
        digits = 2
      ),
      sprintf("%.3f", p_fdr)
    )
  )

stopifnot(
  nrow(dat) == 5L,
  all(is.finite(dat$neg_log10_fdr)),
  all(dat$p_fdr > 0 & dat$p_fdr <= 1)
)

label_x <- max(dat$neg_log10_fdr) + 0.22

p <- ggplot(
  dat,
  aes(
    x = neg_log10_fdr,
    y = model_label,
    fill = significance
  )
) +

  geom_col(
    width = 0.52,
    alpha = 0.95
  ) +

  geom_vline(
    xintercept = -log10(0.05),
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.7
  ) +

  geom_text(
    aes(
      x = label_x, label = paste0("q = ", fdr_label)
    ),
    hjust = 0,
    size = 3.5,
    fontface = "bold",
    colour = "#243447",
    show.legend = FALSE
  ) +

  scale_fill_manual(
    values = c(
      "FDR q < 0.05" = "#7851A9",
      "Not significant" = "#94A3B8"
    ),
    name = NULL
  ) +

  scale_x_continuous(
    breaks = 0:7,
    expand = expansion(
      mult = c(0, 0.34)
    )
  ) +

  labs(
    x = expression(-log[10] * "(FDR q)"),
    y = NULL
  ) +

  genetic_theme() +

  theme(
    axis.line.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),

    axis.text.y = element_text(
      face = "bold",
      size = 10
    )
  )

save_genetic_figure(
  p,
  "genetic_model_comparison",
  width_mm = 155,
  height_mm = 110
)

cat("\nGENETIC MODEL COMPARISON: PASS\n")
