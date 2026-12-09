
# ============================================================
# WP4.2: QTc definition sensitivity heatmap
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_read("effects", 75L) |>

  mutate(

    phenotype = factor(
      phenotype,
      levels = rev(II_PHENOTYPES)
    ),

    signed_log_q =
      sign(estimate) *
      (-log10(pmax(p_fdr, 1e-300))),

    label = paste0(
      sprintf("%+.2f", estimate),
      "\n",
      "q = ",
      ii_format_q(p_fdr)
    )
  )

stopifnot(
  nrow(d) == 75L,
  all(is.finite(d$signed_log_q))
)

lim <- max(
  abs(d$signed_log_q)
)

d <- d |>

  mutate(
    dark_cell =
      abs(signed_log_q) > 0.60 * lim
  )

sig <- d |>
  filter(significant)

p <- ggplot(
  d,

  aes(
    x = model,
    y = phenotype,
    fill = signed_log_q
  )
) +

  geom_tile(
    width = 0.96,
    height = 0.90,
    colour = "white",
    linewidth = 0.9
  ) +

  geom_tile(
    data = sig,

    width = 0.96,
    height = 0.90,

    fill = NA,
    colour = "#243447",
    linewidth = 0.9
  ) +

  geom_text(
    aes(
      label = label,
      colour = dark_cell
    ),

    fontface = "bold",
    size = 2.6,
    lineheight = 0.95
  ) +

  facet_wrap(
    ~ molecule,
    ncol = 1,

    labeller = as_labeller(
      II_MOLECULE_LABELS
    )
  ) +

  scale_fill_gradient2(
    low = "#0072B2",
    mid = "#F4F5F8",
    high = "#D55E00",

    midpoint = 0,

    limits = c(-lim, lim),

    name = expression(
      sign(beta) %*% -log[10]("FDR q")
    )
  ) +

  scale_colour_manual(
    values = c(
      "FALSE" = "#243447",
      "TRUE" = "#FFFFFF"
    ),

    guide = "none"
  ) +

  scale_x_discrete(
    position = "top"
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  guides(

    fill = guide_colourbar(
      barwidth = grid::unit(60, "mm"),
      barheight = grid::unit(4, "mm")
    )
  ) +

  ii_theme(8.5) +

  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),

    axis.text.x = element_text(
      face = "bold"
    ),

    axis.text.y = element_text(
      face = "bold"
    )
  )

ii_export(
  p,
  "integrated_interaction_qtc_heatmap",
  190,
  220
)

cat("\nINTEGRATED QTc HEATMAP: PASS\n")
