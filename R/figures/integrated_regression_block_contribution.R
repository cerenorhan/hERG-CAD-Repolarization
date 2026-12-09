
# ============================================================
# WP4.1: Conditional genetic-molecular block contribution
# ============================================================

source(
  "R/shared/integrated_regression_figure_functions.R"
)

d <- ir_read(
  "block_tests", 14L
) |>

  filter(
    full_model %in% c("A4", "A5"),
    reduced_model != "A4"
  ) |>

  mutate(

    block = case_when(

      reduced_model %in% c("A3", "A3H") ~
        "Genetic block",

      reduced_model %in% c("A1", "A1H") ~
        "Molecular block",

      reduced_model %in% c("A0", "A0H") ~
        "Combined block",

      TRUE ~ NA_character_
    ),

    block = factor(
      block,
      levels = c(
        "Combined block",
        "Molecular block",
        "Genetic block"
      )
    ),

    adjustment = if_else(
      full_model == "A4",
      "Without HR adjustment",
      "HR-conditional"
    ),

    adjustment = factor(
      adjustment,
      levels = c(
        "Without HR adjustment",
        "HR-conditional"
      )
    )
  )

stopifnot(
  nrow(d) == 6L,
  !anyNA(d$block),
  all(d$p_fdr > 0),
  all(d$p_fdr <= 1)
)

block_colors <- c(
  "Without HR adjustment" = "#7851A9",
  "HR-conditional" = "#009E73"
)

z <- d |>

  select(
    block,
    adjustment,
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

    metric = factor(
      metric,
      levels = c(
        "incremental_r_squared",
        "partial_r_squared"
      )
    ),

    percent = 100 * value,

    label = sprintf(
      "%.2f%%",
      percent
    )
  )

pd <- position_dodge(
  width = 0.72
)

p1 <- ggplot(
  z,
  aes(
    x = percent,
    y = block,
    fill = adjustment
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
    size = 3,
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
    values = block_colors,
    name = NULL
  ) +

  scale_x_continuous(
    limits = c(0, 20),

    breaks = seq(0, 20, 5),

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

  ir_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold"),
    legend.position = "none"
  )

# ------------------------------------------------------------
# Robust Wald FDR results
# ------------------------------------------------------------

d <- d |>

  mutate(
    neg_log_q = -log10(p_fdr),

    q_label = sprintf(
      "q = %.4f",
      p_fdr
    )
  )

p2 <- ggplot(
  d,
  aes(
    x = neg_log_q,
    y = block,
    colour = adjustment,
    group = adjustment
  )
) +

  geom_vline(
    xintercept = -log10(0.05),
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_point(
    position = pd,
    size = 3.7
  ) +

  geom_text(
    aes(label = q_label),
    position = pd,
    hjust = -0.20,
    fontface = "bold",
    size = 3,
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = block_colors,
    name = NULL
  ) +

  scale_x_continuous(
    limits = c(
      0,
      max(d$neg_log_q) + 1.15
    ),

    breaks = seq(0, 3, 0.5)
  ) +

  labs(
    title = "Robust Wald block tests",
    x = expression(-log[10]("FDR q")),
    y = NULL
  ) +

  ir_theme(9) +

  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

# ------------------------------------------------------------
# Align and combine panels
# ------------------------------------------------------------

g1 <- herg_ggplot_grob(p1)
g2 <- herg_ggplot_grob(p2)

if (length(g1$widths) == length(g2$widths)) {

  common_widths <- grid::unit.pmax(
    g1$widths,
    g2$widths
  )

  g1$widths <- common_widths
  g2$widths <- common_widths
}

p <- grid::grobTree(

  grid::grobTree(
    g1,
    vp = grid::viewport(
      layout.pos.row = 1,
      layout.pos.col = 1
    )
  ),

  grid::grobTree(
    g2,
    vp = grid::viewport(
      layout.pos.row = 2,
      layout.pos.col = 1
    )
  ),

  vp = grid::viewport(
    layout = grid::grid.layout(
      2, 1,
      heights = grid::unit(
        c(2, 1.15),
        "null"
      )
    )
  )
)

ir_export(
  p,
  "integrated_regression_block_contribution",
  180,
  205
)

cat("\nINTEGRATED BLOCK CONTRIBUTION: PASS\n")
