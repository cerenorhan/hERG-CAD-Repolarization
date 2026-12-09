
# ============================================================
# WP3.6: Clinical ECG phenotype effect forest
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

d <- ecg_read(
  "clinical_comparisons",
  20L
)

stopifnot(all(d$n == 102L))

ecg_validate_ci(
  d$estimate,
  d$ci_lower,
  d$ci_upper
)

d <- d |>
  mutate(

    phenotype = factor(
      phenotype,
      levels = rev(ECG_PHENOTYPES)
    ),

    model = factor(
      model,
      levels = ECG_MODELS
    )
  )

make_panel <- function(data, x_label) {

  pd <- position_dodge(width = 0.65)

  ggplot(
    data,
    aes(
      x = estimate,
      y = phenotype,
      colour = model,
      shape = model
    )
  ) +

    geom_vline(
      xintercept = 0,
      colour = "#64748B",
      linetype = "dashed",
      linewidth = 0.6
    ) +

    geom_errorbar(
      aes(
        xmin = ci_lower,
        xmax = ci_upper
      ),
      orientation = "y",
      position = pd,
      width = 0.12,
      linewidth = 0.75
    ) +

    geom_point(
      position = pd,
      size = 3,
      stroke = 0.9
    ) +

    scale_colour_manual(
      values = ECG_MODEL_COLORS,
      name = NULL,
      labels = c(
        C0 = "C0: Unadjusted",
        C1 = "C1: Age + sex",
        C2 = "C2: Age + sex + HR"
      )
    ) +

    scale_shape_manual(
      values = c(
        C0 = 1,
        C1 = 19,
        C2 = 17
      ),
      name = NULL,
      labels = c(
        C0 = "C0: Unadjusted",
        C1 = "C1: Age + sex",
        C2 = "C2: Age + sex + HR"
      )
    ) +

    labs(
      x = x_label,
      y = NULL
    ) +

    ge_theme(10) +

    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(face = "bold"),
      plot.margin = margin(8, 10, 8, 14, unit = "pt")
    )
}

p_ms <- make_panel(
  filter(d, unit == "ms"),
  "CAD minus Control (ms; 95% CI)"
)

p_hr <- make_panel(
  filter(d, unit == "bpm"),
  "CAD minus Control (bpm; 95% CI)"
) +

  theme(legend.position = "none")

# Combine the two measurement units without
# sharing a common quantitative axis.

g_ms <- herg_ggplot_grob(p_ms)
g_hr <- herg_ggplot_grob(p_hr)
if (length(g_ms$widths) == length(g_hr$widths)) {
  common <- grid::unit.pmax(g_ms$widths, g_hr$widths)
  g_ms$widths <- common
  g_hr$widths <- common
}

p <- grid::grobTree(

  grid::grobTree(
    g_ms,
    vp = grid::viewport(
      layout.pos.row = 1,
      layout.pos.col = 1
    )
  ),

  grid::grobTree(
    g_hr,
    vp = grid::viewport(
      layout.pos.row = 2,
      layout.pos.col = 1
    )
  ),

  vp = grid::viewport(
    layout = grid::grid.layout(
      2, 1,
      heights = grid::unit(c(4, 1), "null")
    )
  )
)

ecg_export(
  p,
  "ecg_phenotype_clinical_forest",
  180,
  185
)

cat("\nECG PHENOTYPE CLINICAL FOREST: PASS\n")
