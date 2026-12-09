
# ============================================================
# WP3.7: Recorded QTc E2 model diagnostics
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_long_data()

rows <- lapply(

  MC_MOLECULES,

  function(m) {

    a <- d |>

      filter(
        molecular_variable == m
      )

    fit <- mc_fit(
      d, m, model = "E2"
    )

    tibble(

      molecular_variable = m,

      group = a$group,

      index = seq_len(nobs(fit)),

      fitted = fitted(fit),

      residual = residuals(fit),

      standardized = rstandard(fit),

      cook = cooks.distance(fit),

      leverage = hatvalues(fit),

      cook_reference =
        4 / nobs(fit),

      leverage_reference =
        2 * fit$rank / nobs(fit)
    )
  }
)

z <- bind_rows(rows) |>

  mutate(

    molecular_variable = factor(
      molecular_variable,
      levels = MC_MOLECULES
    ),

    cook_flag =
      cook > cook_reference,

    leverage_flag =
      leverage > leverage_reference
  )

stopifnot(

  nrow(z) == 306L,

  all(is.finite(z$residual)),

  all(is.finite(z$standardized)),

  all(is.finite(z$cook)),

  all(is.finite(z$leverage))
)

diagnostic_facet <- facet_wrap(
  ~ molecular_variable,
  nrow = 1,
  labeller = as_labeller(
    MC_SHORT_LABELS
  )
)

flag_colors <- c(
  "TRUE" = "#A61B46",
  "FALSE" = "#94A3B8"
)

# ------------------------------------------------------------
# Normal Q-Q
# ------------------------------------------------------------

qq <- ggplot(
  z,
  aes(
    sample = standardized
  )
) +

  stat_qq_line(
    colour = "#64748B",
    linetype = "dashed"
  ) +

  stat_qq(
    aes(
      colour = molecular_variable
    ),
    size = 1.4
  ) +

  diagnostic_facet +

  scale_colour_manual(
    values = MC_COLORS,
    guide = "none"
  ) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  mc_theme(8)

# ------------------------------------------------------------
# Residuals versus fitted values
# ------------------------------------------------------------

res <- ggplot(
  z,
  aes(
    x = fitted,
    y = residual
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +

  geom_point(
    aes(colour = group),
    alpha = 0.65,
    size = 1.45
  ) +

  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    colour = "#475569",
    linewidth = 0.65
  ) +

  diagnostic_facet +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  labs(
    title = "Residuals versus fitted values",
    x = "Fitted recorded QTc (ms)",
    y = "Residual (ms)"
  ) +

  mc_theme(8)

# ------------------------------------------------------------
# Cook's distance
# ------------------------------------------------------------

cook <- ggplot(
  z,
  aes(
    x = index,
    y = cook,
    colour = cook_flag
  )
) +

  geom_hline(
    yintercept = 4 / 102,
    colour = "#A61B46",
    linetype = "dashed"
  ) +

  geom_segment(
    aes(
      xend = index,
      y = 0,
      yend = cook
    ),
    linewidth = 0.4
  ) +

  geom_point(
    size = 1.3
  ) +

  diagnostic_facet +

  scale_colour_manual(
    values = flag_colors,
    guide = "none"
  ) +

  labs(
    title = "Cook's distance",
    x = "Observation index",
    y = "Cook's distance"
  ) +

  mc_theme(8)

# ------------------------------------------------------------
# Leverage
# ------------------------------------------------------------

thresholds <- z |>

  distinct(
    molecular_variable,
    leverage_reference
  )

lev <- ggplot(
  z,
  aes(
    x = index,
    y = leverage,
    colour = leverage_flag
  )
) +

  geom_hline(
    data = thresholds,
    aes(
      yintercept = leverage_reference
    ),
    colour = "#A61B46",
    linetype = "dashed"
  ) +

  geom_segment(
    aes(
      xend = index,
      y = 0,
      yend = leverage
    ),
    linewidth = 0.4
  ) +

  geom_point(
    size = 1.3
  ) +

  diagnostic_facet +

  scale_colour_manual(
    values = flag_colors,
    guide = "none"
  ) +

  labs(
    title = "Leverage",
    x = "Observation index",
    y = "Hat value"
  ) +

  mc_theme(8)

# ------------------------------------------------------------
# Align and combine diagnostic rows
# ------------------------------------------------------------

plots <- list(
  qq, res, cook, lev
)

grobs <- lapply(
  plots,
  herg_ggplot_grob
)

width_lengths <- vapply(
  grobs,
  function(g) length(g$widths),
  integer(1)
)

if (
  length(unique(width_lengths)) == 1L
) {

  common_widths <- do.call(
    grid::unit.pmax,
    lapply(
      grobs,
      function(g) g$widths
    )
  )

  grobs <- lapply(
    grobs,
    function(g) {

      g$widths <- common_widths
      g
    }
  )
}

children <- lapply(

  seq_along(grobs),

  function(i) {

    grid::grobTree(
      grobs[[i]],

      vp = grid::viewport(
        layout.pos.row = i,
        layout.pos.col = 1
      )
    )
  }
)

p <- grid::grobTree(

  children = do.call(
    grid::gList,
    children
  ),

  vp = grid::viewport(

    layout = grid::grid.layout(
      4, 1
    )
  )
)

mc_export(
  p,
  "molecular_clinical_model_diagnostics",
  180,
  260
)

cat(
  "\nMOLECULAR CLINICAL MODEL DIAGNOSTICS: PASS\n"
)
