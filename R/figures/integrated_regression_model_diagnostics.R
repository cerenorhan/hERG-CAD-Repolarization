
# ============================================================
# WP4.1: Integrated regression model diagnostics
# ============================================================

source(
  "R/shared/integrated_regression_figure_functions.R"
)

options(
  contrasts = c(
    "contr.treatment",
    "contr.poly"
  )
)

d <- ir_data()

fits <- list(

  A4 = lm(
    y ~ group + age_centered + sex +
      genotype + a + b,
    data = d,
    na.action = na.fail
  ),

  A5 = lm(
    y ~ group + age_centered + sex +
      genotype + a + b + hr_centered,
    data = d,
    na.action = na.fail
  )
)

ref <- ir_read(
  "model_comparison", 11L
)

rows <- lapply(

  names(fits),

  function(m) {

    fit <- fits[[m]]

    r <- ref |>
      filter(model == m)

    stopifnot(

      nrow(r) == 1L,

      nobs(fit) == 102L,

      fit$rank == r$n_parameters,

      abs(
        summary(fit)$r.squared -
          r$r_squared
      ) < 1e-8,

      abs(
        max(cooks.distance(fit)) -
          r$maximum_cooks_distance
      ) < 1e-8,

      abs(
        max(hatvalues(fit)) -
          r$maximum_leverage
      ) < 1e-8
    )

    tibble(

      model = m,

      group = d$group,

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

    model = factor(
      model,
      levels = c("A4", "A5")
    ),

    cook_flag =
      cook > cook_reference,

    leverage_flag =
      leverage > leverage_reference
  )

stopifnot(
  nrow(z) == 204L,
  all(is.finite(z$residual)),
  all(is.finite(z$standardized)),
  all(is.finite(z$cook)),
  all(is.finite(z$leverage))
)

cat("\nMODEL RECONSTRUCTION: PASS\n")

diagnostic_labels <- c(
  A4 = "A4: Integrated",
  A5 = "A5: Integrated + HR"
)

diagnostic_facet <- facet_wrap(
  ~ model,
  nrow = 1,
  labeller = as_labeller(
    diagnostic_labels
  )
)

flag_colors <- c(
  "TRUE" = "#A61B46",
  "FALSE" = "#94A3B8"
)

# ------------------------------------------------------------
# 1. Normal Q-Q
# ------------------------------------------------------------

qq <- ggplot(
  z,
  aes(sample = standardized)
) +

  stat_qq_line(
    colour = "#64748B",
    linetype = "dashed"
  ) +

  stat_qq(
    aes(colour = model),
    size = 1.7
  ) +

  diagnostic_facet +

  scale_colour_manual(
    values = c(
      A4 = "#7851A9",
      A5 = "#009E73"
    ),
    guide = "none"
  ) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  ir_theme(8.5)

# ------------------------------------------------------------
# 2. Residuals versus fitted values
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
    colour = "#64748B",
    linetype = "dashed"
  ) +

  geom_point(
    aes(colour = group),
    size = 1.6,
    alpha = 0.7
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

  ir_theme(8.5)

# ------------------------------------------------------------
# 3. Cook's distance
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
    size = 1.5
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

  ir_theme(8.5)

# ------------------------------------------------------------
# 4. Leverage
# ------------------------------------------------------------

thresholds <- z |>
  distinct(
    model,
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
    size = 1.5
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

  ir_theme(8.5)

# ------------------------------------------------------------
# Align and combine diagnostic plots
# ------------------------------------------------------------

grobs <- lapply(
  list(qq, res, cook, lev),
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

ir_export(
  p,
  "integrated_regression_model_diagnostics",
  180,
  250
)

cat("\nINTEGRATED MODEL DIAGNOSTICS: PASS\n")
