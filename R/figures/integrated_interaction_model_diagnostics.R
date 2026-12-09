
# ============================================================
# WP4.2: Integrated interaction model diagnostics
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_data()

ref <- ii_read("diagnostics", 75L)

selected_molecules <- c(
  "hERG1b",
  "Relative isoform balance"
)

selected_models <- c(
  "I3",
  "I5"
)

rows <- list()

for (mol in selected_molecules) {

  for (m in selected_models) {

    fit <- ii_fit(
      d,
      mol,
      m
    )

    rr <- ref |>

      filter(
        phenotype == "Recorded QTc",
        molecule == mol,
        model == m
      )

    ii_validate_fit(fit, rr)

    short_name <- unname(
      II_MOLECULE_LABELS[mol]
    )

    panel_name <- paste(
      short_name,
      m,
      sep = "\n"
    )

    rows[[panel_name]] <- tibble(

      panel = panel_name,

      molecule = mol,

      model = m,

      index = seq_len(nobs(fit)),

      group = d$group,

      fitted = fitted(fit),

      residual = residuals(fit),

      standardized = rstandard(fit),

      cook = cooks.distance(fit),

      leverage = hatvalues(fit),

      cook_threshold =
        4 / nobs(fit),

      leverage_threshold =
        2 * fit$rank / nobs(fit)
    )
  }
}

panel_order <- c(
  "hERG1b\nI3",
  "hERG1b\nI5",
  "Isoform balance\nI3",
  "Isoform balance\nI5"
)

z <- bind_rows(rows) |>

  mutate(

    panel = factor(
      panel,
      levels = panel_order
    ),

    cook_flag =
      cook > cook_threshold,

    leverage_flag =
      leverage > leverage_threshold
  )

stopifnot(
  nrow(z) == 408L,
  !anyNA(z$panel),
  all(is.finite(z$standardized)),
  all(is.finite(z$cook)),
  all(is.finite(z$leverage))
)

cat("\nDIAGNOSTIC MODEL RECONSTRUCTION: PASS\n")

ff <- facet_wrap(
  ~ panel,
  nrow = 1
)

flag_colors <- c(
  "FALSE" = "#94A3B8",
  "TRUE" = "#A61B46"
)

# ------------------------------------------------------------
# Normal Q-Q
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
    aes(colour = molecule),
    size = 1.45
  ) +

  ff +

  scale_colour_manual(
    values = II_COLORS,
    guide = "none"
  ) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  ii_theme(8)

# ------------------------------------------------------------
# Residuals versus fitted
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
    alpha = 0.7,
    size = 1.4
  ) +

  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.65,
    colour = "#475569"
  ) +

  ff +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  labs(
    title = "Residuals versus fitted values",
    x = "Fitted recorded QTc (ms)",
    y = "Residual (ms)"
  ) +

  ii_theme(8)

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
    linewidth = 0.35
  ) +

  geom_point(
    size = 1.25
  ) +

  ff +

  scale_colour_manual(
    values = flag_colors,
    guide = "none"
  ) +

  labs(
    title = "Cook's distance",
    x = "Observation index",
    y = "Cook's distance"
  ) +

  ii_theme(8)

# ------------------------------------------------------------
# Leverage
# ------------------------------------------------------------

thresholds <- z |>

  distinct(
    panel,
    leverage_threshold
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
      yintercept = leverage_threshold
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

    linewidth = 0.35
  ) +

  geom_point(
    size = 1.25
  ) +

  ff +

  scale_colour_manual(
    values = flag_colors,
    guide = "none"
  ) +

  labs(
    title = "Leverage",
    x = "Observation index",
    y = "Hat value"
  ) +

  ii_theme(8)

# ------------------------------------------------------------
# Combine diagnostic panels
# ------------------------------------------------------------

p <- ii_stack(

  list(
    qq,
    res,
    cook,
    lev
  ),

  heights = c(
    1,
    1.2,
    1,
    1
  )
)

ii_export(
  p,
  "integrated_interaction_model_diagnostics",
  190,
  225
)

cat("\nINTEGRATED INTERACTION DIAGNOSTICS: PASS\n")
