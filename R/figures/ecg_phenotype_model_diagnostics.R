
# ============================================================
# WP3.6: Recorded QTc model diagnostics
# ============================================================

source("R/shared/ecg_phenotype_figure_functions.R")

s <- as_tibble(
  readRDS(
    "data/processed/herg_cad_clean.rds"
  )
)

stopifnot(
  nrow(s) == 130L,
  anyDuplicated(s$record_id) == 0L
)

d <- s |>
  filter(
    is.finite(qt_ms),
    is.finite(qtc_recorded_ms),
    is.finite(heart_rate_bpm)
  ) |>
  mutate(

    group = factor(
      group,
      levels = c("Control", "CAD")
    ),

    genotype = factor(
      k897t_genotype,
      levels = GE_GENOTYPES
    ),

    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),

    age_centered =
      age_years - mean(age_years),

    response = qtc_recorded_ms
  )

stopifnot(
  nrow(d) == 102L,
  sum(d$group == "CAD") == 58L,
  sum(d$group == "Control") == 44L
)

formulas <- list(

  C1 = response ~
    group + age_centered + sex,

  G1 = response ~
    genotype + group + age_centered + sex,

  G2 = response ~
    genotype * group + age_centered + sex
)

ref <- ecg_read(
  "diagnostics",
  35L
) |>

  filter(
    phenotype == "Recorded QTc",
    model %in% names(formulas)
  )

rows <- lapply(

  names(formulas),

  function(md) {

    fit <- lm(
      formulas[[md]],
      data = d,
      na.action = na.fail
    )

    rr <- ref[ref$model == md, ]

    stopifnot(

      nobs(fit) == 102L,

      nrow(rr) == 1L,

      abs(
        summary(fit)$r.squared -
          rr$r_squared
      ) < 1e-8,

      abs(
        max(cooks.distance(fit)) -
          rr$maximum_cooks_distance
      ) < 1e-8,

      abs(
        max(hatvalues(fit)) -
          rr$maximum_leverage
      ) < 1e-8
    )

    tibble(
      model = md,
      group = d$group,
      index = seq_len(nobs(fit)),
      fitted = fitted(fit),
      residual = residuals(fit),
      standardized = rstandard(fit),
      cook = cooks.distance(fit),
      leverage = hatvalues(fit),
      leverage_reference =
        2 * fit$rank / nobs(fit)
    )
  }
)

z <- bind_rows(rows) |>
  mutate(

    model = factor(
      model,
      levels = names(formulas)
    ),

    cook_flag = cook > 4 / 102,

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

cat("\nMODEL RECONSTRUCTION: PASS\n")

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
    colour = "#7851A9",
    size = 1.35
  ) +

  facet_wrap(~ model, nrow = 1) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  ge_theme(8)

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
    linetype = "dashed",
    colour = "#64748B"
  ) +

  geom_point(
    aes(colour = group),
    size = 1.5,
    alpha = 0.65
  ) +

  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.6,
    colour = "#475569"
  ) +

  facet_wrap(~ model, nrow = 1) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  labs(
    title = "Residuals versus fitted values",
    x = "Fitted recorded QTc (ms)",
    y = "Residual (ms)"
  ) +

  ge_theme(8)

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
    linetype = "dashed",
    colour = "#A61B46"
  ) +

  geom_segment(
    aes(
      xend = index,
      y = 0,
      yend = cook
    ),
    linewidth = 0.4
  ) +

  geom_point(size = 1.25) +

  facet_wrap(~ model, nrow = 1) +

  scale_colour_manual(
    values = c(
      "TRUE" = "#A61B46",
      "FALSE" = "#94A3B8"
    ),
    guide = "none"
  ) +

  labs(
    title = "Cook's distance",
    x = "Observation index",
    y = "Cook's distance"
  ) +

  ge_theme(8)

# ------------------------------------------------------------
# Leverage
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
    aes(yintercept = leverage_reference),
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

  geom_point(size = 1.25) +

  facet_wrap(~ model, nrow = 1) +

  scale_colour_manual(
    values = c(
      "TRUE" = "#A61B46",
      "FALSE" = "#94A3B8"
    ),
    guide = "none"
  ) +

  labs(
    title = "Leverage",
    x = "Observation index",
    y = "Hat value"
  ) +

  ge_theme(8)

# ------------------------------------------------------------
# Combine the diagnostic plots
# ------------------------------------------------------------

plots <- list(
  qq, res, cook, lev
)

grobs <- lapply(

  seq_along(plots),

  function(i) {

    grid::grobTree(
      herg_ggplot_grob(plots[[i]]),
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
    grobs
  ),

  vp = grid::viewport(
    layout = grid::grid.layout(4, 1)
  )
)

ecg_export(
  p,
  "ecg_phenotype_model_diagnostics",
  180,
  260
)

diagnostic_summary <- z |>
  group_by(model) |>
  summarise(
    n = n(),
    maximum_cooks_distance = max(cook),
    n_cooks_flagged = sum(cook_flag),
    maximum_leverage = max(leverage),
    n_high_leverage = sum(leverage_flag),
    .groups = "drop"
  )

print(
  diagnostic_summary,
  n = Inf,
  width = Inf
)

cat("\nECG PHENOTYPE MODEL DIAGNOSTICS: PASS\n")
