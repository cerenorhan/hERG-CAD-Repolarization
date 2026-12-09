
# ============================================================
# WP3.5: Interaction model diagnostics
# ============================================================

source(
  "R/shared/genotype_expression_figure_functions.R"
)

s <- as_tibble(
  readRDS(
    "data/processed/herg_cad_clean.rds"
  )
)

stopifnot(

  nrow(s) == 130L,

  anyDuplicated(
    s$record_id
  ) == 0L
)

d <- s |>

  mutate(

    group = factor(
      group,
      levels = c(
        "Control",
        "CAD"
      )
    ),

    genotype = factor(
      k897t_genotype,
      levels = GE_GENOTYPES
    ),

    sex = factor(
      sex,
      levels = c(
        "Male",
        "Female"
      )
    ),

    age_centered =
      age_years - mean(age_years),

    a = log2(
      herg1a_expression
    ),

    b = log2(
      herg1b_expression
    ),

    balance = b - a
  )

stopifnot(

  all(is.finite(d$a)),

  all(is.finite(d$b)),

  all(is.finite(d$balance))
)

vars <- setNames(

  c(
    "a",
    "b",
    "balance"
  ),

  GE_OUTCOMES
)

ref <- ge_read(
  "diagnostics",
  9L
) |>

  filter(model == "M2")

# ------------------------------------------------------------
# Refit and validate the full interaction models
# ------------------------------------------------------------

rows <- lapply(

  GE_OUTCOMES,

  function(out) {

    model_data <- d

    model_data$response <-
      model_data[[vars[[out]]]]

    fit <- lm(

      response ~ genotype * group +
        age_centered + sex,

      data = model_data,

      na.action = na.fail
    )

    stopifnot(

      nobs(fit) == 130L,

      fit$rank == 8L
    )

    rr <- ref[
      ref$outcome == out,
    ]

    stopifnot(

      nrow(rr) == 1L,

      abs(
        summary(fit)$r.squared -
          rr$r_squared
      ) < 1e-8,

      abs(
        max(cooks.distance(fit)) -
          rr$maximum_cooks_distance
      ) < 1e-8
    )

    tibble(

      outcome = out,

      group = model_data$group,

      index = seq_len(
        nobs(fit)
      ),

      standardized = rstandard(fit),

      residual = residuals(fit),

      fitted = fitted(fit),

      cook = cooks.distance(fit)
    )
  }
)

z <- bind_rows(rows) |>

  mutate(

    outcome = factor(
      outcome,
      levels = GE_OUTCOMES
    ),

    flag = cook > 4 / 130
  )

stopifnot(

  nrow(z) == 390L,

  all(is.finite(z$standardized)),

  all(is.finite(z$residual)),

  all(is.finite(z$fitted)),

  all(is.finite(z$cook))
)

cat("\nM2 MODEL RECONSTRUCTION: PASS\n")

# ------------------------------------------------------------
# Panel row 1: Normal Q-Q plots
# ------------------------------------------------------------

qq <- ggplot(

  z,

  aes(
    sample = standardized,
    colour = outcome
  )

) +

  stat_qq_line(
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  stat_qq(
    size = 1.5
  ) +

  facet_wrap(
    ~ outcome,
    nrow = 1
  ) +

  scale_colour_manual(
    values = GE_OUTCOME_COLORS,
    guide = "none"
  ) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  ge_theme(8)

# ------------------------------------------------------------
# Panel row 2: Residuals versus fitted values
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

    size = 1.35,
    alpha = 0.75
  ) +

  geom_smooth(

    method = "loess",

    formula = y ~ x,

    se = FALSE,

    colour = "#475569",

    linewidth = 0.6
  ) +

  facet_wrap(
    ~ outcome,
    nrow = 1
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  labs(

    title = "Residuals versus fitted values",

    x = "Fitted log2 outcome",

    y = "Residual"
  ) +

  ge_theme(8)

# ------------------------------------------------------------
# Panel row 3: Cook's distance
# ------------------------------------------------------------

cook <- ggplot(

  z,

  aes(
    x = index,
    y = cook,
    colour = flag
  )

) +

  geom_hline(

    yintercept = 4 / 130,

    linetype = "dashed",

    colour = "#A61B46",

    linewidth = 0.6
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
    size = 1.4
  ) +

  facet_wrap(
    ~ outcome,
    nrow = 1
  ) +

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
# Combine the diagnostic plots
# ------------------------------------------------------------

plots <- list(
  qq,
  res,
  cook
)

grobs <- lapply(

  seq_along(plots),

  function(i) {

    grid::grobTree(

      herg_ggplot_grob(
        plots[[i]]
      ),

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

    layout = grid::grid.layout(
      3, 1
    )
  )
)

# ------------------------------------------------------------
# Export
# ------------------------------------------------------------

ge_export(
  p,
  "genotype_expression_model_diagnostics",
  width_mm = 180,
  height_mm = 205
)

diagnostic_summary <- z |>

  group_by(outcome) |>

  summarise(

    n = n(),

    maximum_cooks_distance =
      max(cook),

    n_cooks_flagged =
      sum(flag),

    .groups = "drop"
  )

print(
  diagnostic_summary,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE EXPRESSION MODEL DIAGNOSTICS: PASS\n")
