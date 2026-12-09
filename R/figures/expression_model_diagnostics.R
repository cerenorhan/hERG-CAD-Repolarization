
# ============================================================
# Script: expression_model_diagnostics.R
# Purpose: Regression and leave-one-out influence diagnostics
# ============================================================

source(
  "R/shared/expression_statistics_figure_functions.R"
)

model_data <- read_expression_model_data()

isoforms <- c("hERG1a", "hERG1b")

diagnostic_list <- list()

for (isoform_name in isoforms) {

  fit <- fit_expression_model(
    model_data,
    isoform_name,
    adjusted = TRUE
  )

  verify_expression_fit(
    fit,
    isoform_name,
    model = "M1"
  )

  model_n <- nobs(fit)

  X <- model.matrix(fit)

  y <- model.response(
    model.frame(fit)
  )

  beta_full <- unname(
    coef(fit)["groupCAD"]
  )

  group_index <- match(
    "groupCAD",
    colnames(X)
  )

  stopifnot(!is.na(group_index))

  loo_beta <- vapply(
    seq_len(model_n),
    function(i) {

      loo_fit <- lm.fit(
        x = X[-i, , drop = FALSE],
        y = y[-i]
      )

      stopifnot(
        loo_fit$rank == ncol(X)
      )

      unname(
        loo_fit$coefficients[group_index]
      )
    },
    numeric(1)
  )

  cook <- unname(cooks.distance(fit))

  leverage <- unname(hatvalues(fit))

  studentized <- unname(rstudent(fit))

  diagnostic_list[[isoform_name]] <-
    as_tibble(
      data.frame(
        isoform = isoform_name,

        observation_index =
          seq_len(model_n),

        group = as.character(
          model_data$group
        ),

        fitted = unname(fitted(fit)),

        residual = unname(residuals(fit)),

        standardized_residual =
          unname(rstandard(fit)),

        studentized_residual =
          studentized,

        cooks_distance = cook,

        cooks_reference = 4 / model_n,

        leverage = leverage,

        beta_full = beta_full,

        beta_leave_one_out = loo_beta,

        beta_change =
          loo_beta - beta_full,

        ratio_leave_one_out =
          2^loo_beta,

        stringsAsFactors = FALSE
      )
    )
}

diagnostic_data <- bind_rows(
  diagnostic_list
) |>
  mutate(
    isoform = factor(
      isoform,
      levels = isoforms
    ),

    cook_flag =
      cooks_distance > cooks_reference,

    influence_class = if_else(
      cook_flag,
      "Above reference",
      "Within reference"
    )
  )

stopifnot(
  nrow(diagnostic_data) == 260L,

  all(
    is.finite(
      diagnostic_data$beta_leave_one_out
    )
  )
)

# Export aggregate influence results only.
# No observation-level diagnostic table is exported.

loo_summary <- diagnostic_data |>
  group_by(isoform) |>
  summarise(
    n = n(),

    full_model_beta =
      first(beta_full),

    minimum_loo_beta =
      min(beta_leave_one_out),

    maximum_loo_beta =
      max(beta_leave_one_out),

    maximum_absolute_beta_change =
      max(abs(beta_change)),

    median_absolute_beta_change =
      median(abs(beta_change)),

    full_model_ratio =
      2^first(beta_full),

    minimum_loo_ratio =
      min(ratio_leave_one_out),

    maximum_loo_ratio =
      max(ratio_leave_one_out),

    n_direction_reversals = sum(
      sign(beta_leave_one_out) !=
        sign(beta_full)
    ),

    n_cooks_flagged =
      sum(cook_flag),

    .groups = "drop"
  )

output_file <- file.path(
  EXPRESSION_STATS_DIR,
  "differential_expression_loo_summary.csv"
)

# Figure-only execution: do not overwrite a statistical result.
reference <- read.csv(output_file, stringsAsFactors = FALSE)
stopifnot(identical(names(reference), names(loo_summary)),
          nrow(reference) == nrow(loo_summary))
for (nm in names(reference)) {
  lhs <- reference[[nm]]
  rhs <- loo_summary[[nm]]
  if (is.numeric(lhs) && is.numeric(rhs)) {
    stopifnot(isTRUE(all.equal(as.numeric(lhs), as.numeric(rhs),
                              tolerance = 1e-8)))
  } else {
    stopifnot(identical(as.character(lhs), as.character(rhs)))
  }
}

diagnostic_theme <- function() {

  theme_qc(base_size = 9) +

    theme(
      strip.background = element_rect(
        fill = "#F1F5F9",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        size = 10
      ),

      plot.title = element_text(
        face = "bold",
        size = 10
      ),

      panel.spacing = grid::unit(
        5, "mm"
      ),

      legend.position = "none"
    )
}

# ------------------------------------------------------------
# Diagnostic panel 1: Normal Q-Q
# ------------------------------------------------------------

p_qq <- ggplot(
  diagnostic_data,
  aes(
    sample = standardized_residual,
    colour = isoform
  )
) +

  stat_qq_line(
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.55
  ) +

  stat_qq(
    size = 1.5,
    alpha = 0.75
  ) +

  facet_wrap(
    vars(isoform),
    nrow = 1
  ) +

  scale_colour_manual(
    values = EXPRESSION_ISOFORM_COLORS
  ) +

  labs(
    title = "Normal Q-Q",
    x = "Theoretical normal quantiles",
    y = "Standardized residuals"
  ) +

  diagnostic_theme()

# ------------------------------------------------------------
# Diagnostic panel 2: Residuals versus fitted
# ------------------------------------------------------------

p_residual <- ggplot(
  diagnostic_data,
  aes(
    x = fitted,
    y = residual,
    colour = group
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_point(
    size = 1.6,
    alpha = 0.65
  ) +

  geom_smooth(
    aes(group = 1),
    colour = "#475569",
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    linewidth = 0.65
  ) +

  facet_wrap(
    vars(isoform),
    nrow = 1,
    scales = "free_x"
  ) +

  scale_colour_manual(
    values = GROUP_COLORS
  ) +

  labs(
    title = "Residuals versus fitted values",
    x = "Fitted log2 expression",
    y = "Residual"
  ) +

  diagnostic_theme()

# ------------------------------------------------------------
# Diagnostic panel 3: Cook's distance
# ------------------------------------------------------------

p_cook <- ggplot(
  diagnostic_data,
  aes(
    x = observation_index,
    y = cooks_distance,
    colour = influence_class
  )
) +

  geom_hline(
    yintercept = 4 / 130,
    colour = "#A61B46",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_segment(
    aes(
      xend = observation_index,
      y = 0,
      yend = cooks_distance
    ),
    linewidth = 0.55
  ) +

  geom_point(
    size = 1.25
  ) +

  facet_wrap(
    vars(isoform),
    nrow = 1
  ) +

  scale_colour_manual(
    values = c(
      "Above reference" = "#A61B46",
      "Within reference" = "#94A3B8"
    )
  ) +

  labs(
    title = "Cook's distance",
    x = "Observation index",
    y = "Cook's distance"
  ) +

  diagnostic_theme()

# ------------------------------------------------------------
# Diagnostic panel 4: Leave-one-out coefficient changes
# ------------------------------------------------------------

p_loo <- ggplot(
  diagnostic_data,
  aes(
    x = observation_index,
    y = beta_change,
    colour = isoform
  )
) +

  geom_hline(
    yintercept = 0,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_segment(
    aes(
      xend = observation_index,
      y = 0,
      yend = beta_change
    ),
    alpha = 0.65,
    linewidth = 0.5
  ) +

  geom_point(
    size = 1.35
  ) +

  facet_wrap(
    vars(isoform),
    nrow = 1
  ) +

  scale_colour_manual(
    values = EXPRESSION_ISOFORM_COLORS
  ) +

  labs(
    title = "Leave-one-out influence",
    x = "Omitted observation index",
    y = expression(
      Delta * beta[CAD] * " (log2)"
    )
  ) +

  diagnostic_theme()

# ------------------------------------------------------------
# Combine panels using base grid.
# No patchwork or additional dependencies required.
# ------------------------------------------------------------

plots <- list(
  p_qq,
  p_residual,
  p_cook,
  p_loo
)

plot_grobs <- lapply(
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

combined_plot <- grid::grobTree(

  children = do.call(
    grid::gList,
    plot_grobs
  ),

  vp = grid::viewport(
    layout = grid::grid.layout(
      nrow = 4,
      ncol = 1
    )
  )
)

save_expression_statistics_figure(
  plot = combined_plot,
  filename = "expression_model_diagnostics",
  width_mm = 175,
  height_mm = 225
)

cat("\nLEAVE-ONE-OUT INFLUENCE SUMMARY\n")
print(loo_summary, n = Inf, width = Inf)

cat("\nANALYTICAL NOTES\n")
cat("- All full models use 130 records.\n")
cat("- Models are adjusted for age and sex.\n")
cat("- Leave-one-out analyses assess coefficient sensitivity.\n")
cat("- No observations were removed from primary analyses.\n")
cat("- Cook's reference threshold is 4/n.\n")
cat("- No individual-level tables were exported.\n")
cat("- Diagnostic plots are for local use.\n")

cat("\nEXPRESSION MODEL DIAGNOSTICS: PASS\n")
