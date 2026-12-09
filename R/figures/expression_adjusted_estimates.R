
# ============================================================
# Script: expression_adjusted_estimates.R
# Purpose: Covariate-standardized geometric means
# ============================================================

source(
  "R/shared/expression_statistics_figure_functions.R"
)

model_data <- read_expression_model_data()

isoforms <- c("hERG1a", "hERG1b")

adjusted_results <- bind_rows(

  lapply(
    isoforms,
    function(isoform_name) {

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

      covariance <- expression_hc3(fit)

      beta <- coef(fit)

      critical_value <- qt(
        0.975,
        df = df.residual(fit)
      )

      bind_rows(

        lapply(
          c("CAD", "Control"),
          function(selected_group) {

            new_data <- model_data

            new_data$group <- factor(
              rep(
                selected_group,
                nrow(new_data)
              ),
              levels = levels(model_data$group)
            )

            design <- model.matrix(
              delete.response(terms(fit)),
              data = new_data,
              contrasts.arg = fit$contrasts,
              xlev = fit$xlevels
            )

            stopifnot(
              identical(
                colnames(design),
                names(beta)
              )
            )

            contrast <- colMeans(design)

            log_estimate <- as.numeric(
              crossprod(
                contrast,
                beta
              )
            )

            robust_variance <- as.numeric(
              t(contrast) %*%
                covariance %*%
                contrast
            )

            stopifnot(
              is.finite(robust_variance),
              robust_variance > 0
            )

            robust_se <- sqrt(robust_variance)

            lower <- log_estimate -
              critical_value * robust_se

            upper <- log_estimate +
              critical_value * robust_se

            as_tibble(
              data.frame(
                isoform = isoform_name,
                group = selected_group,

                reference_n = nrow(new_data),

                observed_group_n = sum(
                  model_data$group ==
                    selected_group
                ),

                adjusted_log2_mean =
                  log_estimate,

                robust_se = robust_se,

                log2_ci_lower = lower,
                log2_ci_upper = upper,

                adjusted_geometric_mean =
                  2^log_estimate,

                ci_lower = 2^lower,
                ci_upper = 2^upper,

                stringsAsFactors = FALSE
              )
            )
          }
        )
      )
    }
  )
)

# Validate standardized geometric mean ratios
# against the original adjusted regression.

ratio_check <- adjusted_results |>
  select(
    isoform,
    group,
    adjusted_geometric_mean
  ) |>
  pivot_wider(
    names_from = group,
    values_from = adjusted_geometric_mean
  ) |>
  mutate(
    calculated_ratio = CAD / Control
  ) |>
  left_join(
    read_expression_stats(
      "differential_expression_models.csv"
    ) |>
      filter(model == "M1") |>
      select(
        isoform,
        reference_ratio = ratio
      ),
    by = "isoform"
  )

stopifnot(
  nrow(adjusted_results) == 4L,
  nrow(ratio_check) == 2L,

  all(
    abs(
      ratio_check$calculated_ratio -
        ratio_check$reference_ratio
    ) < 1e-8
  )
)

output_file <- file.path(
  EXPRESSION_STATS_DIR,
  "differential_expression_adjusted_means.csv"
)

# Figure-only execution: do not overwrite a statistical result.
reference <- read.csv(output_file, stringsAsFactors = FALSE)
stopifnot(identical(names(reference), names(adjusted_results)),
          nrow(reference) == nrow(adjusted_results))
for (nm in names(reference)) {
  lhs <- reference[[nm]]
  rhs <- adjusted_results[[nm]]
  if (is.numeric(lhs) && is.numeric(rhs)) {
    stopifnot(isTRUE(all.equal(as.numeric(lhs), as.numeric(rhs),
                              tolerance = 1e-8)))
  } else {
    stopifnot(identical(as.character(lhs), as.character(rhs)))
  }
}

plot_data <- adjusted_results |>
  mutate(
    group = factor(
      group,
      levels = c("CAD", "Control")
    ),

    isoform = factor(
      isoform,
      levels = isoforms
    ),

    estimate_label = sprintf(
      "%.2f",
      adjusted_geometric_mean
    )
  )

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = adjusted_geometric_mean,
    colour = group
  )
) +

  geom_errorbar(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),
    width = 0.14,
    linewidth = 1
  ) +

  geom_point(
    aes(fill = group),
    shape = 21,
    size = 5,
    stroke = 1
  ) +

  geom_text(
    aes(
      y = ci_upper * 1.10,
      label = estimate_label
    ),
    fontface = "bold",
    size = 3.6,
    show.legend = FALSE
  ) +

  facet_wrap(
    vars(isoform),
    nrow = 1
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_y_continuous(
    trans = "log2",
    breaks = c(
      0.25, 0.5, 1, 2, 4, 8, 16
    ),
    expand = expansion(
      mult = c(0.10, 0.20)
    )
  ) +

  labs(
    x = NULL,

    y = "Adjusted geometric mean expression (95% CI)",

    caption = NULL
  ) +

  theme_qc(base_size = 10) +

  theme(
    strip.background = element_rect(
      fill = "#F1F5F9",
      colour = NA
    ),

    strip.text = element_text(
      size = 12,
      face = "bold"
    ),

    axis.text.x = element_text(
      face = "bold",
      size = 10
    ),

    panel.grid.major.x = element_blank(),

    panel.spacing = grid::unit(
      7, "mm"
    ),

    plot.caption = ggplot2::element_blank()
  )

save_expression_statistics_figure(
  plot = p,
  filename = "expression_adjusted_estimates",
  width_mm = 155,
  height_mm = 115
)

cat("\nADJUSTED GEOMETRIC MEANS\n")
print(adjusted_results, n = Inf, width = Inf)

cat("\nRATIO VALIDATION\n")
print(ratio_check, n = Inf, width = Inf)

cat("\nADJUSTED EXPRESSION FIGURE: PASS\n")
