
# ============================================================
# WP3.7: Adjusted molecular expression x CAD interaction
# ============================================================

source(
  "R/shared/molecular_clinical_figure_functions.R"
)

d <- mc_long_data()

effects <- mc_read(
  "regression_effects", 123L
) |>

  filter(
    phenotype == "Recorded QTc",
    model == "E2"
  )

stopifnot(
  nrow(effects) == 9L,
  all(effects$n == 102L)
)

prediction_list <- list()

for (m in MC_MOLECULES) {

  a <- d |>
    filter(molecular_variable == m)

  fit <- mc_fit(
    d, m, model = "E2"
  )

  V <- mc_hc3(fit)

  beta <- coef(fit)

  interaction_term <- intersect(
    c("x:groupCAD", "groupCAD:x"),
    names(beta)
  )

  stopifnot(
    length(interaction_term) == 1L
  )

  slope_control <- unname(
    beta["x"]
  )

  slope_cad <- unname(
    beta["x"] + beta[interaction_term]
  )

  slope_difference <- unname(
    beta[interaction_term]
  )

  ref <- effects |>

    filter(
      molecular_variable == m
    )

  stopifnot(

    abs(
      slope_control -
        ref$estimate[
          ref$scope == "Control"
        ]
    ) < 1e-8,

    abs(
      slope_cad -
        ref$estimate[
          ref$scope == "CAD"
        ]
    ) < 1e-8,

    abs(
      slope_difference -
        ref$estimate[
          ref$scope == "CAD minus Control"
        ]
    ) < 1e-8,

    abs(
      sqrt(
        V[interaction_term, interaction_term]
      ) -

        ref$robust_se[
          ref$scope == "CAD minus Control"
        ]

    ) < 1e-8
  )

  sex_weights <- prop.table(
    table(a$sex)
  )

  for (g in c("Control", "CAD")) {

    observed_x <- a$x[
      a$group == g
    ]

    x_grid <- seq(
      min(observed_x),
      max(observed_x),
      length.out = 120
    )

    # Standardize predictions at the common mean age
    # and observed sex distribution of all 102 records.

    nd <- expand.grid(
      x = x_grid,
      sex = levels(a$sex),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    nd$sex <- factor(
      nd$sex,
      levels = levels(a$sex)
    )

    nd$group <- factor(
      rep(g, nrow(nd)),
      levels = levels(a$group)
    )

    nd$age_centered <- 0

    X <- model.matrix(
      delete.response(terms(fit)),
      data = nd,
      contrasts.arg = fit$contrasts,
      xlev = fit$xlevels
    )

    X <- X[
      ,
      names(beta),
      drop = FALSE
    ]

    L <- t(
      vapply(
        seq_along(x_grid),

        function(k) {

          idx <- which(
            nd$x == x_grid[k]
          )

          w <- as.numeric(
            sex_weights[
              as.character(nd$sex[idx])
            ]
          )

          stopifnot(
            abs(sum(w) - 1) < 1e-10
          )

          colSums(
            X[idx, , drop = FALSE] * w
          )
        },

        numeric(length(beta))
      )
    )

    estimate <- drop(
      L %*% beta
    )

    variance <- rowSums(
      (L %*% V) * L
    )

    stopifnot(
      all(variance >= -1e-10)
    )

    se <- sqrt(
      pmax(variance, 0)
    )

    critical <- qt(
      0.975,
      df.residual(fit)
    )

    prediction_list[[
      paste(m, g, sep = "_")
    ]] <- tibble(

      molecular_variable = m,

      group = g,

      x = x_grid,

      adjusted_mean = estimate,

      ci_lower =
        estimate - critical * se,

      ci_upper =
        estimate + critical * se
    )
  }
}

pred <- bind_rows(
  prediction_list
) |>

  mutate(
    molecular_variable = factor(
      molecular_variable,
      levels = MC_MOLECULES
    ),

    group = factor(
      group,
      levels = c("CAD", "Control")
    )
  )

stopifnot(
  nrow(pred) == 720L
)

ecg_validate_ci(
  pred$adjusted_mean,
  pred$ci_lower,
  pred$ci_upper
)

interaction_ref <- effects |>

  filter(
    scope == "CAD minus Control"
  )

strip_labels <- setNames(

  sprintf(
    "%s\nInteraction q = %.4f",

    MC_SHORT_LABELS[
      as.character(
        interaction_ref$molecular_variable
      )
    ],

    interaction_ref$p_fdr
  ),

  as.character(
    interaction_ref$molecular_variable
  )
)

p <- ggplot(
  pred,
  aes(
    x = x,
    y = adjusted_mean,
    colour = group,
    fill = group
  )
) +

  geom_ribbon(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),
    alpha = 0.15,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.0
  ) +

  # Rugs show observed predictor distributions.
  # They do not represent adjusted outcome values.

  geom_rug(
    data = d,
    aes(
      x = x,
      colour = group
    ),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.35,
    linewidth = 0.35,
    show.legend = FALSE
  ) +

  facet_wrap(
    ~ molecular_variable,
    nrow = 1,
    scales = "free_x",
    labeller = as_labeller(
      strip_labels
    )
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    breaks = c("CAD", "Control"),
    name = NULL
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(
      n = 5
    )
  ) +

  labs(
    x = "Log2 molecular expression / relative ratio",
    y = "Adjusted recorded QTc (ms)"
  ) +

  mc_theme(9) +

  theme(
    panel.spacing = grid::unit(
      1.0, "lines"
    ),

    strip.text = element_text(
      size = 8.5,
      face = "bold",
      lineheight = 1.1
    )
  )

mc_export(
  p,
  "molecular_clinical_interaction",
  180,
  110
)

cat("\nMODEL AND INTERACTION VALIDATION: PASS\n")
cat("\nMOLECULAR CLINICAL INTERACTION: PASS\n")
