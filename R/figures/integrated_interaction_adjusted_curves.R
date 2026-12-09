
# ============================================================
# WP4.2: Covariate-standardized interaction curves
# ============================================================

source(
  "R/shared/integrated_interaction_figure_functions.R"
)

d <- ii_data()

ref <- ii_read("diagnostics", 75L)

effects <- ii_read("effects", 75L)

support <- ii_read("molecular_support", 6L)

prediction_list <- list()
rug_list <- list()

for (mol in II_MOLECULES) {

  variable <- switch(
    mol,
    "hERG1a" = "a",
    "hERG1b" = "b",
    "Relative isoform balance" = "balance"
  )

  sr <- support |>
    filter(molecule == mol)

  lower <- unique(sr$overlap_lower)
  upper <- unique(sr$overlap_upper)

  stopifnot(
    length(lower) == 1L,
    length(upper) == 1L,
    is.finite(lower),
    is.finite(upper),
    lower < upper
  )

  x_grid <- seq(
    lower,
    upper,
    length.out = 80
  )

  for (m in c("I3", "I5")) {

    fit <- ii_fit(d, mol, m)

    rr <- ref |>
      filter(
        phenotype == "Recorded QTc",
        molecule == mol,
        model == m
      )

    ii_validate_fit(fit, rr)

    V <- sandwich::vcovHC(
      fit,
      type = "HC3"
    )

    beta <- coef(fit)

    er <- effects |>
      filter(
        phenotype == "Recorded QTc",
        molecule == mol,
        model == m
      )

    stopifnot(
      nrow(er) == 1L,

      abs(
        beta[["groupCAD:x"]] -
          er$estimate
      ) < 1e-8
    )

    critical <- qt(
      0.975,
      df.residual(fit)
    )

    for (g in c("CAD", "Control")) {

      index <- paste(
        mol, m, g,
        sep = "_"
      )

      prediction_list[[index]] <- bind_rows(

        lapply(
          x_grid,

          function(xv) {

            nd <- d

            nd$group <- factor(
              rep(g, nrow(nd)),
              levels = levels(d$group)
            )

            nd$x <- xv

            X <- model.matrix(

              delete.response(
                terms(fit)
              ),

              data = nd,

              contrasts.arg =
                fit$contrasts,

              xlev = fit$xlevels
            )

            X <- X[
              ,
              names(beta),
              drop = FALSE
            ]

            L <- colMeans(X)

            mu <- sum(L * beta)

            variance <- as.numeric(
              crossprod(L, V %*% L)
            )

            stopifnot(
              is.finite(variance),
              variance > 0
            )

            se <- sqrt(variance)

            tibble(
              molecule = mol,
              model = m,
              group = g,
              x = xv,

              estimate = mu,

              ci_lower =
                mu - critical * se,

              ci_upper =
                mu + critical * se
            )
          }
        )
      )
    }

    rug_list[[
      paste(mol, m, sep = "_")
    ]] <- tibble(
      molecule = mol,
      model = m,
      group = d$group,
      x = d[[variable]]
    )
  }
}

z <- bind_rows(
  prediction_list
) |>

  mutate(
    molecule = factor(
      molecule,
      levels = II_MOLECULES
    ),

    model = factor(
      model,
      levels = c("I3", "I5")
    )
  )

rugs <- bind_rows(
  rug_list
) |>

  mutate(
    molecule = factor(
      molecule,
      levels = II_MOLECULES
    ),

    model = factor(
      model,
      levels = c("I3", "I5")
    )
  )

stopifnot(
  nrow(z) == 960L,
  nrow(rugs) == 612L
)

ir_validate_ci(z)

cat("\nMODEL RECONSTRUCTION: PASS\n")
cat("COMMON-SUPPORT PREDICTIONS: PASS\n")

model_strip <- c(
  I3 = "I3: Genotype-adjusted",
  I5 = "I5: Genotype + CAD-specific HR"
)

p <- ggplot(
  z,

  aes(
    x = x,
    y = estimate,
    colour = group,
    fill = group
  )
) +

  geom_ribbon(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),

    alpha = 0.16,
    colour = NA
  ) +

  geom_line(
    linewidth = 1
  ) +

  geom_rug(
    data = rugs,

    aes(
      x = x,
      colour = group
    ),

    inherit.aes = FALSE,

    sides = "b",

    alpha = 0.45,

    length = grid::unit(0.035, "npc"),

    show.legend = FALSE
  ) +

  facet_grid(
    model ~ molecule,

    scales = "free_x",

    labeller = labeller(
      model = model_strip,
      molecule = II_MOLECULE_LABELS
    )
  ) +

  scale_colour_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +

  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 4)
  ) +

  labs(
    x = "Log2 molecular expression / relative ratio",
    y = "Covariate-standardized recorded QTc (ms)"
  ) +

  ii_theme(8.5) +

  theme(
    strip.text.y = element_text(size = 7.5),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

ii_export(
  p,
  "integrated_interaction_adjusted_curves",
  190,
  155
)

cat("\nINTEGRATED INTERACTION CURVES: PASS\n")
