
# ============================================================
# WP4.2: Integrated interaction figure utilities
# ============================================================

source("R/shared/integrated_regression_figure_functions.R")

suppressPackageStartupMessages({
  library(sandwich)
})

IR_FIGURES <- "results/figures/integrated_interaction"

II_STATS <- "results/statistics/integrated_interaction"

II_MOLECULES <- c(
  "hERG1a",
  "hERG1b",
  "Relative isoform balance"
)

II_MOLECULE_LABELS <- c(
  "hERG1a" = "hERG1a",
  "hERG1b" = "hERG1b",
  "Relative isoform balance" = "Isoform balance"
)

II_COLORS <- c(
  "hERG1a" = "#0072B2",
  "hERG1b" = "#7851A9",
  "Relative isoform balance" = "#009E73"
)

II_MODELS <- paste0("I", 1:5)

II_MODEL_LABELS <- c(
  I1 = "I1: Baseline",
  I2 = "I2: HR",
  I3 = "I3: Genotype",
  I4 = "I4: Genotype + HR",
  I5 = "I5: Genotype + CAD-specific HR"
)

II_MODEL_COLORS <- c(
  I1 = "#94A3B8",
  I2 = "#56B4E9",
  I3 = "#7851A9",
  I4 = "#0072B2",
  I5 = "#009E73"
)

II_PHENOTYPES <- c(
  "Recorded QTc",
  "Bazett QTc",
  "Fridericia QTc",
  "Framingham QTc",
  "Hodges QTc"
)

ii_read <- function(name, expected_rows) {

  path <- file.path(
    II_STATS,
    paste0(
      "integrated_interaction_",
      name,
      ".csv"
    )
  )

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )

  stopifnot(nrow(d) == expected_rows)

  if ("n" %in% names(d)) {
    stopifnot(all(d$n == 102L))
  }

  if ("molecule" %in% names(d)) {
    d$molecule <- factor(
      d$molecule,
      levels = II_MOLECULES
    )
    stopifnot(!anyNA(d$molecule))
  }

  if ("model" %in% names(d)) {
    d$model <- factor(
      d$model,
      levels = II_MODELS
    )
    stopifnot(!anyNA(d$model))
  }

  if ("phenotype" %in% names(d)) {
    d$phenotype <- factor(
      d$phenotype,
      levels = II_PHENOTYPES
    )
    stopifnot(!anyNA(d$phenotype))
  }

  if ("p_fdr" %in% names(d)) {
    stopifnot(
      all(is.finite(d$p_fdr)),
      all(d$p_fdr >= 0),
      all(d$p_fdr <= 1)
    )
    d$significant <- d$p_fdr < 0.05
  }

  d
}

ii_theme <- function(base_size = 9) {

  ir_theme(base_size) +

    theme(
      plot.caption = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      panel.spacing = grid::unit(1, "lines")
    )
}

ii_significance <- function() {

  scale_shape_manual(
    values = c(
      "FALSE" = 1,
      "TRUE" = 19
    ),

    labels = c(
      "FALSE" = "FDR q >= 0.05",
      "TRUE" = "FDR q < 0.05"
    ),

    name = NULL
  )
}

ii_format_q <- function(q) {

  ifelse(
    q < 0.001,
    formatC(q, format = "e", digits = 2),
    sprintf("%.4f", q)
  )
}

ii_data <- function() {

  d <- ir_data()

  d$balance <- d$b - d$a

  stopifnot(
    nrow(d) == 102L,
    all(is.finite(d$balance))
  )

  d
}

ii_fit <- function(d, molecule, model) {

  variable <- switch(
    as.character(molecule),
    "hERG1a" = "a",
    "hERG1b" = "b",
    "Relative isoform balance" = "balance",
    stop("Unknown molecular predictor.")
  )

  d$x <- d[[variable]]

  formula_list <- list(

    I1 = y ~ group * x +
      age_centered + sex,

    I2 = y ~ group * x +
      age_centered + sex + hr_centered,

    I3 = y ~ group * x +
      age_centered + sex + genotype,

    I4 = y ~ group * x +
      age_centered + sex + genotype +
      hr_centered,

    I5 = y ~ group * x +
      age_centered + sex + genotype +
      hr_centered + group:hr_centered
  )

  fit <- lm(
    formula_list[[model]],
    data = d,
    na.action = na.fail
  )

  stopifnot(
    nobs(fit) == 102L,
    all(is.finite(coef(fit)))
  )

  fit
}

ii_validate_fit <- function(fit, ref) {

  stopifnot(
    nrow(ref) == 1L,

    fit$rank == ref$n_parameters,

    abs(
      summary(fit)$r.squared -
        ref$r_squared
    ) < 1e-8,

    abs(
      max(cooks.distance(fit)) -
        ref$maximum_cooks_distance
    ) < 1e-8,

    abs(
      max(hatvalues(fit)) -
        ref$maximum_leverage
    ) < 1e-8
  )
}

ii_export <- function(
  p, name, width_mm, height_mm
) {

  ir_export(
    p,
    name,
    width_mm,
    height_mm
  )
}

ii_stack <- function(
  plots,
  heights = rep(1, length(plots))
) {

  grobs <- lapply(
    plots,
    herg_ggplot_grob
  )

  lengths <- vapply(
    grobs,
    function(g) length(g$widths),
    integer(1)
  )

  if (length(unique(lengths)) == 1L) {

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

  grid::grobTree(

    children = do.call(
      grid::gList,
      children
    ),

    vp = grid::viewport(
      layout = grid::grid.layout(
        length(plots),
        1,

        heights = grid::unit(
          heights,
          "null"
        )
      )
    )
  )
}
