
# ============================================================
# Project: hERG-CAD-Repolarization
# WP4.1: Integrated genetic-molecular regression models
#
# Full cohort: n = 130
# ECG-available observations: n = 102
# Primary outcome: recorded QTc (ms)
# Inference: OLS with HC3 robust covariance
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

options(
  contrasts = c("contr.treatment", "contr.poly")
)

Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

N_FULL <- 130L
N_ECG <- 102L

input_file <- "data/processed/herg_cad_clean.rds"

output_dir <-
  "results/statistics/integrated_regression"

previous_dir <-
  "results/statistics/molecular_clinical"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(input_file))

source_data <- as_tibble(readRDS(input_file))

required_variables <- c(
  "record_id",
  "group",
  "age_years",
  "sex",
  "k897t_genotype",
  "herg1a_expression",
  "herg1b_expression",
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

stopifnot(
  nrow(source_data) == N_FULL,

  all(required_variables %in% names(source_data)),

  !anyNA(source_data$record_id),

  anyDuplicated(source_data$record_id) == 0L,

  all(is.finite(source_data$herg1a_expression)),

  all(is.finite(source_data$herg1b_expression)),

  all(source_data$herg1a_expression > 0),

  all(source_data$herg1b_expression > 0)
)

# ------------------------------------------------------------
# 2. Prepare the analysis data
# ------------------------------------------------------------

full_data <- source_data |>
  mutate(

    group = factor(
      group,
      levels = c("Control", "CAD")
    ),

    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),

    genotype = factor(
      k897t_genotype,
      levels = c("AA", "AC", "CC")
    ),

    a = log2(herg1a_expression),

    b = log2(herg1b_expression),

    balance = b - a,

    ecg_available =
      is.finite(qt_ms) &
      is.finite(qtc_recorded_ms) &
      is.finite(heart_rate_bpm)
  )

stopifnot(
  !anyNA(full_data$group),
  !anyNA(full_data$sex),
  !anyNA(full_data$genotype),

  all(is.finite(full_data$age_years)),

  sum(full_data$group == "CAD") == 58L,

  sum(full_data$group == "Control") == 72L,

  sum(full_data$ecg_available) == N_ECG
)

for (v in c(
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)) {

  stopifnot(
    identical(
      is.finite(full_data[[v]]),
      full_data$ecg_available
    )
  )
}

dat <- full_data |>
  filter(ecg_available) |>
  mutate(

    y = qtc_recorded_ms,

    age_centered =
      age_years - mean(age_years),

    hr_centered =
      heart_rate_bpm - mean(heart_rate_bpm)
  )

stopifnot(

  nrow(dat) == N_ECG,

  sum(dat$group == "CAD") == 58L,

  sum(dat$group == "Control") == 44L,

  all(is.finite(dat$y)),

  all(is.finite(dat$a)),

  all(is.finite(dat$b)),

  all(is.finite(dat$balance)),

  all(is.finite(dat$hr_centered)),

  all(dat$heart_rate_bpm > 0),

  all(dat$y > 0)
)

expected_cells <- matrix(
  c(
    32, 10, 2,
    10, 38, 10
  ),
  nrow = 2,
  byrow = TRUE
)

observed_cells <- table(
  dat$group,
  dat$genotype
)

stopifnot(
  all(
    unname(observed_cells) ==
      expected_cells
  )
)

cat("\nDATA VALIDATION: PASS\n")
cat("FULL COHORT:", nrow(full_data), "\n")
cat("ECG AVAILABLE:", nrow(dat), "\n\n")

print(observed_cells)

# ------------------------------------------------------------
# 3. Cohort availability
# ------------------------------------------------------------

availability <- full_data |>
  group_by(group, genotype) |>
  summarise(

    n_total = n(),

    n_available = sum(ecg_available),

    n_missing = sum(!ecg_available),

    available_percent =
      100 * n_available / n_total,

    .groups = "drop"
  )

stopifnot(
  nrow(availability) == 6L,

  sum(availability$n_total) == N_FULL,

  sum(availability$n_available) == N_ECG,

  sum(availability$n_missing) == 28L
)

# ------------------------------------------------------------
# 4. Model specifications
# ------------------------------------------------------------

formulas <- list(

  A0 = y ~
    group + age_centered + sex,

  A1 = y ~
    group + age_centered + sex +
    genotype,

  A2a = y ~
    group + age_centered + sex +
    a,

  A2b = y ~
    group + age_centered + sex +
    b,

  A2c = y ~
    group + age_centered + sex +
    balance,

  A3 = y ~
    group + age_centered + sex +
    a + b,

  A4 = y ~
    group + age_centered + sex +
    genotype + a + b,

  A5 = y ~
    group + age_centered + sex +
    genotype + a + b +
    hr_centered,

  A0H = y ~
    group + age_centered + sex +
    hr_centered,

  A1H = y ~
    group + age_centered + sex +
    genotype + hr_centered,

  A3H = y ~
    group + age_centered + sex +
    a + b + hr_centered
)

model_labels <- c(

  A0 = "Clinical reference",

  A1 = "Genetic model",

  A2a = "hERG1a model",

  A2b = "hERG1b model",

  A2c = "Relative isoform balance model",

  A3 = "Joint molecular model",

  A4 = "Integrated genetic-molecular model",

  A5 = "HR-conditional integrated model",

  A0H = "HR-conditional clinical reference",

  A1H = "HR-conditional genetic model",

  A3H = "HR-conditional molecular model"
)

expected_p <- c(

  A0 = 4L,

  A1 = 6L,

  A2a = 5L,

  A2b = 5L,

  A2c = 5L,

  A3 = 6L,

  A4 = 8L,

  A5 = 9L,

  A0H = 5L,

  A1H = 7L,

  A3H = 7L
)

# ------------------------------------------------------------
# 5. Fit all models using the same observations
# ------------------------------------------------------------

fits <- lapply(

  formulas,

  function(f) {

    lm(
      f,
      data = dat,
      na.action = na.fail
    )
  }
)

for (m in names(fits)) {

  fit <- fits[[m]]

  stopifnot(

    nobs(fit) == N_ECG,

    fit$rank == expected_p[[m]],

    length(coef(fit)) == expected_p[[m]],

    all(is.finite(coef(fit))),

    identical(
      as.numeric(model.response(model.frame(fit))),
      as.numeric(dat$y)
    ),

    identical(
      rownames(model.frame(fit)),
      rownames(model.frame(fits$A0))
    )
  )

  cat(m, ": MODEL PASS\n")
}

# ------------------------------------------------------------
# 6. HC3 covariance estimator
# ------------------------------------------------------------

vcov_hc3 <- function(fit) {

  X <- model.matrix(fit)

  e <- residuals(fit)

  h <- hatvalues(fit)

  stopifnot(

    fit$rank == ncol(X),

    all(is.finite(e)),

    all(h < 1 - 1e-10)
  )

  bread <- solve(crossprod(X))

  scores <- X * (e / (1 - h))

  V <- bread %*%
    crossprod(scores) %*%
    bread

  V <- (V + t(V)) / 2

  dimnames(V) <- list(
    colnames(X),
    colnames(X)
  )

  stopifnot(
    all(is.finite(V)),
    all(diag(V) > 0)
  )

  V
}

covariances <- lapply(
  fits,
  vcov_hc3
)

cat("\nHC3 COVARIANCE: PASS\n")

# ------------------------------------------------------------
# 7. Linear contrast functions
# ------------------------------------------------------------

unit_contrast <- function(fit, term) {

  terms <- names(coef(fit))

  stopifnot(term %in% terms)

  L <- setNames(
    numeric(length(terms)),
    terms
  )

  L[term] <- 1

  L
}

estimate_contrast <- function(fit, V, L) {

  beta <- coef(fit)

  stopifnot(
    identical(names(L), names(beta))
  )

  estimate <- sum(L * beta)

  variance <- as.numeric(
    crossprod(L, V %*% L)
  )

  stopifnot(
    is.finite(variance),
    variance > 0
  )

  se <- sqrt(variance)

  df <- df.residual(fit)

  critical <- qt(0.975, df)

  statistic <- estimate / se

  tibble(

    n = nobs(fit),

    estimate = estimate,

    robust_se = se,

    ci_lower =
      estimate - critical * se,

    ci_upper =
      estimate + critical * se,

    t_statistic = statistic,

    inference_df = df,

    p_value = 2 * pt(
      abs(statistic),
      df,
      lower.tail = FALSE
    ),

    variance_estimator = "HC3"
  )
}

# ------------------------------------------------------------
# 8. Complete coefficient tables
# ------------------------------------------------------------

coefficient_results <- bind_rows(

  lapply(

    names(fits),

    function(m) {

      fit <- fits[[m]]

      V <- covariances[[m]]

      bind_rows(

        lapply(

          names(coef(fit)),

          function(term) {

            L <- unit_contrast(fit, term)

            estimate_contrast(fit, V, L) |>
              mutate(

                model = m,

                model_label =
                  unname(model_labels[m]),

                term = term,

                .before = 1
              )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 9. Genetic and molecular effect estimates
# ------------------------------------------------------------

effect_list <- list()

for (m in names(fits)) {

  fit <- fits[[m]]

  V <- covariances[[m]]

  terms <- names(coef(fit))

  # Genetic contrasts.

  if (
    all(c("genotypeAC", "genotypeCC") %in% terms)
  ) {

    L_AC <- unit_contrast(
      fit, "genotypeAC"
    )

    L_CC <- unit_contrast(
      fit, "genotypeCC"
    )

    genetic_contrasts <- list(

      "AC vs AA" = L_AC,

      "CC vs AA" = L_CC,

      "AC vs CC" = L_AC - L_CC
    )

    for (cn in names(genetic_contrasts)) {

      effect_list[[
        paste(m, cn, sep = "_")
      ]] <- estimate_contrast(

        fit,

        V,

        genetic_contrasts[[cn]]

      ) |>

        mutate(

          model = m,

          effect_class = "Genetic",

          effect = cn,

          unit = "ms per genotype contrast",

          test_family = paste(
            m, "genetic contrasts"
          ),

          .before = 1
        )
    }
  }

  # Molecular effects.

  molecular_terms <- intersect(
    c("a", "b", "balance"),
    terms
  )

  for (term in molecular_terms) {

    label <- switch(

      term,

      a = "hERG1a",

      b = "hERG1b",

      balance = "Relative isoform balance"
    )

    effect_unit <- if (
      term == "balance"
    ) {

      "ms per doubling of relative hERG1b/hERG1a ratio"

    } else {

      "ms per doubling of relative isoform expression"
    }

    family <- if (
      m %in% c("A2a", "A2b", "A2c")
    ) {

      "A2 single-molecule models"

    } else {

      paste(m, "molecular effects")
    }

    effect_list[[
      paste(m, term, sep = "_")
    ]] <- estimate_contrast(

      fit,

      V,

      unit_contrast(fit, term)

    ) |>

      mutate(

        model = m,

        effect_class = "Molecular",

        effect = label,

        unit = effect_unit,

        test_family = family,

        .before = 1
      )
  }
}

adjust_fdr <- function(d) {

  d |>

    group_by(test_family) |>

    mutate(

      p_fdr = p.adjust(
        p_value,
        method = "BH"
      ),

      n_tests_in_family = n()
    ) |>

    ungroup()
}

effect_results <- bind_rows(
  effect_list
) |>
  adjust_fdr()

# ------------------------------------------------------------
# 10. Model fit and diagnostics
# ------------------------------------------------------------

model_results <- bind_rows(

  lapply(

    names(fits),

    function(m) {

      fit <- fits[[m]]

      N <- nobs(fit)

      P <- fit$rank

      r <- residuals(fit)

      h <- hatvalues(fit)

      cook <- cooks.distance(fit)

      studentized <- rstudent(fit)

      r2 <- summary(fit)$r.squared

      # AIC parameter count includes residual variance.

      K <- attr(logLik(fit), "df")

      aic <- AIC(fit)

      stopifnot(N > K + 1)

      aicc <- aic +
        (2 * K * (K + 1)) /
        (N - K - 1)

      tibble(

        model = m,

        model_label =
          unname(model_labels[m]),

        formula = paste(
          deparse(formula(fit)),
          collapse = " "
        ),

        model_role = if (
          m %in% c("A0H", "A1H", "A3H")
        ) {
          "Auxiliary reference"
        } else {
          "Core model"
        },

        n = N,

        n_parameters = P,

        n_aic_parameters = K,

        residual_df = df.residual(fit),

        r_squared = r2,

        adjusted_r_squared =
          summary(fit)$adj.r.squared,

        incremental_r2_vs_A0 =
          r2 - summary(fits$A0)$r.squared,

        residual_sd = sigma(fit),

        rmse = sqrt(mean(r^2)),

        mae = mean(abs(r)),

        AIC = aic,

        AICc = aicc,

        BIC = BIC(fit),

        shapiro_p =
          shapiro.test(r)$p.value,

        maximum_cooks_distance =
          max(cook),

        cooks_reference =
          4 / N,

        n_cooks_flagged =
          sum(cook > 4 / N),

        maximum_leverage =
          max(h),

        leverage_reference =
          2 * P / N,

        n_high_leverage =
          sum(h > 2 * P / N),

        n_abs_studentized_above_3 =
          sum(abs(studentized) > 3),

        maximum_absolute_studentized =
          max(abs(studentized))
      )
    }
  )
) |>

  mutate(

    delta_AIC =
      AIC - min(AIC),

    delta_AICc =
      AICc - min(AICc),

    delta_BIC =
      BIC - min(BIC)
  )

# ------------------------------------------------------------
# 11. Prespecified nested model comparisons
# ------------------------------------------------------------

comparison_spec <- tribble(

  ~reduced_model, ~full_model,
  ~tested_block, ~test_family,

  "A0", "A1",
  "Genotype", "Baseline contributions",

  "A0", "A2a",
  "hERG1a", "Single-molecule contributions",

  "A0", "A2b",
  "hERG1b", "Single-molecule contributions",

  "A0", "A2c",
  "Relative isoform balance",
  "Single-molecule contributions",

  "A0", "A3",
  "Joint molecular block", "Baseline contributions",

  "A1", "A4",
  "Molecular block conditional on genotype",
  "Primary conditional contributions",

  "A3", "A4",
  "Genotype conditional on molecular block",
  "Primary conditional contributions",

  "A0", "A4",
  "Combined genetic-molecular block",
  "Combined contribution",

  "A4", "A5",
  "Heart rate conditional on integrated model",
  "Heart rate contribution",

  "A0H", "A1H",
  "Genotype conditional on heart rate",
  "HR-adjusted baseline contributions",

  "A0H", "A3H",
  "Molecular block conditional on heart rate",
  "HR-adjusted baseline contributions",

  "A1H", "A5",
  "Molecular block conditional on genotype and HR",
  "HR-adjusted conditional contributions",

  "A3H", "A5",
  "Genotype conditional on molecular block and HR",
  "HR-adjusted conditional contributions",

  "A0H", "A5",
  "Combined genetic-molecular block conditional on HR",
  "HR-adjusted combined contribution"
)

# ------------------------------------------------------------
# 12. HC3 robust joint Wald F-tests
# ------------------------------------------------------------

nested_test <- function(reduced_name, full_name) {

  reduced <- fits[[reduced_name]]

  full <- fits[[full_name]]

  V <- covariances[[full_name]]

  Xr <- model.matrix(reduced)

  Xf <- model.matrix(full)

  stopifnot(

    nobs(reduced) == nobs(full),

    all(colnames(Xr) %in% colnames(Xf)),

    isTRUE(
      all.equal(
        as.numeric(Xr),
        as.numeric(
          Xf[, colnames(Xr), drop = FALSE]
        ),
        tolerance = 1e-10
      )
    )
  )

  added_terms <- setdiff(
    colnames(Xf),
    colnames(Xr)
  )

  q <- length(added_terms)

  stopifnot(

    q > 0,

    q == full$rank - reduced$rank
  )

  beta <- coef(full)[added_terms]

  V_block <- V[
    added_terms,
    added_terms,
    drop = FALSE
  ]

  # Robust Wald statistic.

  W <- as.numeric(
    crossprod(
      beta,
      solve(V_block, beta)
    )
  )

  stopifnot(
    is.finite(W),
    W >= -1e-10
  )

  F_stat <- max(W, 0) / q

  df2 <- df.residual(full)

  p <- pf(
    F_stat,
    df1 = q,
    df2 = df2,
    lower.tail = FALSE
  )

  rss_reduced <- deviance(reduced)

  rss_full <- deviance(full)

  r2_reduced <- summary(reduced)$r.squared

  r2_full <- summary(full)$r.squared

  stopifnot(
    rss_reduced > 0,
    rss_full <= rss_reduced + 1e-8
  )

  delta_r2 <- r2_full - r2_reduced

  partial_r2 <-
    (rss_reduced - rss_full) / rss_reduced

  tibble(

    n = nobs(full),

    added_terms = paste(
      added_terms,
      collapse = "; "
    ),

    numerator_df = q,

    denominator_df = df2,

    wald_F = F_stat,

    p_value = p,

    reduced_r_squared = r2_reduced,

    full_r_squared = r2_full,

    incremental_r_squared = delta_r2,

    partial_r_squared = partial_r2,

    AIC_change =
      AIC(full) - AIC(reduced),

    BIC_change =
      BIC(full) - BIC(reduced),

    variance_estimator = "HC3"
  )
}

block_results <- bind_rows(

  lapply(

    seq_len(nrow(comparison_spec)),

    function(i) {

      spec <- comparison_spec[i, ]

      bind_cols(

        spec,

        nested_test(

          spec$reduced_model,

          spec$full_model
        )
      )
    }
  )
) |>
  adjust_fdr()

cat("\nROBUST NESTED MODEL TESTS: PASS\n")

# ------------------------------------------------------------
# 13. Validate against WP3.7 results
# ------------------------------------------------------------

previous_diagnostics_file <- file.path(

  previous_dir,

  "molecular_clinical_diagnostics.csv"
)

previous_effects_file <- file.path(

  previous_dir,

  "molecular_clinical_regression_effects.csv"
)

stopifnot(

  file.exists(previous_diagnostics_file),

  file.exists(previous_effects_file)
)

previous_diagnostics <- as_tibble(
  read.csv(previous_diagnostics_file)
)

previous_effects <- as_tibble(
  read.csv(previous_effects_file)
)

validation_spec <- tribble(

  ~model, ~molecule, ~term,

  "A2a", "hERG1a", "a",

  "A2b", "hERG1b", "b",

  "A2c", "Relative isoform balance", "balance"
)

validation_results <- bind_rows(

  lapply(

    seq_len(nrow(validation_spec)),

    function(i) {

      m <- validation_spec$model[i]

      mol <- validation_spec$molecule[i]

      term <- validation_spec$term[i]

      old_effect <- previous_effects |>
        filter(

          phenotype == "Recorded QTc",

          model == "E1",

          scope == "Overall",

          molecular_variable == mol
        )

      old_diagnostic <- previous_diagnostics |>
        filter(

          phenotype == "Recorded QTc",

          model == "E1",

          molecular_variable == mol
        )

      stopifnot(

        nrow(old_effect) == 1L,

        nrow(old_diagnostic) == 1L,

        old_effect$n == N_ECG
      )

      new <- estimate_contrast(

        fits[[m]],

        covariances[[m]],

        unit_contrast(fits[[m]], term)
      )

      new_r2 <- summary(fits[[m]])$r.squared

      errors <- c(

        beta = abs(
          new$estimate -
            old_effect$estimate
        ),

        robust_se = abs(
          new$robust_se -
            old_effect$robust_se
        ),

        p_value = abs(
          new$p_value -
            old_effect$p_value
        ),

        r_squared = abs(
          new_r2 -
            old_diagnostic$r_squared
        ),

        reference_r2 = abs(
          summary(fits$A0)$r.squared -
            old_diagnostic$reduced_model_r_squared
        )
      )

      stopifnot(
        all(errors < 1e-8)
      )

      tibble(

        model = m,

        molecular_variable = mol,

        previous_beta =
          old_effect$estimate,

        current_beta =
          new$estimate,

        previous_robust_se =
          old_effect$robust_se,

        current_robust_se =
          new$robust_se,

        previous_r_squared =
          old_diagnostic$r_squared,

        current_r_squared =
          new_r2,

        maximum_absolute_error =
          max(errors),

        validation = "PASS"
      )
    }
  )
)

cat("\nWP3.7 NUMERICAL CONSISTENCY: PASS\n")

# ------------------------------------------------------------
# 14. Internal validation
# ------------------------------------------------------------

stopifnot(

  length(fits) == 11L,

  nrow(model_results) == 11L,

  nrow(coefficient_results) == 67L,

  nrow(effect_results) == 23L,

  nrow(block_results) == 14L,

  nrow(validation_results) == 3L,

  all(model_results$n == N_ECG),

  all(coefficient_results$n == N_ECG),

  all(effect_results$n == N_ECG),

  all(block_results$n == N_ECG),

  all(
    block_results$incremental_r_squared >= -1e-10
  ),

  all(
    block_results$partial_r_squared >= -1e-10 &
      block_results$partial_r_squared <= 1 + 1e-10
  ),

  all(
    abs(
      block_results$partial_r_squared -
        block_results$incremental_r_squared /
        (1 - block_results$reduced_r_squared)
    ) < 1e-8
  )
)

for (d in list(
  coefficient_results,
  effect_results
)) {

  stopifnot(

    all(d$ci_lower <= d$estimate),

    all(d$ci_upper >= d$estimate),

    all(is.finite(d$p_value)),

    all(d$p_value >= 0 & d$p_value <= 1)
  )
}

# Validate genetic contrast identities.

genetic_validation <- effect_results |>

  filter(effect_class == "Genetic") |>

  select(model, effect, estimate) |>

  pivot_wider(
    names_from = effect,
    values_from = estimate
  )

stopifnot(

  nrow(genetic_validation) == 4L,

  all(

    abs(

      genetic_validation[["AC vs AA"]] -

        genetic_validation[["CC vs AA"]] -

        genetic_validation[["AC vs CC"]]

    ) < 1e-8
  )
)

# Verify equivalence between single-coefficient
# Wald F-tests and squared robust t-statistics.

single_blocks <- block_results |>
  filter(numerator_df == 1L)

for (i in seq_len(nrow(single_blocks))) {

  m <- single_blocks$full_model[i]

  term <- single_blocks$added_terms[i]

  ref <- coefficient_results |>
    filter(

      model == m,

      .data$term == .env$term
    )

  stopifnot(

    nrow(ref) == 1L,

    abs(
      single_blocks$wald_F[i] -
        ref$t_statistic^2
    ) < 1e-8
  )
}

stopifnot(

  identical(

    as_tibble(readRDS(input_file)),

    source_data
  )
)

cat("\nGENETIC CONTRAST VALIDATION: PASS\n")
cat("WALD TEST VALIDATION: PASS\n")
cat("ORIGINAL DATA INTEGRITY: PASS\n")
cat("NUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 15. Key hypothesis summaries
# ------------------------------------------------------------

primary_blocks <- block_results |>

  filter(
    test_family ==
      "Primary conditional contributions"
  )

integrated_effects <- effect_results |>

  filter(
    model %in% c("A4", "A5")
  )

stopifnot(

  nrow(primary_blocks) == 2L,

  nrow(integrated_effects) == 10L
)

# ------------------------------------------------------------
# 16. Export aggregate statistical results
# ------------------------------------------------------------

output_tables <- list(

  integrated_regression_availability =
    availability,

  integrated_regression_model_comparison =
    model_results,

  integrated_regression_coefficients =
    coefficient_results,

  integrated_regression_effects =
    effect_results,

  integrated_regression_block_tests =
    block_results,

  integrated_regression_primary_summary =
    primary_blocks,

  integrated_regression_integrated_effects =
    integrated_effects,

  integrated_regression_validation =
    validation_results
)

paths <- character()

for (nm in names(output_tables)) {

  path <- file.path(

    output_dir,

    paste0(nm, ".csv")
  )

  write.csv(

    output_tables[[nm]],

    path,

    row.names = FALSE,

    na = ""
  )

  Sys.chmod(
    path,
    mode = "0600"
  )

  paths <- c(paths, path)
}

stopifnot(

  all(file.exists(paths)),

  all(file.info(paths)$size > 0)
)

# ------------------------------------------------------------
# 17. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP4.1: INTEGRATED REGRESSION MODELS\n")
cat("========================================\n")

cat("\nMODEL COMPARISON\n")

print(

  model_results |>

    select(

      model,

      n,

      n_parameters,

      r_squared,

      adjusted_r_squared,

      rmse,

      mae,

      AIC,

      AICc,

      BIC,

      delta_AICc
    ),

  n = Inf,
  width = Inf
)

cat("\nPRIMARY CONDITIONAL CONTRIBUTIONS\n")

print(

  primary_blocks |>

    select(

      reduced_model,

      full_model,

      tested_block,

      n,

      numerator_df,

      denominator_df,

      wald_F,

      p_value,

      p_fdr,

      incremental_r_squared,

      partial_r_squared
    ),

  n = Inf,
  width = Inf
)

cat("\nINTEGRATED GENETIC-MOLECULAR EFFECTS\n")

print(

  integrated_effects |>

    select(

      model,

      effect_class,

      effect,

      estimate,

      robust_se,

      ci_lower,

      ci_upper,

      p_value,

      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nALL NESTED MODEL COMPARISONS\n")

print(

  block_results |>

    select(

      reduced_model,

      full_model,

      tested_block,

      wald_F,

      p_value,

      p_fdr,

      incremental_r_squared,

      partial_r_squared
    ),

  n = Inf,
  width = Inf
)

cat("\nMODEL DIAGNOSTICS\n")

print(

  model_results |>

    select(

      model,

      shapiro_p,

      maximum_cooks_distance,

      n_cooks_flagged,

      maximum_leverage,

      n_high_leverage
    ),

  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

notes <- c(

  "Independent full cohort: n = 130.",

  "All models used the same 102 ECG-available observations.",

  "No missing ECG values were imputed.",

  "No observations were removed on diagnostic grounds.",

  "Recorded QTc is the provisional primary outcome.",

  "Genotype was modeled as a three-level categorical variable.",

  "AA was the reference genotype.",

  "The Control-CC cell contains only two ECG-available individuals.",

  "Genotyping QC and HWE limitations remain unresolved.",

  "Molecular expression was log2 transformed.",

  "Relative isoform balance was modeled separately.",

  "A4 is the main integrated additive model.",

  "A5 is the heart-rate-conditional sensitivity model.",

  "HC3 robust covariance was used for regression inference.",

  "Confidence intervals are nominal 95% intervals.",

  "BH correction was applied within defined hypothesis families.",

  "Complete coefficient-table p-values are nominal.",

  "A1-to-A4 and A3-to-A4 are the primary conditional block tests.",

  "Single-effect and joint-block tests are related, not independent evidence.",

  "AIC, AICc and BIC use the Gaussian OLS likelihood.",

  "R-squared, RMSE and MAE describe in-sample fit.",

  "No automatic variable or model selection was performed.",

  "No causal or mediation analysis was performed.",

  "No individual-level data were exported."
)

cat(
  paste0(
    "- ",
    notes,
    collapse = "\n"
  )
)

cat("\n\nEXPORTED FILES\n")

cat(
  paste(paths, collapse = "\n")
)

cat("\n\nINTEGRATED REGRESSION MODELS: PASS\n")

# ============================================================
# End of script
# ============================================================
