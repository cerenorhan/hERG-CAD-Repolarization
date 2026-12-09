
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.5: Genotype-expression associations
# Independent cohort: n = 130
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration and data validation
# ------------------------------------------------------------

input_file <- "data/processed/herg_cad_clean.rds"

output_dir <- "results/statistics/genotype_expression"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

source_data <- as_tibble(readRDS(input_file))

required_variables <- c(
  "record_id",
  "group",
  "age_years",
  "sex",
  "k897t_genotype",
  "herg1a_expression",
  "herg1b_expression"
)

stopifnot(
  all(required_variables %in% names(source_data)),
  nrow(source_data) == 130L,
  anyDuplicated(source_data$record_id) == 0L
)

dat <- source_data |>
  mutate(
    group = factor(
      group,
      levels = c("Control", "CAD")
    ),

    genotype = factor(
      k897t_genotype,
      levels = c("AA", "AC", "CC")
    ),

    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),

    age_centered =
      age_years - mean(age_years),

    herg1a_log2 =
      log2(herg1a_expression),

    herg1b_log2 =
      log2(herg1b_expression),

    isoform_balance =
      herg1b_log2 - herg1a_log2
  )

stopifnot(
  !anyNA(dat$group),
  !anyNA(dat$genotype),
  !anyNA(dat$sex),

  all(is.finite(dat$age_centered)),

  all(dat$herg1a_expression > 0),
  all(dat$herg1b_expression > 0),

  all(is.finite(dat$herg1a_log2)),
  all(is.finite(dat$herg1b_log2)),
  all(is.finite(dat$isoform_balance)),

  sum(dat$group == "CAD") == 58L,
  sum(dat$group == "Control") == 72L
)

genotype_counts <- table(
  dat$group,
  dat$genotype
)

stopifnot(
  all(
    genotype_counts ==
      matrix(
        c(48, 16, 8, 10, 38, 10),
        nrow = 2,
        byrow = TRUE
      )
  )
)

cat("\nDATA VALIDATION: PASS\n")
print(genotype_counts)

outcome_spec <- tibble(
  outcome = c(
    "hERG1a",
    "hERG1b",
    "Relative isoform balance"
  ),

  variable = c(
    "herg1a_log2",
    "herg1b_log2",
    "isoform_balance"
  )
)

GENOTYPES <- c("AA", "AC", "CC")
GROUPS <- c("Control", "CAD")

# ------------------------------------------------------------
# 2. HC3 robust covariance matrix
# ------------------------------------------------------------

vcov_hc3 <- function(fit) {

  X <- model.matrix(fit)

  residual_vector <- residuals(fit)

  leverage <- hatvalues(fit)

  stopifnot(
    inherits(fit, "lm"),
    fit$rank == ncol(X),
    nrow(X) == 130L,
    all(is.finite(residual_vector)),
    all(leverage < 1)
  )

  bread <- solve(crossprod(X))

  adjusted_residuals <-
    residual_vector / (1 - leverage)

  scores <- X * adjusted_residuals

  covariance <-
    bread %*%
    crossprod(scores) %*%
    bread

  covariance <-
    (covariance + t(covariance)) / 2

  dimnames(covariance) <- list(
    colnames(X),
    colnames(X)
  )

  stopifnot(
    all(is.finite(covariance)),
    all(diag(covariance) > 0)
  )

  covariance
}

# ------------------------------------------------------------
# 3. HC3 linear contrast estimation
# ------------------------------------------------------------

estimate_contrast <- function(
  fit,
  covariance,
  contrast_vector
) {

  L <- as.numeric(contrast_vector)

  beta <- coef(fit)

  stopifnot(
    length(L) == length(beta),
    all(is.finite(L))
  )

  estimate <- sum(L * beta)

  variance <- as.numeric(
    crossprod(
      L,
      covariance %*% L
    )
  )

  stopifnot(
    is.finite(variance),
    variance > 0
  )

  se <- sqrt(variance)

  degrees_freedom <- df.residual(fit)

  critical <- qt(
    0.975,
    df = degrees_freedom
  )

  lower <- estimate - critical * se
  upper <- estimate + critical * se

  t_statistic <- estimate / se

  p_value <- 2 * pt(
    abs(t_statistic),
    df = degrees_freedom,
    lower.tail = FALSE
  )

  tibble(
    n = nobs(fit),

    beta_log2 = estimate,
    robust_se = se,

    ci_lower = lower,
    ci_upper = upper,

    ratio = 2^estimate,
    ratio_ci_lower = 2^lower,
    ratio_ci_upper = 2^upper,

    relative_difference_percent =
      100 * (2^estimate - 1),

    t_statistic = t_statistic,
    inference_df = degrees_freedom,

    p_value = p_value,
    variance_estimator = "HC3"
  )
}

# ------------------------------------------------------------
# 4. Joint robust Wald F-test
# ------------------------------------------------------------

joint_wald_test <- function(
  fit,
  covariance,
  L
) {

  L <- as.matrix(L)

  beta <- coef(fit)

  stopifnot(
    ncol(L) == length(beta),
    qr(L)$rank == nrow(L)
  )

  difference <- L %*% beta

  contrast_covariance <-
    L %*% covariance %*% t(L)

  df1 <- nrow(L)

  df2 <- df.residual(fit)

  wald_statistic <- as.numeric(
    crossprod(
      difference,

      solve(
        contrast_covariance,
        difference
      )
    )
  )

  f_statistic <- wald_statistic / df1

  tibble(
    n = nobs(fit),

    f_statistic = f_statistic,

    df1 = df1,
    df2 = df2,

    p_value = pf(
      f_statistic,
      df1,
      df2,
      lower.tail = FALSE
    ),

    test = "HC3 robust joint Wald F-test"
  )
}

# ------------------------------------------------------------
# 5. Standardized model matrix
# ------------------------------------------------------------

# Predictions are standardized to the pooled
# age and sex distribution of all 130 individuals.
#
# For group-specific predictions, CAD status is
# set to the relevant group for the reference data.

reference_vector <- function(
  fit,
  genotype_value,
  group_value = NULL
) {

  new_data <- dat

  new_data$genotype <- factor(
    rep(genotype_value, nrow(new_data)),
    levels = GENOTYPES
  )

  if (!is.null(group_value)) {

    new_data$group <- factor(
      rep(group_value, nrow(new_data)),
      levels = GROUPS
    )
  }

  X <- model.matrix(

    delete.response(terms(fit)),

    data = new_data,

    contrasts.arg = fit$contrasts,

    xlev = fit$xlevels
  )

  X <- X[
    ,
    names(coef(fit)),
    drop = FALSE
  ]

  stopifnot(
    nrow(X) == 130L,
    all(is.finite(X))
  )

  colMeans(X)
}

# ------------------------------------------------------------
# 6. Genotype contrast definitions
# ------------------------------------------------------------

contrast_spec <- tibble(

  numerator = c(
    "AC", "CC", "AC"
  ),

  denominator = c(
    "AA", "AA", "CC"
  ),

  contrast = c(
    "AC vs AA",
    "CC vs AA",
    "AC vs CC"
  )
)

# ------------------------------------------------------------
# 7. Descriptive statistics
# ------------------------------------------------------------

descriptive_results <- bind_rows(

  lapply(
    seq_len(nrow(outcome_spec)),

    function(i) {

      outcome_name <- outcome_spec$outcome[i]

      variable_name <- outcome_spec$variable[i]

      dat |>
        mutate(
          value = .data[[variable_name]]
        ) |>

        group_by(group, genotype) |>

        summarise(
          n = n(),

          mean_log2 = mean(value),

          sd_log2 = sd(value),

          median_log2 = median(value),

          q1_log2 = quantile(
            value, 0.25, names = FALSE
          ),

          q3_log2 = quantile(
            value, 0.75, names = FALSE
          ),

          iqr_log2 = IQR(value),

          mad_log2 = mad(
            value,
            constant = 1
          ),

          geometric_mean =
            2^mean(value),

          minimum_log2 = min(value),

          maximum_log2 = max(value),

          .groups = "drop"
        ) |>

        mutate(
          outcome = outcome_name,
          .before = 1
        )
    }
  )
)

stopifnot(
  nrow(descriptive_results) == 18L
)

cat("\nDESCRIPTIVE STATISTICS: PASS\n")

# ------------------------------------------------------------
# 8. Model diagnostics
# ------------------------------------------------------------

model_diagnostics <- function(fit) {

  N <- nobs(fit)
  P <- length(coef(fit))

  cook <- cooks.distance(fit)

  leverage <- hatvalues(fit)

  studentized <- rstudent(fit)

  tibble(
    n = N,

    n_parameters = P,

    residual_df = df.residual(fit),

    r_squared = summary(fit)$r.squared,

    adjusted_r_squared =
      summary(fit)$adj.r.squared,

    residual_sd = sigma(fit),

    residual_shapiro_p =
      shapiro.test(residuals(fit))$p.value,

    maximum_cooks_distance = max(cook),

    cooks_reference = 4 / N,

    n_cooks_flagged =
      sum(cook > 4 / N),

    maximum_leverage = max(leverage),

    leverage_reference = 2 * P / N,

    n_high_leverage =
      sum(leverage > 2 * P / N),

    n_abs_studentized_above_3 =
      sum(abs(studentized) > 3),

    maximum_absolute_studentized =
      max(abs(studentized)),

    model_rank = fit$rank
  )
}

# ------------------------------------------------------------
# 9. Fit regression models
# ------------------------------------------------------------

coefficient_list <- list()
omnibus_list <- list()
contrast_list <- list()
interaction_list <- list()
marginal_mean_list <- list()
diagnostic_list <- list()

for (i in seq_len(nrow(outcome_spec))) {

  outcome_name <- outcome_spec$outcome[i]

  variable_name <- outcome_spec$variable[i]

  model_data <- dat

  model_data$response <-
    model_data[[variable_name]]

  models <- list(

    M0 = lm(
      response ~ genotype,
      data = model_data,
      na.action = na.fail
    ),

    M1 = lm(
      response ~ genotype +
        group + age_centered + sex,
      data = model_data,
      na.action = na.fail
    ),

    M2 = lm(
      response ~ genotype * group +
        age_centered + sex,
      data = model_data,
      na.action = na.fail
    )
  )

  for (model_name in names(models)) {

    fit <- models[[model_name]]

    stopifnot(
      nobs(fit) == 130L,
      !anyNA(coef(fit))
    )

    covariance <- vcov_hc3(fit)

    index <- paste(
      outcome_name,
      model_name,
      sep = "_"
    )

    # --------------------------------------------------------
    # 9a. Complete regression coefficient table
    # --------------------------------------------------------

    beta <- coef(fit)

    se <- sqrt(diag(covariance))

    degrees_freedom <- df.residual(fit)

    critical <- qt(
      0.975,
      df = degrees_freedom
    )

    coefficient_list[[index]] <- tibble(

      outcome = outcome_name,
      model = model_name,

      n = nobs(fit),

      term = names(beta),

      beta_log2 = unname(beta),

      robust_se = unname(se),

      ci_lower =
        unname(beta - critical * se),

      ci_upper =
        unname(beta + critical * se),

      ratio = unname(2^beta),

      ratio_ci_lower =
        unname(2^(beta - critical * se)),

      ratio_ci_upper =
        unname(2^(beta + critical * se)),

      p_value = unname(
        2 * pt(
          abs(beta / se),

          df = degrees_freedom,

          lower.tail = FALSE
        )
      ),

      variance_estimator = "HC3"
    )

    diagnostic_list[[index]] <-
      model_diagnostics(fit) |>

      mutate(
        outcome = outcome_name,
        model = model_name,
        .before = 1
      )

    # --------------------------------------------------------
    # 9b. Overall genotype association: M0 and M1
    # --------------------------------------------------------

    if (model_name %in% c("M0", "M1")) {

      ref_AA <- reference_vector(
        fit, "AA"
      )

      ref_AC <- reference_vector(
        fit, "AC"
      )

      ref_CC <- reference_vector(
        fit, "CC"
      )

      L <- rbind(
        ref_AC - ref_AA,
        ref_CC - ref_AA
      )

      omnibus_list[[index]] <-
        joint_wald_test(
          fit, covariance, L
        ) |>

        mutate(
          outcome = outcome_name,
          model = model_name,

          hypothesis =
            "Overall genotype association",

          scope = "Overall",

          test_family = paste0(
            model_name,
            " genotype"
          ),

          .before = 1
        )

      for (
        j in seq_len(nrow(contrast_spec))
      ) {

        numerator <- reference_vector(
          fit,
          contrast_spec$numerator[j]
        )

        denominator <- reference_vector(
          fit,
          contrast_spec$denominator[j]
        )

        key <- paste(
          index,
          contrast_spec$contrast[j],
          sep = "_"
        )

        contrast_list[[key]] <-
          estimate_contrast(
            fit,
            covariance,
            numerator - denominator
          ) |>

          mutate(

            outcome = outcome_name,

            model = model_name,

            scope = "Overall",

            contrast =
              contrast_spec$contrast[j],

            test_family = paste0(
              model_name,
              " genotype contrasts"
            ),

            .before = 1
          )
      }
    }

    # --------------------------------------------------------
    # 9c. Interaction model: M2
    # --------------------------------------------------------

    if (model_name == "M2") {

      control_AA <- reference_vector(
        fit, "AA", "Control"
      )

      control_AC <- reference_vector(
        fit, "AC", "Control"
      )

      control_CC <- reference_vector(
        fit, "CC", "Control"
      )

      cad_AA <- reference_vector(
        fit, "AA", "CAD"
      )

      cad_AC <- reference_vector(
        fit, "AC", "CAD"
      )

      cad_CC <- reference_vector(
        fit, "CC", "CAD"
      )

      L_interaction <- rbind(

        (cad_AC - cad_AA) -
          (control_AC - control_AA),

        (cad_CC - cad_AA) -
          (control_CC - control_AA)
      )

      omnibus_list[[
        paste0(index, "_interaction")
      ]] <-

        joint_wald_test(
          fit,
          covariance,
          L_interaction
        ) |>

        mutate(

          outcome = outcome_name,

          model = "M2",

          hypothesis =
            "Genotype x CAD interaction",

          scope = "Overall",

          test_family =
            "Genotype x CAD interaction",

          .before = 1
        )

      # ------------------------------------------------------
      # 9d. Group-specific genotype contrasts
      # All estimates use the full n = 130 model.
      # ------------------------------------------------------

      for (group_value in GROUPS) {

        rAA <- reference_vector(
          fit, "AA", group_value
        )

        rAC <- reference_vector(
          fit, "AC", group_value
        )

        rCC <- reference_vector(
          fit, "CC", group_value
        )

        L_group <- rbind(
          rAC - rAA,
          rCC - rAA
        )

        omnibus_list[[
          paste(index, group_value, sep = "_")
        ]] <-

          joint_wald_test(
            fit,
            covariance,
            L_group
          ) |>

          mutate(

            outcome = outcome_name,

            model = "M2",

            hypothesis =
              "Group-specific genotype association",

            scope = group_value,

            test_family =
              "M2 group-specific genotype",

            .before = 1
          )

        for (
          j in seq_len(nrow(contrast_spec))
        ) {

          numerator <- reference_vector(

            fit,

            contrast_spec$numerator[j],

            group_value
          )

          denominator <- reference_vector(

            fit,

            contrast_spec$denominator[j],

            group_value
          )

          key <- paste(
            index,
            group_value,
            contrast_spec$contrast[j],
            sep = "_"
          )

          contrast_list[[key]] <-

            estimate_contrast(
              fit,
              covariance,
              numerator - denominator
            ) |>

            mutate(

              outcome = outcome_name,

              model = "M2",

              scope = group_value,

              contrast =
                contrast_spec$contrast[j],

              test_family =
                "M2 group-specific genotype contrasts",

              .before = 1
            )
        }
      }

      # ------------------------------------------------------
      # 9e. Direct interaction contrasts
      # Ratio of CAD and Control genotype effects
      # ------------------------------------------------------

      for (
        j in seq_len(nrow(contrast_spec))
      ) {

        numerator_cad <- reference_vector(
          fit,
          contrast_spec$numerator[j],
          "CAD"
        )

        denominator_cad <- reference_vector(
          fit,
          contrast_spec$denominator[j],
          "CAD"
        )

        numerator_control <- reference_vector(
          fit,
          contrast_spec$numerator[j],
          "Control"
        )

        denominator_control <- reference_vector(
          fit,
          contrast_spec$denominator[j],
          "Control"
        )

        L <-

          (numerator_cad - denominator_cad) -

          (numerator_control -
             denominator_control)

        key <- paste(
          outcome_name,
          contrast_spec$contrast[j],
          sep = "_"
        )

        interaction_list[[key]] <-

          estimate_contrast(
            fit, covariance, L
          ) |>

          mutate(

            outcome = outcome_name,

            model = "M2",

            contrast =
              contrast_spec$contrast[j],

            effect_measure =
              "Ratio of genotype GMRs: CAD / Control",

            .before = 1
          )
      }

      # ------------------------------------------------------
      # 9f. Standardized geometric mean estimates
      # ------------------------------------------------------

      for (group_value in GROUPS) {

        for (genotype_value in GENOTYPES) {

          L <- reference_vector(
            fit,
            genotype_value,
            group_value
          )

          estimate <- estimate_contrast(
            fit,
            covariance,
            L
          )

          cell_n <- sum(
            dat$group == group_value &
              dat$genotype == genotype_value
          )

          key <- paste(
            outcome_name,
            group_value,
            genotype_value,
            sep = "_"
          )

          marginal_mean_list[[key]] <- tibble(

            outcome = outcome_name,

            group = group_value,

            genotype = genotype_value,

            model = "M2",

            model_n = 130L,

            reference_n = 130L,

            observed_cell_n = cell_n,

            adjusted_log2_mean =
              estimate$beta_log2,

            robust_se =
              estimate$robust_se,

            log2_ci_lower =
              estimate$ci_lower,

            log2_ci_upper =
              estimate$ci_upper,

            adjusted_geometric_mean =
              estimate$ratio,

            ci_lower =
              estimate$ratio_ci_lower,

            ci_upper =
              estimate$ratio_ci_upper
          )
        }
      }
    }

    cat(
      outcome_name,
      model_name,
      ": MODEL PASS\n"
    )
  }
}

# ------------------------------------------------------------
# 10. Assemble results
# ------------------------------------------------------------

coefficient_results <- bind_rows(
  coefficient_list
)

omnibus_results <- bind_rows(
  omnibus_list
)

contrast_results <- bind_rows(
  contrast_list
)

interaction_results <- bind_rows(
  interaction_list
)

marginal_mean_results <- bind_rows(
  marginal_mean_list
)

diagnostic_results <- bind_rows(
  diagnostic_list
)

# ------------------------------------------------------------
# 11. Multiple testing correction
# ------------------------------------------------------------

# Separate hypothesis families:
# M0 genotype: 3 tests
# M1 genotype: 3 tests
# M2 global interaction: 3 tests
# M2 group-specific genotype: 6 tests

omnibus_results <- omnibus_results |>

  group_by(test_family) |>

  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    n_tests_in_family = n()
  ) |>

  ungroup() |>

  mutate(

    analysis_role = case_when(

      test_family == "M1 genotype" ~
        "Primary genotype analysis",

      test_family ==
        "Genotype x CAD interaction" ~
        "Primary effect-modification analysis",

      TRUE ~
        "Supportive exploratory analysis"
    )
  )

# Pairwise contrasts:
# M0: 9 tests
# M1: 9 tests
# M2 group-specific: 18 tests

contrast_results <- contrast_results |>

  group_by(test_family) |>

  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    n_tests_in_family = n()
  ) |>

  ungroup()

# Interaction contrasts: 9 tests

interaction_results <- interaction_results |>

  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    n_tests_in_family = n()
  )

# ------------------------------------------------------------
# 12. Descriptive genotype-dependent dispersion
# ------------------------------------------------------------

# Dispersion is descriptive in this work package.
# No separate regressions are fitted to individual
# genotype-by-group cells.

dispersion_results <- descriptive_results |>

  select(
    outcome,
    group,
    genotype,
    n,
    sd_log2,
    iqr_log2,
    mad_log2
  ) |>

  mutate(
    analysis_role =
      "Descriptive dispersion assessment"
  )

# ------------------------------------------------------------
# 13. Internal numerical checks
# ------------------------------------------------------------

stopifnot(

  nrow(coefficient_results) == 51L,

  nrow(omnibus_results) == 15L,

  nrow(contrast_results) == 36L,

  nrow(interaction_results) == 9L,

  nrow(marginal_mean_results) == 18L,

  nrow(diagnostic_results) == 9L,

  nrow(dispersion_results) == 18L,

  all(coefficient_results$n == 130L),

  all(omnibus_results$n == 130L),

  all(contrast_results$n == 130L),

  all(interaction_results$n == 130L),

  all(marginal_mean_results$model_n == 130L),

  all(diagnostic_results$n == 130L),

  all(is.finite(coefficient_results$beta_log2)),

  all(is.finite(contrast_results$ratio)),

  all(contrast_results$ratio_ci_lower > 0),

  all(
    contrast_results$ratio_ci_lower <=
      contrast_results$ratio
  ),

  all(
    contrast_results$ratio_ci_upper >=
      contrast_results$ratio
  ),

  all(omnibus_results$p_fdr >= 0),

  all(omnibus_results$p_fdr <= 1)
)

# Validate standardized M2 contrasts against
# ratios of standardized geometric means.

for (
  i in which(contrast_results$model == "M2")
) {

  row <- contrast_results[i, ]

  contrast_definition <-
    contrast_spec |>
    filter(contrast == row$contrast)

  means <- marginal_mean_results |>

    filter(
      outcome == row$outcome,
      group == row$scope
    )

  numerator <- means$adjusted_geometric_mean[
    means$genotype ==
      contrast_definition$numerator
  ]

  denominator <- means$adjusted_geometric_mean[
    means$genotype ==
      contrast_definition$denominator
  ]

  stopifnot(
    length(numerator) == 1L,
    length(denominator) == 1L,

    isTRUE(
      all.equal(
        numerator / denominator,
        row$ratio,
        tolerance = 1e-8
      )
    )
  )
}

# Validate interaction contrasts against
# CAD-to-Control ratios of genotype effects.

for (
  i in seq_len(nrow(interaction_results))
) {

  row <- interaction_results[i, ]

  estimates <- contrast_results |>

    filter(
      model == "M2",
      outcome == row$outcome,
      contrast == row$contrast
    )

  cad_ratio <- estimates$ratio[
    estimates$scope == "CAD"
  ]

  control_ratio <- estimates$ratio[
    estimates$scope == "Control"
  ]

  stopifnot(
    length(cad_ratio) == 1L,
    length(control_ratio) == 1L,

    isTRUE(
      all.equal(
        cad_ratio / control_ratio,
        row$ratio,
        tolerance = 1e-8
      )
    )
  )
}

# Because log2 balance is the difference of
# the two log2 expression outcomes, regression
# coefficients must satisfy the same identity.

for (model_name in c("M0", "M1", "M2")) {

  a <- coefficient_results |>
    filter(
      outcome == "hERG1a",
      model == model_name
    ) |>
    select(
      term,
      beta_a = beta_log2
    )

  b <- coefficient_results |>
    filter(
      outcome == "hERG1b",
      model == model_name
    ) |>
    select(
      term,
      beta_b = beta_log2
    )

  balance <- coefficient_results |>
    filter(
      outcome == "Relative isoform balance",
      model == model_name
    ) |>
    select(
      term,
      beta_balance = beta_log2
    )

  validation <- a |>

    inner_join(b, by = "term") |>

    inner_join(balance, by = "term")

  stopifnot(
    nrow(validation) == nrow(a),

    all(
      abs(
        validation$beta_b -
          validation$beta_a -
          validation$beta_balance
      ) < 1e-8
    )
  )
}

stopifnot(
  identical(
    as_tibble(readRDS(input_file)),
    source_data
  )
)

cat("\nNUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 14. Main hypothesis summary
# ------------------------------------------------------------

hypothesis_summary <- omnibus_results |>

  filter(

    test_family %in% c(

      "M1 genotype",

      "Genotype x CAD interaction"
    )
  ) |>

  select(
    outcome,
    model,
    hypothesis,
    n,
    f_statistic,
    df1,
    df2,
    p_value,
    p_fdr,
    analysis_role
  )

stopifnot(
  nrow(hypothesis_summary) == 6L
)

# ------------------------------------------------------------
# 15. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  genotype_expression_descriptive =
    descriptive_results,

  genotype_expression_coefficients =
    coefficient_results,

  genotype_expression_omnibus =
    omnibus_results,

  genotype_expression_contrasts =
    contrast_results,

  genotype_expression_interaction =
    interaction_results,

  genotype_expression_adjusted_means =
    marginal_mean_results,

  genotype_expression_dispersion =
    dispersion_results,

  genotype_expression_diagnostics =
    diagnostic_results,

  genotype_expression_hypothesis_summary =
    hypothesis_summary
)

output_paths <- character()

for (table_name in names(output_tables)) {

  output_path <- file.path(
    output_dir,
    paste0(table_name, ".csv")
  )

  write.csv(
    output_tables[[table_name]],

    output_path,

    row.names = FALSE,

    na = ""
  )

  Sys.chmod(
    output_path,
    mode = "0600"
  )

  output_paths <- c(
    output_paths,
    output_path
  )
}

stopifnot(
  all(file.exists(output_paths)),
  all(file.info(output_paths)$size > 0)
)

# ------------------------------------------------------------
# 16. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.5: GENOTYPE-EXPRESSION ASSOCIATION\n")
cat("========================================\n")

cat("\nPRIMARY HYPOTHESES\n")

print(
  hypothesis_summary,
  n = Inf,
  width = Inf
)

cat("\nOMNIBUS TESTS\n")

print(
  omnibus_results,
  n = Inf,
  width = Inf
)

cat("\nADJUSTED GENOTYPE CONTRASTS\n")

print(
  contrast_results |>

    filter(model != "M0") |>

    select(
      outcome,
      model,
      scope,
      contrast,
      n,
      beta_log2,
      ratio,
      ratio_ci_lower,
      ratio_ci_upper,
      p_value,
      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nDIRECT INTERACTION CONTRASTS\n")

print(
  interaction_results |>

    select(
      outcome,
      contrast,
      n,
      ratio,
      ratio_ci_lower,
      ratio_ci_upper,
      p_value,
      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nSTANDARDIZED GEOMETRIC MEANS\n")

print(
  marginal_mean_results,
  n = Inf,
  width = Inf
)

cat("\nMODEL DIAGNOSTICS\n")

print(
  diagnostic_results,
  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

cat("- Independent cohort: n = 130.\n")
cat("- Every regression uses all 130 individuals.\n")
cat("- AA is the reference genotype.\n")
cat("- Control is the reference disease group.\n")
cat("- M0: unadjusted genotype model.\n")
cat("- M1: genotype adjusted for group, age and sex.\n")
cat("- M2: genotype-by-group interaction model.\n")
cat("- All model inference uses HC3 covariance.\n")
cat("- Group-specific contrasts derive from M2.\n")
cat("- Confidence intervals are nominal 95% intervals.\n")
cat("- BH correction uses separate hypothesis families.\n")
cat("- Dispersion statistics are descriptive.\n")
cat("- Control HWE deviation remains a limitation.\n")
cat("- No original measurements were modified.\n")
cat("- No pseudocounts were added.\n")
cat("- No observations were excluded.\n")
cat("- No individual-level data were exported.\n")
cat("- Associations do not establish eQTL causality.\n")

cat("\nEXPORTED FILES\n")
cat(paste(output_paths, collapse = "\n"))
cat("\n")

cat("\nGENOTYPE-EXPRESSION ASSOCIATION: PASS\n")

# ============================================================
# End of script
# ============================================================
