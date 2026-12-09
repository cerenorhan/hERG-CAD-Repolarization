
# ============================================================
# Project: hERG-CAD-Repolarization
# Work package: WP3.2
# Script: 10_differential_expression.R
# Purpose: Differential isoform expression, effect sizes,
#          adjusted HC3 regression
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(haven)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

input_file <- "results/qc/expression_derived_PRIVATE.rds"
raw_file <- "data/raw/HERGs_NADA_amine.sav"

output_dir <- "results/statistics/expression"

BOOTSTRAP_B <- 5000L
CONF_LEVEL <- 0.95
ALPHA <- 1 - CONF_LEVEL

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(input_file),
  file.exists(raw_file)
)

# Construct tables without sequential tibble evaluation.
# This prevents column names from masking local variables.

make_table <- function(...) {
  as_tibble(
    data.frame(
      ...,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
}

source_data <- as_tibble(
  readRDS(input_file)
)

required_variables <- c(
  "record_id",
  "group",
  "sex",
  "age_years",
  "herg1a_expression",
  "herg1b_expression",
  "herg1a_log2",
  "herg1b_log2"
)

stopifnot(
  all(required_variables %in% names(source_data)),
  nrow(source_data) == 130L,
  anyDuplicated(source_data$record_id) == 0L,
  !anyNA(source_data$group),
  !anyNA(source_data$sex),
  all(is.finite(source_data$age_years)),
  sum(source_data$group == "CAD") == 58L,
  sum(source_data$group == "Control") == 72L
)

data <- source_data |>
  mutate(
    group = factor(
      group,
      levels = c("Control", "CAD")
    ),

    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),

    age_centered = age_years - mean(age_years)
  )

stopifnot(
  !anyNA(data$group),
  !anyNA(data$sex),
  all(is.finite(data$herg1a_expression)),
  all(is.finite(data$herg1b_expression)),
  all(data$herg1a_expression > 0),
  all(data$herg1b_expression > 0),
  all(is.finite(data$herg1a_log2)),
  all(is.finite(data$herg1b_log2)),

  isTRUE(
    all.equal(
      data$herg1a_log2,
      log2(data$herg1a_expression),
      tolerance = 1e-10
    )
  ),

  isTRUE(
    all.equal(
      data$herg1b_log2,
      log2(data$herg1b_expression),
      tolerance = 1e-10
    )
  )
)

isoform_spec <- make_table(
  isoform = c("hERG1a", "hERG1b"),

  original_variable = c(
    "herg1a_expression",
    "herg1b_expression"
  ),

  log_variable = c(
    "herg1a_log2",
    "herg1b_log2"
  )
)

cat("\nDATA VALIDATION: PASS\n")

# ------------------------------------------------------------
# 2. Verify source expression and group alignment
# ------------------------------------------------------------

# Participant independence was investigator-reported.
# All 130 participants are retained as investigator-reported independent records.

raw <- read_sav(
  raw_file,
  user_na = FALSE
)

stopifnot(
  nrow(raw) == nrow(data),

  all(
    c(
      "pat_cont",
      "herg1a",
      "herg1b"
    ) %in% names(raw)
  )
)

same_numeric <- function(x, y) {

  isTRUE(
    all.equal(
      as.numeric(x),
      as.numeric(y),
      tolerance = 0,
      check.attributes = FALSE
    )
  )
}

stopifnot(

  same_numeric(
    raw$herg1a,
    data$herg1a_expression
  ),

  same_numeric(
    raw$herg1b,
    data$herg1b_expression
  ),

  identical(
    c("CAD", "Control")[
      as.integer(raw$pat_cont)
    ],
    as.character(data$group)
  )
)

rm(raw)

cat("\nSOURCE VALIDATION: PASS\n")

# ------------------------------------------------------------
# 3. Descriptive statistics
# ------------------------------------------------------------

expression_descriptive <- bind_rows(

  lapply(
    seq_len(nrow(isoform_spec)),
    function(i) {

      isoform_name <- isoform_spec$isoform[i]

      raw_variable <- isoform_spec$original_variable[i]

      log_variable <- isoform_spec$log_variable[i]

      bind_rows(

        lapply(
          c("Control", "CAD"),
          function(selected_group) {

            subset_data <- data[
              data$group == selected_group,
            ]

            x <- subset_data[[raw_variable]]
            z <- subset_data[[log_variable]]

            raw_quantiles <- quantile(
              x,
              probs = c(0.25, 0.50, 0.75),
              names = FALSE
            )

            log_quantiles <- quantile(
              z,
              probs = c(0.25, 0.50, 0.75),
              names = FALSE
            )

            make_table(
              isoform = isoform_name,
              group = selected_group,
              n = length(x),

              arithmetic_mean = mean(x),
              arithmetic_sd = sd(x),

              median = raw_quantiles[2],
              q1 = raw_quantiles[1],
              q3 = raw_quantiles[3],

              geometric_mean = 2^mean(z),

              log2_mean = mean(z),
              log2_sd = sd(z),

              log2_median = log_quantiles[2],
              log2_q1 = log_quantiles[1],
              log2_q3 = log_quantiles[3],

              minimum = min(x),
              maximum = max(x)
            )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 4. Rank-biserial correlation
# ------------------------------------------------------------

rank_biserial <- function(x, y) {

  nx <- length(x)
  ny <- length(y)

  stopifnot(
    nx > 0L,
    ny > 0L,
    all(is.finite(x)),
    all(is.finite(y))
  )

  ranks <- rank(
    c(x, y),
    ties.method = "average"
  )

  u_statistic <-
    sum(ranks[seq_len(nx)]) -
    nx * (nx + 1) / 2

  2 * u_statistic / (nx * ny) - 1
}

bootstrap_rank_ci <- function(
  x,
  y,
  B = BOOTSTRAP_B
) {

  nx <- length(x)
  ny <- length(y)

  bootstrap_estimates <- replicate(
    B,
    {

      xb <- x[
        sample.int(
          nx,
          nx,
          replace = TRUE
        )
      ]

      yb <- y[
        sample.int(
          ny,
          ny,
          replace = TRUE
        )
      ]

      rank_biserial(xb, yb)
    }
  )

  as.numeric(
    quantile(
      bootstrap_estimates,
      probs = c(
        ALPHA / 2,
        1 - ALPHA / 2
      ),
      names = FALSE
    )
  )
}

# ------------------------------------------------------------
# 5. Unadjusted rank-based comparisons
# ------------------------------------------------------------

rank_results <- bind_rows(

  lapply(
    seq_len(nrow(isoform_spec)),
    function(i) {

      variable <- isoform_spec$original_variable[i]

      x <- data[[variable]][
        data$group == "CAD"
      ]

      y <- data[[variable]][
        data$group == "Control"
      ]

      if (length(unique(c(x, y))) == 1L) {

        p_test <- 1

        u_statistic <- length(x) *
          length(y) / 2

      } else {

        rank_test <- wilcox.test(
          x,
          y,
          alternative = "two.sided",
          exact = FALSE,
          correct = TRUE
        )

        p_test <- rank_test$p.value

        u_statistic <- as.numeric(
          rank_test$statistic
        )
      }

      effect <- rank_biserial(x, y)

      confidence_interval <- bootstrap_rank_ci(
        x,
        y
      )

      make_table(
        isoform = isoform_spec$isoform[i],

        n_cad = length(x),
        n_control = length(y),

        median_cad = median(x),
        median_control = median(y),

        median_difference =
          median(x) - median(y),

        mann_whitney_u = u_statistic,

        rank_biserial = effect,

        ci_lower = confidence_interval[1],
        ci_upper = confidence_interval[2],

        probability_of_superiority =
          (effect + 1) / 2,

        p_value = p_test
      )
    }
  )
) |>
  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    analysis_role = "Supportive"
  )

cat("\nRANK-BASED ANALYSIS: PASS\n")

# ------------------------------------------------------------
# 6. Welch comparisons on log2 scale
# ------------------------------------------------------------

welch_results <- bind_rows(

  lapply(
    seq_len(nrow(isoform_spec)),
    function(i) {

      variable <- isoform_spec$log_variable[i]

      x <- data[[variable]][
        data$group == "CAD"
      ]

      y <- data[[variable]][
        data$group == "Control"
      ]

      welch_test <- t.test(
        x,
        y,
        alternative = "two.sided",
        var.equal = FALSE,
        conf.level = CONF_LEVEL
      )

      log_difference <- mean(x) - mean(y)

      lower <- as.numeric(
        welch_test$conf.int[1]
      )

      upper <- as.numeric(
        welch_test$conf.int[2]
      )

      geometric_ratio <- 2^log_difference

      make_table(
        isoform = isoform_spec$isoform[i],

        n_cad = length(x),
        n_control = length(y),

        geometric_mean_cad =
          2^mean(x),

        geometric_mean_control =
          2^mean(y),

        log2_mean_difference =
          log_difference,

        log2_ci_lower = lower,
        log2_ci_upper = upper,

        geometric_mean_ratio =
          geometric_ratio,

        ratio_ci_lower = 2^lower,
        ratio_ci_upper = 2^upper,

        relative_difference_percent =
          100 * (geometric_ratio - 1),

        welch_t = as.numeric(
          welch_test$statistic
        ),

        welch_df = as.numeric(
          welch_test$parameter
        ),

        p_value = welch_test$p.value
      )
    }
  )
) |>
  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    analysis_role = "Supportive"
  )

cat("\nWELCH LOG2 ANALYSIS: PASS\n")

# ------------------------------------------------------------
# 7. HC3 covariance estimator
# ------------------------------------------------------------

vcov_hc3 <- function(fit) {

  stopifnot(inherits(fit, "lm"))

  X <- model.matrix(fit)

  residual_vector <- residuals(fit)

  leverage_vector <- hatvalues(fit)

  stopifnot(
    fit$rank == ncol(X),
    all(is.finite(residual_vector)),
    all(is.finite(leverage_vector)),
    all(1 - leverage_vector > 1e-10)
  )

  bread <- solve(
    crossprod(X)
  )

  weights <-
    residual_vector^2 /
    (1 - leverage_vector)^2

  meat <- crossprod(
    X,
    X * weights
  )

  covariance_matrix <-
    bread %*% meat %*% bread

  covariance_matrix <- (
    covariance_matrix +
    t(covariance_matrix)
  ) / 2

  dimnames(covariance_matrix) <- list(
    colnames(X),
    colnames(X)
  )

  covariance_matrix
}

# ------------------------------------------------------------
# 9. Robust coefficient inference
# ------------------------------------------------------------

coefficient_table <- function(
  fit,
  covariance,
  degrees_freedom,
  isoform_name,
  model_name,
  analysis_name,
  variance_estimator
) {

  stopifnot(
    inherits(fit, "lm"),
    degrees_freedom > 0
  )

  # All model-dependent calculations are completed
  # before constructing the output table.

  model_n <- nobs(fit)

  estimate <- coef(fit)

  coefficient_names <- names(estimate)

  estimate <- unname(estimate)

  standard_error <- unname(
    sqrt(diag(covariance))
  )

  stopifnot(
    length(estimate) == length(standard_error),
    all(is.finite(estimate)),
    all(is.finite(standard_error)),
    all(standard_error > 0)
  )

  test_statistic <- estimate / standard_error

  p_values <- 2 * pt(
    abs(test_statistic),
    df = degrees_freedom,
    lower.tail = FALSE
  )

  critical_value <- qt(
    1 - ALPHA / 2,
    df = degrees_freedom
  )

  lower <-
    estimate -
    critical_value * standard_error

  upper <-
    estimate +
    critical_value * standard_error

  ratio_estimate <- 2^estimate

  ratio_lower <- 2^lower

  ratio_upper <- 2^upper

  make_table(
    isoform = isoform_name,

    model = model_name,

    analysis = analysis_name,

    variance_estimator = variance_estimator,

    n = model_n,

    term = coefficient_names,

    beta_log2 = estimate,

    robust_se = standard_error,

    ci_lower = lower,
    ci_upper = upper,

    ratio = ratio_estimate,

    ratio_ci_lower = ratio_lower,
    ratio_ci_upper = ratio_upper,

    t_statistic = test_statistic,

    inference_df = degrees_freedom,

    p_value = p_values
  )
}

# ------------------------------------------------------------
# 10. Model diagnostics
# ------------------------------------------------------------

safe_shapiro_p <- function(x) {

  x <- x[is.finite(x)]

  if (
    length(x) < 3L ||
    length(x) > 5000L ||
    length(unique(x)) < 2L
  ) {
    return(NA_real_)
  }

  shapiro.test(x)$p.value
}

model_diagnostics <- function(
  fit,
  isoform_name,
  model_name
) {

  stopifnot(inherits(fit, "lm"))

  residual_vector <- residuals(fit)

  cook_vector <- cooks.distance(fit)

  leverage_vector <- hatvalues(fit)

  studentized_vector <- rstudent(fit)

  model_n <- nobs(fit)

  model_p <- length(coef(fit))

  model_residual_df <- df.residual(fit)

  model_summary <- summary(fit)

  cook_threshold <- 4 / model_n

  leverage_threshold <- 2 * model_p / model_n

  shapiro_p <- safe_shapiro_p(
    residual_vector
  )

  max_cook <- max(
    cook_vector,
    na.rm = TRUE
  )

  high_cook_n <- sum(
    cook_vector > cook_threshold,
    na.rm = TRUE
  )

  max_leverage <- max(
    leverage_vector,
    na.rm = TRUE
  )

  high_leverage_n <- sum(
    leverage_vector > leverage_threshold,
    na.rm = TRUE
  )

  high_studentized_n <- sum(
    abs(studentized_vector) > 3,
    na.rm = TRUE
  )

  make_table(
    isoform = isoform_name,

    model = model_name,

    n = model_n,

    n_parameters = model_p,

    residual_df = model_residual_df,

    r_squared = model_summary$r.squared,

    adjusted_r_squared =
      model_summary$adj.r.squared,

    residual_sd = model_summary$sigma,

    residual_shapiro_p = shapiro_p,

    maximum_cooks_distance = max_cook,

    cooks_reference = cook_threshold,

    n_cooks_above_reference = high_cook_n,

    maximum_leverage = max_leverage,

    leverage_reference = leverage_threshold,

    n_high_leverage = high_leverage_n,

    n_abs_studentized_above_3 =
      high_studentized_n
  )
}

# ------------------------------------------------------------
# 11. Fit unadjusted and adjusted expression models
# ------------------------------------------------------------

coefficient_list <- list()
diagnostic_list <- list()

for (i in seq_len(nrow(isoform_spec))) {

  isoform_name <- isoform_spec$isoform[i]

  outcome_variable <- isoform_spec$log_variable[i]

  cat(
    "\nFitting models for ",
    isoform_name,
    "\n",
    sep = ""
  )

  model_data <- data

  model_data$expression_outcome <-
    model_data[[outcome_variable]]

  stopifnot(
    all(
      is.finite(
        model_data$expression_outcome
      )
    )
  )

  models <- list(

    M0 = lm(
      expression_outcome ~ group,
      data = model_data,
      na.action = na.fail
    ),

    M1 = lm(
      expression_outcome ~
        group +
        age_centered +
        sex,

      data = model_data,
      na.action = na.fail
    )
  )

  for (model_name in names(models)) {

    fit <- models[[model_name]]

    index <- paste(
      isoform_name,
      model_name,
      sep = "_"
    )

    stopifnot(
      inherits(fit, "lm"),
      nobs(fit) == 130L,
      "groupCAD" %in% names(coef(fit))
    )

    hc3_covariance <- vcov_hc3(fit)

    model_df <- df.residual(fit)

    coefficient_list[[index]] <-
      coefficient_table(
        fit = fit,

        covariance = hc3_covariance,

        degrees_freedom = model_df,

        isoform_name = isoform_name,

        model_name = model_name,

        analysis_name = "All records",

        variance_estimator = "HC3"
      )

    diagnostic_list[[index]] <-
      model_diagnostics(
        fit = fit,

        isoform_name = isoform_name,

        model_name = model_name
      )

    cat(
      isoform_name,
      model_name,
      "HC3 MODEL: PASS\n"
    )
  }

}

# ------------------------------------------------------------
# 14. Consolidate regression results
# ------------------------------------------------------------

model_coefficients <- bind_rows(
  coefficient_list
)

diagnostics <- bind_rows(
  diagnostic_list
)

cad_effects <- model_coefficients |>
  filter(term == "groupCAD") |>
  group_by(model) |>
  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    )
  ) |>
  ungroup() |>
  mutate(

    n_cad = 58L,

    n_control = 72L,

    relative_difference_percent =
      100 * (ratio - 1),

    percent_ci_lower =
      100 * (ratio_ci_lower - 1),

    percent_ci_upper =
      100 * (ratio_ci_upper - 1),

    analysis_role = if_else(
      model == "M1",
      "Primary analysis in current reanalysis",
      "Supportive"
    )
  )

# ------------------------------------------------------------
# 15. Manuscript summary
# ------------------------------------------------------------

expression_summary <- cad_effects |>
  filter(model == "M1") |>
  transmute(

    isoform,

    n_cad,

    n_control,

    adjusted_log2_difference =
      beta_log2,

    adjusted_log2_ci_lower =
      ci_lower,

    adjusted_log2_ci_upper =
      ci_upper,

    adjusted_geometric_mean_ratio =
      ratio,

    adjusted_ratio_ci_lower =
      ratio_ci_lower,

    adjusted_ratio_ci_upper =
      ratio_ci_upper,

    adjusted_relative_difference_percent =
      relative_difference_percent,

    adjusted_p = p_value,

    adjusted_fdr = p_fdr
  ) |>

  left_join(

    rank_results |>
      transmute(

        isoform,

        median_cad,

        median_control,

        rank_biserial,

        rank_ci_lower = ci_lower,

        rank_ci_upper = ci_upper,

        rank_p = p_value,

        rank_fdr = p_fdr
      ),

    by = "isoform"

  ) |>

  left_join(

    welch_results |>
      transmute(

        isoform,

        geometric_mean_cad,

        geometric_mean_control,

        unadjusted_ratio =
          geometric_mean_ratio,

        unadjusted_ratio_ci_lower =
          ratio_ci_lower,

        unadjusted_ratio_ci_upper =
          ratio_ci_upper,

        welch_p = p_value,

        welch_fdr = p_fdr
      ),

    by = "isoform"
  )

# ------------------------------------------------------------
# 16. Numerical and structural validation
# ------------------------------------------------------------

stopifnot(

  nrow(expression_descriptive) == 4L,

  nrow(rank_results) == 2L,

  nrow(welch_results) == 2L,

  nrow(cad_effects) == 4L,

  nrow(model_coefficients) == 12L,

  nrow(diagnostics) == 4L,

  nrow(expression_summary) == 2L,

  all(abs(rank_results$rank_biserial) <= 1),

  all(cad_effects$ratio > 0),

  all(
    cad_effects$ratio_ci_lower <=
      cad_effects$ratio_ci_upper
  ),

  all(
    cad_effects$ci_lower <=
      cad_effects$beta_log2
  ),

  all(
    cad_effects$ci_upper >=
      cad_effects$beta_log2
  ),

  all(
    model_coefficients$p_value >= 0 &
      model_coefficients$p_value <= 1
  ),

  all(
    cad_effects$p_fdr >= 0 &
      cad_effects$p_fdr <= 1
  ),

  identical(
    as_tibble(readRDS(input_file)),
    source_data
  )
)

# Validate the direction of rank-biserial correlation.

stopifnot(

  isTRUE(
    all.equal(
      rank_biserial(
        c(3, 4),
        c(1, 2)
      ),
      1
    )
  ),

  isTRUE(
    all.equal(
      rank_biserial(
        c(1, 2),
        c(3, 4)
      ),
      -1
    )
  ),

  isTRUE(
    all.equal(
      rank_biserial(
        c(1, 1),
        c(1, 1)
      ),
      0
    )
  )
)

# Rank-biserial invariance under monotonic transformation.

for (i in seq_len(nrow(isoform_spec))) {

  variable <- isoform_spec$log_variable[i]

  log_effect <- rank_biserial(

    data[[variable]][
      data$group == "CAD"
    ],

    data[[variable]][
      data$group == "Control"
    ]
  )

  stopifnot(
    isTRUE(
      all.equal(
        log_effect,
        rank_results$rank_biserial[i],
        tolerance = 1e-10
      )
    )
  )
}

# Unadjusted regression and Welch comparisons
# must have identical log2 point estimates.

m0_check <- cad_effects |>
  filter(model == "M0") |>
  left_join(

    welch_results |>
      select(
        isoform,
        log2_mean_difference
      ),

    by = "isoform"
  )

stopifnot(

  nrow(m0_check) == 2L,

  all(
    abs(
      m0_check$beta_log2 -
        m0_check$log2_mean_difference
    ) < 1e-8
  )
)


# ------------------------------------------------------------
# 17. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  differential_expression_descriptive =
    expression_descriptive,

  differential_expression_rank =
    rank_results,

  differential_expression_welch =
    welch_results,

  differential_expression_models =
    cad_effects,

  differential_expression_coefficients =
    model_coefficients,

  differential_expression_diagnostics =
    diagnostics,

  differential_expression_summary =
    expression_summary
)

output_paths <- character(
  length(output_tables)
)

names(output_paths) <- names(output_tables)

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

  output_paths[table_name] <- output_path
}

stopifnot(

  all(file.exists(output_paths)),

  all(file.info(output_paths)$size > 0)
)

cat("\nRESULT EXPORT: PASS\n")

# ------------------------------------------------------------
# 18. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.2: DIFFERENTIAL ISOFORM EXPRESSION\n")
cat("========================================\n")

cat("\nDESCRIPTIVE EXPRESSION STATISTICS\n")

print(
  expression_descriptive,
  n = Inf,
  width = Inf
)

cat("\nRANK-BASED COMPARISONS\n")

print(
  rank_results,
  n = Inf,
  width = Inf
)

cat("\nWELCH LOG2 COMPARISONS\n")

print(
  welch_results,
  n = Inf,
  width = Inf
)

cat("\nROBUST REGRESSION RESULTS\n")

print(
  cad_effects |>
    select(
      isoform,
      model,
      beta_log2,
      robust_se,
      ratio,
      ratio_ci_lower,
      ratio_ci_upper,
      p_value,
      p_fdr
    ),
  n = Inf,
  width = Inf
)

cat("\nMODEL DIAGNOSTICS\n")

print(
  diagnostics,
  n = Inf,
  width = Inf
)

cat("\nMANUSCRIPT EXPRESSION SUMMARY\n")

print(
  expression_summary,
  n = Inf,
  width = Inf
)

cat("\nEXPORTED RESULT FILES\n")

cat(
  paste(
    output_paths,
    collapse = "\n"
  )
)

cat("\n")

cat("\nANALYTICAL NOTES\n")

cat("- All 130 records were retained in primary models.\n")
cat("- No original measurements were modified.\n")
cat("- Participant independence was investigator-reported.\n")
cat("- Negative effects indicate lower expression in CAD.\n")
cat("- M0: unadjusted group comparison.\n")
cat("- M1: adjusted for age and sex.\n")
cat("- HC3 covariance estimates address heteroskedasticity.\n")
cat("- Confidence intervals are nominal 95% intervals.\n")
cat("- BH correction was performed across two isoforms per analysis family.\n")
cat("- Rank-based and Welch tests are supportive analyses.\n")
cat("- Bootstrap resampling assumes independent records.\n")
cat("- No observations were excluded based on influence diagnostics.\n")
cat("- Expression differences are associations, not causal effects.\n")
cat("- Peripheral blood expression is not myocardial expression.\n")
cat("- Genotype effects are deferred to WP3.5.\n")
cat("- Relative isoform balance is deferred to WP3.3.\n")
cat("- No patient identifiers or individual results were exported.\n")

cat("\nDIFFERENTIAL ISOFORM EXPRESSION: PASS\n")

# ============================================================
# End of script
# ============================================================
