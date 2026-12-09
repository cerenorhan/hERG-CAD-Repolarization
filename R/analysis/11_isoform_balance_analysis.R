
# ============================================================
# Project: hERG-CAD-Repolarization
# Work package: WP3.3
# Script: 11_isoform_balance_analysis.R
#
# Purpose:
# - Relative isoform balance
# - Central tendency and dispersion
# - Brown-Forsythe test
# - HC3 regression
# - Individual bootstrap
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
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

expression_model_file <- paste0(
  "results/statistics/expression/",
  "differential_expression_models.csv"
)

output_dir <- "results/statistics/isoform_balance"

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
  file.exists(raw_file),
  file.exists(expression_model_file)
)

make_table <- function(...) {
  as_tibble(
    data.frame(
      ...,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
}

source_data <- as_tibble(readRDS(input_file))

required_variables <- c(
  "record_id",
  "group",
  "sex",
  "age_years",
  "herg1a_expression",
  "herg1b_expression",
  "herg1a_log2",
  "herg1b_log2",
  "herg_isoform_balance_log2"
)

stopifnot(
  all(required_variables %in% names(source_data)),
  nrow(source_data) == 130L,
  anyDuplicated(source_data$record_id) == 0L
)

data <- source_data

data$group <- factor(
  data$group,
  levels = c("Control", "CAD")
)

data$sex <- factor(
  data$sex,
  levels = c("Male", "Female")
)

data$age_centered <-
  data$age_years - mean(data$age_years)

data$balance <-
  data$herg1b_log2 - data$herg1a_log2

data$original_ratio <-
  data$herg1b_expression /
  data$herg1a_expression

stopifnot(
  !anyNA(data$group),
  !anyNA(data$sex),

  sum(data$group == "CAD") == 58L,
  sum(data$group == "Control") == 72L,

  all(is.finite(data$age_centered)),

  all(is.finite(data$herg1a_expression)),
  all(is.finite(data$herg1b_expression)),

  all(data$herg1a_expression > 0),
  all(data$herg1b_expression > 0),

  all(is.finite(data$balance)),
  all(is.finite(data$original_ratio)),
  all(data$original_ratio > 0),

  isTRUE(
    all.equal(
      data$balance,
      data$herg_isoform_balance_log2,
      tolerance = 1e-10
    )
  ),

  isTRUE(
    all.equal(
      data$balance,
      log2(data$original_ratio),
      tolerance = 1e-10
    )
  )
)

cat("\nDATA AND BALANCE VALIDATION: PASS\n")

# ------------------------------------------------------------
# 2. Verify source expression and group alignment
# ------------------------------------------------------------

# Participant independence was investigator-reported.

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

cat("\nSOURCE VALIDATION: PASS\n")

# ------------------------------------------------------------
# 3. Descriptive statistics
# ------------------------------------------------------------

describe_vector <- function(
  x,
  group_name,
  scale_name
) {

  stopifnot(
    length(x) > 1L,
    all(is.finite(x))
  )

  qs <- quantile(
    x,
    probs = c(
      0.05, 0.10, 0.25,
      0.50, 0.75, 0.90, 0.95
    ),
    names = FALSE
  )

  make_table(
    group = group_name,
    scale = scale_name,

    n = length(x),

    mean = mean(x),
    sd = sd(x),
    variance = var(x),

    median = qs[4],

    q1 = qs[3],
    q3 = qs[5],
    iqr = qs[5] - qs[3],

    mad_unscaled = mad(
      x,
      constant = 1
    ),

    mad_normalized = mad(
      x,
      constant = 1.4826
    ),

    p05 = qs[1],
    p10 = qs[2],
    p90 = qs[6],
    p95 = qs[7],

    interdecile_range =
      qs[6] - qs[2],

    central_90_percent_range =
      qs[7] - qs[1],

    minimum = min(x),
    maximum = max(x)
  )
}

cad_data <- data[
  data$group == "CAD",
]

control_data <- data[
  data$group == "Control",
]

descriptive <- bind_rows(
  describe_vector(
    cad_data$balance,
    "CAD",
    "Log2 balance"
  ),

  describe_vector(
    control_data$balance,
    "Control",
    "Log2 balance"
  ),

  describe_vector(
    cad_data$original_ratio,
    "CAD",
    "Original relative ratio"
  ),

  describe_vector(
    control_data$original_ratio,
    "Control",
    "Original relative ratio"
  )
)

# All inferential analyses use the log2 balance scale.

x <- cad_data$balance
y <- control_data$balance

# ------------------------------------------------------------
# 4. Effect size functions
# ------------------------------------------------------------

rank_biserial <- function(x, y) {

  nx <- length(x)
  ny <- length(y)

  ranks <- rank(
    c(x, y),
    ties.method = "average"
  )

  u <- sum(ranks[seq_len(nx)]) -
    nx * (nx + 1) / 2

  2 * u / (nx * ny) - 1
}

safe_ratio <- function(
  numerator,
  denominator
) {

  if (
    !is.finite(numerator) ||
    !is.finite(denominator) ||
    denominator <= 0
  ) {
    return(NA_real_)
  }

  numerator / denominator
}

interdecile_range <- function(x) {

  qs <- quantile(
    x,
    probs = c(0.10, 0.90),
    names = FALSE
  )

  qs[2] - qs[1]
}

effect_statistics <- function(x, y) {

  c(
    mean_difference =
      mean(x) - mean(y),

    median_difference =
      median(x) - median(y),

    rank_biserial =
      rank_biserial(x, y),

    geometric_mean_ratio =
      2^(mean(x) - mean(y)),

    sd_ratio =
      safe_ratio(sd(x), sd(y)),

    variance_ratio =
      safe_ratio(var(x), var(y)),

    iqr_ratio =
      safe_ratio(IQR(x), IQR(y)),

    mad_ratio =
      safe_ratio(
        mad(x, constant = 1),
        mad(y, constant = 1)
      ),

    interdecile_range_ratio =
      safe_ratio(
        interdecile_range(x),
        interdecile_range(y)
      )
  )
}

point_estimates <- effect_statistics(x, y)

stopifnot(
  all(is.finite(point_estimates)),

  abs(
    point_estimates[["rank_biserial"]]
  ) <= 1
)

# ------------------------------------------------------------
# 5. Unadjusted central tendency comparisons
# ------------------------------------------------------------

rank_test <- wilcox.test(
  x,
  y,
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE
)

welch_test <- t.test(
  x,
  y,
  alternative = "two.sided",
  var.equal = FALSE,
  conf.level = CONF_LEVEL
)

location_tests <- bind_rows(

  make_table(
    test = "Wilcoxon rank-sum",

    statistic = as.numeric(
      rank_test$statistic
    ),

    df = NA_real_,

    effect_measure = "Rank-biserial correlation",

    effect_estimate =
      point_estimates[["rank_biserial"]],

    p_value = rank_test$p.value,

    analysis_role = "Supportive"
  ),

  make_table(
    test = "Welch t-test",

    statistic = as.numeric(
      welch_test$statistic
    ),

    df = as.numeric(
      welch_test$parameter
    ),

    effect_measure = "Mean log2 balance difference",

    effect_estimate =
      mean(x) - mean(y),

    p_value = welch_test$p.value,

    analysis_role = "Supportive"
  )
)

cat("\nLOCATION COMPARISONS: PASS\n")

# ------------------------------------------------------------
# 6. Brown-Forsythe test
# ------------------------------------------------------------

# Median-centered Levene test.
# Conventional F inference is approximate.

brown_forsythe <- function(x, y) {

  bf_data <- data.frame(
    deviation = c(
      abs(x - median(x)),
      abs(y - median(y))
    ),

    study_group = factor(
      c(
        rep("CAD", length(x)),
        rep("Control", length(y))
      ),
      levels = c("Control", "CAD")
    )
  )

  fit <- lm(
    deviation ~ study_group,
    data = bf_data,
    na.action = na.fail
  )

  test_table <- anova(fit)

  make_table(
    test = "Brown-Forsythe",

    n_cad = length(x),
    n_control = length(y),

    f_statistic =
      test_table[1, "F value"],

    df1 = test_table[1, "Df"],
    df2 = test_table[2, "Df"],

    p_value =
      test_table[1, "Pr(>F)"],

    mean_absolute_deviation_cad =
      mean(abs(x - median(x))),

    mean_absolute_deviation_control =
      mean(abs(y - median(y))),

    absolute_deviation_ratio =
      safe_ratio(
        mean(abs(x - median(x))),
        mean(abs(y - median(y)))
      )
  )
}

dispersion_test <- brown_forsythe(x, y)

dispersion_test$analysis_role <-
  "Exploratory dispersion analysis"

cat("\nBROWN-FORSYTHE TEST: PASS\n")

# ------------------------------------------------------------
# 7. HC3 covariance estimator
# ------------------------------------------------------------

robust_covariance <- function(fit) {

  X <- model.matrix(fit)
  e <- residuals(fit)

  model_n <- nrow(X)
  model_p <- ncol(X)

  stopifnot(
    fit$rank == model_p,
    model_n > model_p,
    all(is.finite(e))
  )

  bread <- solve(crossprod(X))

    h <- hatvalues(fit)

    stopifnot(
      all(1 - h > 1e-10)
    )

    w <- e^2 / (1 - h)^2

    meat <- crossprod(
      X,
      X * w
    )

    covariance <- bread %*%
      meat %*% bread


  covariance <- (
    covariance + t(covariance)
  ) / 2

  dimnames(covariance) <- list(
    colnames(X),
    colnames(X)
  )

  covariance
}

# ------------------------------------------------------------
# 8. Regression coefficient extraction
# ------------------------------------------------------------

extract_coefficients <- function(
  fit,
  model_name,
  analysis_name
) {
  covariance <- robust_covariance(fit)
  model_n <- nobs(fit)
  degrees_freedom <- df.residual(fit)

  estimates <- coef(fit)

  term_names <- names(estimates)

  beta <- unname(estimates)

  se <- unname(
    sqrt(diag(covariance))
  )

  stopifnot(
    all(is.finite(beta)),
    all(is.finite(se)),
    all(se > 0),
    degrees_freedom > 0
  )

  critical <- qt(
    1 - ALPHA / 2,
    df = degrees_freedom
  )

  lower <- beta - critical * se
  upper <- beta + critical * se

  statistic <- beta / se

  p_values <- 2 * pt(
    abs(statistic),
    df = degrees_freedom,
    lower.tail = FALSE
  )

  make_table(
    model = model_name,

    analysis = analysis_name,

    variance_estimator = "HC3",

    n = model_n,

    term = term_names,

    beta_log2 = beta,
    robust_se = se,

    ci_lower = lower,
    ci_upper = upper,

    ratio = 2^beta,

    ratio_ci_lower = 2^lower,
    ratio_ci_upper = 2^upper,

    relative_difference_percent =
      100 * (2^beta - 1),

    t_statistic = statistic,

    inference_df =
      degrees_freedom,

    p_value = p_values
  )
}

# ------------------------------------------------------------
# 9. Location regression models
# ------------------------------------------------------------

fit_m0 <- lm(
  balance ~ group,
  data = data,
  na.action = na.fail
)

fit_m1 <- lm(
  balance ~ group + age_centered + sex,
  data = data,
  na.action = na.fail
)

stopifnot(
  nobs(fit_m0) == 130L,
  nobs(fit_m1) == 130L
)

coefficients <- bind_rows(

  extract_coefficients(
    fit_m0,
    model_name = "M0",
    analysis_name = "All records"
  ),

  extract_coefficients(
    fit_m1,
    model_name = "M1",
    analysis_name = "All records"
  )
)

cad_effects <- coefficients |>
  filter(term == "groupCAD") |>
  mutate(
    analysis_role = if_else(
      model == "M1",
      "Primary location analysis",
      "Supportive"
    )
  )

cat("\nHC3 REGRESSION MODELS: PASS\n")

# ------------------------------------------------------------
# 10. Verify mathematical consistency with WP3.2
# ------------------------------------------------------------

expression_models <- as_tibble(
  read.csv(
    expression_model_file,
    stringsAsFactors = FALSE
  )
)

identity_checks <- bind_rows(
  lapply(
    c("M0", "M1"),
    function(selected_model) {

      previous <- expression_models[
        expression_models$model ==
          selected_model,
      ]

      beta_1a <- previous$beta_log2[
        previous$isoform == "hERG1a"
      ]

      beta_1b <- previous$beta_log2[
        previous$isoform == "hERG1b"
      ]

      observed_beta <- cad_effects$beta_log2[
        cad_effects$model ==
          selected_model
      ]

      stopifnot(
        length(beta_1a) == 1L,
        length(beta_1b) == 1L,
        length(observed_beta) == 1L
      )

      expected_beta <- beta_1b - beta_1a

      discrepancy <-
        observed_beta - expected_beta

      make_table(
        model = selected_model,

        herg1a_beta = beta_1a,
        herg1b_beta = beta_1b,

        expected_balance_beta =
          expected_beta,

        observed_balance_beta =
          observed_beta,

        numerical_discrepancy =
          discrepancy,

        identity_pass =
          abs(discrepancy) < 1e-8
      )
    }
  )
)

stopifnot(
  all(identity_checks$identity_pass),

  abs(
    unname(coef(fit_m0)["groupCAD"]) -
      (mean(x) - mean(y))
  ) < 1e-8
)

cat("\nWP3.2 COEFFICIENT IDENTITY: PASS\n")

# ------------------------------------------------------------
# 11. Bootstrap effect sizes
# ------------------------------------------------------------

# Individual bootstrap:
# Resample records separately within each study group.
#
bootstrap_effects <- function(
  B = BOOTSTRAP_B
) {

  estimates <- replicate(
    B,
    {

        index_cad <- sample.int(
          length(x),
          size = length(x),
          replace = TRUE
        )

        index_control <- sample.int(
          length(y),
          size = length(y),
          replace = TRUE
        )


      effect_statistics(
        x[index_cad],
        y[index_control]
      )
    }
  )

  stopifnot(
    nrow(estimates) ==
      length(point_estimates),

    ncol(estimates) == B
  )

  bind_rows(
    lapply(
      seq_along(point_estimates),
      function(i) {

        values <- estimates[i, ]

        valid <- values[
          is.finite(values)
        ]

        valid_n <- length(valid)

        # Avoid reporting unstable intervals when too many
        # bootstrap replicates have undefined ratios.

        if (valid_n >= 0.95 * B) {

          interval <- quantile(
            valid,
            probs = c(
              ALPHA / 2,
              1 - ALPHA / 2
            ),
            names = FALSE
          )

        } else {

          interval <- c(
            NA_real_,
            NA_real_
          )
        }

        make_table(
          effect_measure =
            names(point_estimates)[i],

          estimate =
            unname(point_estimates[i]),

          ci_lower = interval[1],
          ci_upper = interval[2],

          bootstrap_method = "Individual",

          requested_replicates = B,
          valid_replicates = valid_n,

          invalid_replicates =
            B - valid_n,

          ci_available =
            all(is.finite(interval)),

          ci_method =
            "Percentile bootstrap"
        )
      }
    )
  )
}

bootstrap_results <- bootstrap_effects()
cat("\nINDIVIDUAL BOOTSTRAP: PASS\n")

# ------------------------------------------------------------
# 14. Adjusted regression diagnostics
# ------------------------------------------------------------

diagnostic_summary <- function(
  fit,
  model_name
) {

  model_n <- nobs(fit)
  model_p <- length(coef(fit))

  e <- residuals(fit)
  cook <- cooks.distance(fit)
  leverage <- hatvalues(fit)
  studentized <- rstudent(fit)

  sm <- summary(fit)

  make_table(
    model = model_name,

    n = model_n,
    n_parameters = model_p,

    r_squared = sm$r.squared,

    adjusted_r_squared =
      sm$adj.r.squared,

    residual_sd = sm$sigma,

    residual_shapiro_p =
      shapiro.test(e)$p.value,

    maximum_cooks_distance =
      max(cook),

    cooks_reference =
      4 / model_n,

    n_cooks_flagged =
      sum(cook > 4 / model_n),

    maximum_leverage =
      max(leverage),

    leverage_reference =
      2 * model_p / model_n,

    n_high_leverage =
      sum(
        leverage >
          2 * model_p / model_n
      ),

    n_abs_studentized_above_3 =
      sum(
        abs(studentized) > 3
      )
  )
}

diagnostics <- bind_rows(
  diagnostic_summary(fit_m0, "M0"),
  diagnostic_summary(fit_m1, "M1")
)

# ------------------------------------------------------------
# 15. Multiplicity assessment
# ------------------------------------------------------------

# Two focal hypotheses within WP3.3:
#
# H1: Adjusted mean log2 balance difference.
# H2: Unadjusted dispersion difference.
#
# BH adjustment is additionally provided for these two tests.
# All supportive and sensitivity results remain nominal.
# These are reanalysis hypotheses, not prospectively
# registered confirmatory endpoints.

primary_location <- cad_effects |>
  filter(model == "M1")

hypothesis_summary <- make_table(
  hypothesis = c(
    "Location difference",
    "Dispersion difference"
  ),

  statistical_test = c(
    "Age- and sex-adjusted HC3 regression",
    "Brown-Forsythe"
  ),

  analysis_role = c(
    "Primary location analysis",
    "Exploratory dispersion analysis"
  ),

  p_value = c(
    primary_location$p_value,
    dispersion_test$p_value
  )
)

hypothesis_summary$p_fdr <- p.adjust(
  hypothesis_summary$p_value,
  method = "BH"
)

# ------------------------------------------------------------
# 16. Consolidated dispersion estimates
# ------------------------------------------------------------

dispersion_effects <- bootstrap_results |>
  filter(
    effect_measure %in% c(
      "sd_ratio",
      "variance_ratio",
      "iqr_ratio",
      "mad_ratio",
      "interdecile_range_ratio"
    )
  ) |>
  mutate(
    interpretation =
      "Ratio above 1 indicates greater dispersion in CAD"
  )

location_effects <- bootstrap_results |>
  filter(
    effect_measure %in% c(
      "mean_difference",
      "median_difference",
      "rank_biserial",
      "geometric_mean_ratio"
    )
  )

# ------------------------------------------------------------
# 17. Final validation
# ------------------------------------------------------------

stopifnot(
  nrow(descriptive) == 4L,

  nrow(location_tests) == 2L,

  nrow(dispersion_test) == 1L,

  nrow(coefficients) == 6L,

  nrow(cad_effects) == 2L,

  nrow(identity_checks) == 2L,

  nrow(bootstrap_results) == 9L,

  nrow(location_effects) == 4L,

  nrow(dispersion_effects) == 5L,

  nrow(diagnostics) == 2L,

  nrow(hypothesis_summary) == 2L,

  all(
    bootstrap_results$valid_replicates +
      bootstrap_results$invalid_replicates ==
      BOOTSTRAP_B
  ),

  all(
    bootstrap_results$ci_lower[
      bootstrap_results$ci_available
    ] <=
      bootstrap_results$ci_upper[
        bootstrap_results$ci_available
      ]
  ),

  all(
    hypothesis_summary$p_value >= 0 &
      hypothesis_summary$p_value <= 1
  ),

  all(
    hypothesis_summary$p_fdr >= 0 &
      hypothesis_summary$p_fdr <= 1
  ),

  identical(
    as_tibble(readRDS(input_file)),
    source_data
  )
)

cat("\nNUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 18. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  isoform_balance_descriptive =
    descriptive,

  isoform_balance_location_tests =
    location_tests,

  isoform_balance_location_effects =
    location_effects,

  isoform_balance_dispersion_test =
    dispersion_test,

  isoform_balance_dispersion_effects =
    dispersion_effects,

  isoform_balance_models =
    cad_effects,

  isoform_balance_coefficients =
    coefficients,

  isoform_balance_identity_check =
    identity_checks,

  isoform_balance_diagnostics =
    diagnostics,

  isoform_balance_hypothesis_summary =
    hypothesis_summary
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

  output_paths[table_name] <-
    output_path
}

stopifnot(
  all(file.exists(output_paths)),
  all(file.info(output_paths)$size > 0)
)

# ------------------------------------------------------------
# 19. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.3: RELATIVE ISOFORM BALANCE\n")
cat("========================================\n")

cat("\nDESCRIPTIVE STATISTICS\n")
print(descriptive, n = Inf, width = Inf)

cat("\nLOCATION TESTS\n")
print(location_tests, n = Inf, width = Inf)

cat("\nLOCATION EFFECTS\n")
print(location_effects, n = Inf, width = Inf)

cat("\nBROWN-FORSYTHE TEST\n")
print(dispersion_test, n = Inf, width = Inf)

cat("\nDISPERSION EFFECTS\n")
print(dispersion_effects, n = Inf, width = Inf)

cat("\nREGRESSION MODELS\n")
print(cad_effects, n = Inf, width = Inf)

cat("\nWP3.2 COEFFICIENT IDENTITY\n")
print(identity_checks, n = Inf, width = Inf)

cat("\nREGRESSION DIAGNOSTICS\n")
print(diagnostics, n = Inf, width = Inf)

cat("\nFOCAL HYPOTHESIS SUMMARY\n")
print(
  hypothesis_summary,
  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

cat("- All 130 study records were retained.\n")
cat("- No original measurements were modified.\n")
cat("- Participant independence was investigator-reported.\n")
cat("- Balance = log2(hERG1b) - log2(hERG1a).\n")
cat("- Negative location effects indicate lower relative balance in CAD.\n")
cat("- Dispersion ratios above 1 indicate greater dispersion in CAD.\n")
cat("- MAD denotes median absolute deviation.\n")
cat("- Brown-Forsythe inference is unadjusted and approximate.\n")
cat("- Dispersion bootstrap intervals are nominal percentile intervals.\n")
cat("- M1 is adjusted for age and sex.\n")
cat("- Supportive p-values are nominal.\n")
cat("- BH correction is provided for two focal hypotheses.\n")
cat("- No observations were excluded because of outlier status.\n")
cat("- Relative expression contrasts are not absolute transcript ratios.\n")
cat("- Greater dispersion does not establish altered channel function.\n")
cat("- No patient identifiers or individual-level tables were exported.\n")

cat("\nEXPORTED FILES\n")
cat(paste(output_paths, collapse = "\n"))
cat("\n")

cat("\nRELATIVE ISOFORM BALANCE ANALYSIS: PASS\n")

# ============================================================
# End of script
# ============================================================
