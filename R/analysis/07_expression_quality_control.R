
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 07_expression_quality_control.R
# Purpose: hERG1a and hERG1b expression quality control,
#          transformation, relative isoform balance,
#          and modeling readiness assessment
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Input and output configuration
# ------------------------------------------------------------

input_file <- "data/processed/herg_cad_clean.rds"
output_dir <- "results/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(input_file))

data <- as_tibble(readRDS(input_file))

required_variables <- c(
  "record_id",
  "group",
  "sex",
  "age_years",
  "k897t_genotype",
  "herg1a_expression",
  "herg1b_expression",
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

stopifnot(
  all(required_variables %in% names(data)),
  anyDuplicated(data$record_id) == 0L,
  !anyNA(data$group),
  all(data$group %in% c("CAD", "Control")),
  is.numeric(data$herg1a_expression),
  is.numeric(data$herg1b_expression)
)

# ------------------------------------------------------------
# 2. Safe analytical functions
# ------------------------------------------------------------

finite_values <- function(x) {
  x[is.finite(x)]
}

safe_mean <- function(x) {
  x <- finite_values(x)
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- finite_values(x)
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

safe_median <- function(x) {
  x <- finite_values(x)
  if (!length(x)) return(NA_real_)
  median(x)
}

safe_quantile <- function(x, probability) {
  x <- finite_values(x)

  if (!length(x)) return(NA_real_)

  as.numeric(
    quantile(
      x,
      probs = probability,
      names = FALSE,
      type = 7
    )
  )
}

safe_min <- function(x) {
  x <- finite_values(x)
  if (!length(x)) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- finite_values(x)
  if (!length(x)) return(NA_real_)
  max(x)
}

safe_percent <- function(numerator, denominator) {

  result <- 100 * numerator / denominator

  result[!is.finite(result)] <- NA_real_

  result
}

safe_log2 <- function(x) {

  result <- rep(NA_real_, length(x))

  valid <- is.finite(x) & x > 0

  result[valid] <- log2(x[valid])

  result
}

safe_ratio <- function(numerator, denominator) {

  result <- rep(NA_real_, length(numerator))

  valid <- (
    is.finite(numerator) &
    is.finite(denominator) &
    numerator > 0 &
    denominator > 0
  )

  result[valid] <-
    numerator[valid] / denominator[valid]

  result[!is.finite(result) | result <= 0] <-
    NA_real_

  result
}

safe_skewness <- function(x) {

  x <- finite_values(x)

  if (
    length(x) < 3L ||
    length(unique(x)) < 2L
  ) {
    return(NA_real_)
  }

  # Moment-based standardized third central moment.

  centered <- x - mean(x)

  m2 <- mean(centered^2)
  m3 <- mean(centered^3)

  if (!is.finite(m2) || m2 <= 0) {
    return(NA_real_)
  }

  m3 / m2^(3 / 2)
}

safe_excess_kurtosis <- function(x) {

  x <- finite_values(x)

  if (
    length(x) < 4L ||
    length(unique(x)) < 2L
  ) {
    return(NA_real_)
  }

  # Moment-based excess kurtosis.
  # Normal-distribution reference = 0.

  centered <- x - mean(x)

  m2 <- mean(centered^2)
  m4 <- mean(centered^4)

  if (!is.finite(m2) || m2 <= 0) {
    return(NA_real_)
  }

  m4 / m2^2 - 3
}

safe_shapiro <- function(x) {

  x <- finite_values(x)

  if (
    length(x) < 3L ||
    length(x) > 5000L ||
    length(unique(x)) < 2L
  ) {
    return(
      c(W = NA_real_, p = NA_real_)
    )
  }

  result <- tryCatch(
    shapiro.test(x),
    error = function(e) NULL
  )

  if (is.null(result)) {
    return(
      c(W = NA_real_, p = NA_real_)
    )
  }

  c(
    W = unname(result$statistic),
    p = result$p.value
  )
}

safe_cor <- function(x, y, method) {

  valid <- is.finite(x) & is.finite(y)

  x <- x[valid]
  y <- y[valid]

  if (
    length(x) < 3L ||
    length(unique(x)) < 2L ||
    length(unique(y)) < 2L
  ) {
    return(NA_real_)
  }

  cor(
    x,
    y,
    method = method
  )
}

# ------------------------------------------------------------
# 3. Prepare expression dataset
# ------------------------------------------------------------

expression_data <- data |>
  select(all_of(required_variables)) |>
  mutate(

    group = factor(
      group,
      levels = c("CAD", "Control")
    ),

    k897t_genotype = factor(
      k897t_genotype,
      levels = c("AA", "AC", "CC")
    ),

    valid_herg1a = (
      is.finite(herg1a_expression) &
      herg1a_expression > 0
    ),

    valid_herg1b = (
      is.finite(herg1b_expression) &
      herg1b_expression > 0
    ),

    valid_expression_pair = (
      valid_herg1a &
      valid_herg1b
    )
  )

# ------------------------------------------------------------
# 4. Expression transformation
# ------------------------------------------------------------

# The manuscript reports relative expression calculated
# using the 2^(-delta-delta-Ct) method.
#
# The original expression variables are preserved.
#
# No pseudocount is added.
# Zero and negative values remain available for QC but
# are not included in logarithmic transformations.
#
# Cross-isoform ratios are exploratory relative-expression
# contrasts, not absolute transcript abundance ratios.

expression_data <- expression_data |>
  mutate(

    herg1a_log2 =
      safe_log2(herg1a_expression),

    herg1b_log2 =
      safe_log2(herg1b_expression),

    herg1b_1a_ratio =
      safe_ratio(
        herg1b_expression,
        herg1a_expression
      ),

    herg_isoform_balance_log2 =
      herg1b_log2 - herg1a_log2
  )

# ------------------------------------------------------------
# 5. Define analytical scopes
# ------------------------------------------------------------

analysis_scopes <- list(

  Overall = expression_data,

  CAD = expression_data |>
    filter(group == "CAD"),

  Control = expression_data |>
    filter(group == "Control")
)

original_variables <- c(
  "herg1a_expression",
  "herg1b_expression"
)

expression_variables <- tribble(
  ~variable, ~label, ~scale,

  "herg1a_expression",
  "hERG1a expression",
  "Original relative expression",

  "herg1b_expression",
  "hERG1b expression",
  "Original relative expression",

  "herg1a_log2",
  "hERG1a expression",
  "Log2 relative expression",

  "herg1b_log2",
  "hERG1b expression",
  "Log2 relative expression",

  "herg1b_1a_ratio",
  "hERG1b/hERG1a",
  "Exploratory relative expression ratio",

  "herg_isoform_balance_log2",
  "hERG relative expression balance",
  "Exploratory log2 relative expression contrast"
)

# ------------------------------------------------------------
# 6. Original expression value screening
# ------------------------------------------------------------

value_screening <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(

        lapply(
          original_variables,
          function(variable) {

            x <- dataset[[variable]]

            tibble(

              scope = scope_name,

              variable = variable,

              n_total = length(x),

              n_missing =
                sum(is.na(x)),

              n_nonfinite =
                sum(!is.na(x) & !is.finite(x)),

              n_finite =
                sum(is.finite(x)),

              n_zero =
                sum(
                  is.finite(x) & x == 0
                ),

              n_negative =
                sum(
                  is.finite(x) & x < 0
                ),

              n_positive =
                sum(
                  is.finite(x) & x > 0
                ),

              n_unique =
                n_distinct(finite_values(x)),

              completeness_percent =
                safe_percent(
                  n_finite,
                  n_total
                ),

              log2_eligible_percent =
                safe_percent(
                  n_positive,
                  n_total
                )
            )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 7. Descriptive expression statistics
# ------------------------------------------------------------

summarize_expression <- function(x) {

  shapiro <- safe_shapiro(x)

  tibble(

    n_total = length(x),

    n_available = sum(is.finite(x)),

    n_unavailable = sum(!is.finite(x)),

    n_unique = n_distinct(finite_values(x)),

    mean = safe_mean(x),

    sd = safe_sd(x),

    median = safe_median(x),

    q1 = safe_quantile(x, 0.25),

    q3 = safe_quantile(x, 0.75),

    iqr = q3 - q1,

    minimum = safe_min(x),

    maximum = safe_max(x),

    skewness = safe_skewness(x),

    excess_kurtosis =
      safe_excess_kurtosis(x),

    shapiro_W = unname(shapiro["W"]),

    shapiro_p = unname(shapiro["p"])
  )
}

expression_descriptive <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(

        lapply(
          expression_variables$variable,
          function(variable) {

            summarize_expression(
              dataset[[variable]]
            ) |>
              mutate(
                scope = scope_name,
                variable = variable,
                .before = 1
              )
          }
        )
      )
    }
  )
) |>
  left_join(
    expression_variables,
    by = "variable"
  )

# ------------------------------------------------------------
# 8. Group-specific Tukey outlier screening
# ------------------------------------------------------------

# Moderate outliers:
# Beyond 1.5 IQR but not beyond 3 IQR.
#
# Extreme outliers:
# Beyond 3 IQR.
#
# Outlier classification does not imply measurement error.
# Variables with zero IQR are flagged as not assessable.

screen_outliers <- function(x) {

  finite <- is.finite(x)

  q1 <- safe_quantile(x, 0.25)
  q3 <- safe_quantile(x, 0.75)

  iqr_value <- q3 - q1

  assessable <- (
    sum(finite) >= 4L &&
    is.finite(iqr_value) &&
    iqr_value > 0
  )

  category <- rep(
    "Unavailable",
    length(x)
  )

  category[finite] <- "Not assessable"

  lower_1_5 <- NA_real_
  upper_1_5 <- NA_real_

  lower_3 <- NA_real_
  upper_3 <- NA_real_

  if (assessable) {

    lower_1_5 <- q1 - 1.5 * iqr_value
    upper_1_5 <- q3 + 1.5 * iqr_value

    lower_3 <- q1 - 3 * iqr_value
    upper_3 <- q3 + 3 * iqr_value

    outside_1_5 <- (
      finite &
      (x < lower_1_5 | x > upper_1_5)
    )

    outside_3 <- (
      finite &
      (x < lower_3 | x > upper_3)
    )

    category[finite] <- "Within fences"

    category[
      outside_1_5 & !outside_3
    ] <- "Moderate"

    category[outside_3] <- "Extreme"
  }

  list(
    category = category,
    assessable = assessable,
    q1 = q1,
    q3 = q3,
    iqr = iqr_value,
    lower_1_5 = lower_1_5,
    upper_1_5 = upper_1_5,
    lower_3 = lower_3,
    upper_3 = upper_3
  )
}

outlier_results <- list()
outlier_records <- list()

for (scope_name in c("CAD", "Control")) {

  dataset <- analysis_scopes[[scope_name]]

  for (variable in expression_variables$variable) {

    x <- dataset[[variable]]

    screening <- screen_outliers(x)

    n_finite <- sum(is.finite(x))

    n_moderate <- if (screening$assessable) {

      sum(screening$category == "Moderate")

    } else {

      NA_integer_
    }

    n_extreme <- if (screening$assessable) {

      sum(screening$category == "Extreme")

    } else {

      NA_integer_
    }

    index <- paste(
      scope_name,
      variable,
      sep = "_"
    )

    outlier_results[[index]] <- tibble(

      scope = scope_name,

      variable = variable,

      assessable = screening$assessable,

      n_total = length(x),

      n_finite = n_finite,

      q1 = screening$q1,

      q3 = screening$q3,

      iqr = screening$iqr,

      lower_fence_1_5 = screening$lower_1_5,

      upper_fence_1_5 = screening$upper_1_5,

      lower_fence_3 = screening$lower_3,

      upper_fence_3 = screening$upper_3,

      n_moderate_only = n_moderate,

      n_extreme_outliers = n_extreme,

      n_outside_1_5_iqr =
        n_moderate + n_extreme,

      moderate_percent =
        safe_percent(n_moderate, n_finite),

      extreme_percent =
        safe_percent(n_extreme, n_finite),

      total_outlier_percent =
        safe_percent(
          n_moderate + n_extreme,
          n_finite
        )
    )

    outlier_records[[index]] <- tibble(

      record_id = dataset$record_id,

      group = scope_name,

      variable = variable,

      value = x,

      outlier_category = screening$category
    )
  }
}

expression_outlier_summary <- bind_rows(
  outlier_results
) |>
  left_join(
    expression_variables,
    by = "variable"
  )

expression_outlier_private <- bind_rows(
  outlier_records
)

# ------------------------------------------------------------
# 9. Transformation assessment
# ------------------------------------------------------------

# Compare original and log2 expression on identical
# positive-value subsets.
#
# This avoids confounding transformation effects with
# changes in the set of included records.

transformation_summary <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(

        lapply(
          original_variables,
          function(variable) {

            x <- dataset[[variable]]

            x <- x[
              is.finite(x) & x > 0
            ]

            z <- log2(x)

            raw_shapiro <- safe_shapiro(x)
            log_shapiro <- safe_shapiro(z)

            raw_outlier <- screen_outliers(x)
            log_outlier <- screen_outliers(z)

            tibble(

              scope = scope_name,

              variable = variable,

              n_comparable = length(x),

              raw_skewness =
                safe_skewness(x),

              log2_skewness =
                safe_skewness(z),

              absolute_skewness_reduction =
                abs(raw_skewness) -
                abs(log2_skewness),

              raw_excess_kurtosis =
                safe_excess_kurtosis(x),

              log2_excess_kurtosis =
                safe_excess_kurtosis(z),

              raw_shapiro_W =
                unname(raw_shapiro["W"]),

              log2_shapiro_W =
                unname(log_shapiro["W"]),

              raw_shapiro_p =
                unname(raw_shapiro["p"]),

              log2_shapiro_p =
                unname(log_shapiro["p"]),

              raw_outlier_count =
                if (raw_outlier$assessable) {
                  sum(
                    raw_outlier$category %in%
                      c("Moderate", "Extreme")
                  )
                } else {
                  NA_integer_
                },

              log2_outlier_count =
                if (log_outlier$assessable) {
                  sum(
                    log_outlier$category %in%
                      c("Moderate", "Extreme")
                  )
                } else {
                  NA_integer_
                }
            )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 10. Relative isoform balance assessment
# ------------------------------------------------------------

balance_summary <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      x <- analysis_scopes[[scope_name]]

      balance <- x$herg_isoform_balance_log2

      ratio <- x$herg1b_1a_ratio

      valid <- is.finite(balance)

      n_available <- sum(valid)

      tibble(

        scope = scope_name,

        n_total = nrow(x),

        n_valid_expression_pairs =
          sum(x$valid_expression_pair),

        n_balance_available =
          n_available,

        n_balance_unavailable =
          nrow(x) - n_available,

        median_ratio =
          safe_median(ratio),

        ratio_q1 =
          safe_quantile(ratio, 0.25),

        ratio_q3 =
          safe_quantile(ratio, 0.75),

        median_log2_balance =
          safe_median(balance),

        mean_log2_balance =
          safe_mean(balance),

        sd_log2_balance =
          safe_sd(balance),

        log2_balance_q1 =
          safe_quantile(balance, 0.25),

        log2_balance_q3 =
          safe_quantile(balance, 0.75),

        minimum_log2_balance =
          safe_min(balance),

        maximum_log2_balance =
          safe_max(balance),

        n_ratio_below_one =
          sum(
            valid & balance < -1e-10
          ),

        n_ratio_equal_one =
          sum(
            valid & abs(balance) <= 1e-10
          ),

        n_ratio_above_one =
          sum(
            valid & balance > 1e-10
          ),

        percent_ratio_above_one =
          safe_percent(
            n_ratio_above_one,
            n_available
          )
      )
    }
  )
)

# ------------------------------------------------------------
# 11. Isoform correlation assessment
# ------------------------------------------------------------

# Correlations are descriptive.
#
# Original-scale and log2-scale correlations are compared
# on the same positive expression pairs.
#
# Pooled correlations may reflect between-group differences.

correlation_summary <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]] |>
        filter(valid_expression_pair)

      correlation_pairs <- list(

        Original = list(
          x = dataset$herg1a_expression,
          y = dataset$herg1b_expression
        ),

        Log2 = list(
          x = dataset$herg1a_log2,
          y = dataset$herg1b_log2
        )
      )

      bind_rows(

        lapply(
          names(correlation_pairs),
          function(scale_name) {

            pair <- correlation_pairs[[scale_name]]

            tibble(

              scope = scope_name,

              expression_scale = scale_name,

              n_comparable =
                sum(
                  is.finite(pair$x) &
                  is.finite(pair$y)
                ),

              pearson_r =
                safe_cor(
                  pair$x,
                  pair$y,
                  "pearson"
                ),

              spearman_rho =
                safe_cor(
                  pair$x,
                  pair$y,
                  "spearman"
                )
            )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 12. Genotype-stratified expression assessment
# ------------------------------------------------------------

# Descriptive assessment only.
# No association models or genotype-specific hypothesis
# tests are performed at this stage.

genotype_expression_summary <- expression_data |>
  select(
    group,
    k897t_genotype,
    all_of(expression_variables$variable)
  ) |>
  filter(!is.na(k897t_genotype)) |>
  pivot_longer(
    cols = all_of(expression_variables$variable),
    names_to = "variable",
    values_to = "value"
  ) |>
  group_by(
    group,
    k897t_genotype,
    variable
  ) |>
  summarise(

    n_total = n(),

    n_available =
      sum(is.finite(value)),

    n_unique =
      n_distinct(finite_values(value)),

    mean =
      safe_mean(value),

    sd =
      safe_sd(value),

    median =
      safe_median(value),

    q1 =
      safe_quantile(value, 0.25),

    q3 =
      safe_quantile(value, 0.75),

    minimum =
      safe_min(value),

    maximum =
      safe_max(value),

    .groups = "drop"
  ) |>
  left_join(
    expression_variables,
    by = "variable"
  )

# ------------------------------------------------------------
# 13. Repeated expression profile screening
# ------------------------------------------------------------

# Identical expression values or expression pairs can
# arise from measurement precision, rounding, shared
# normalization, or repeated records.
#
# Repeated values are not treated as proof of duplication.
# No records are removed.

expression_repetition_summary <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      x <- analysis_scopes[[scope_name]] |>
        filter(
          is.finite(herg1a_expression),
          is.finite(herg1b_expression)
        )

      profiles <- x |>
        count(
          herg1a_expression,
          herg1b_expression,
          name = "n_records"
        )

      tibble(

        scope = scope_name,

        n_complete_pairs = nrow(x),

        n_unique_herg1a =
          n_distinct(x$herg1a_expression),

        n_unique_herg1b =
          n_distinct(x$herg1b_expression),

        n_unique_expression_pairs =
          nrow(profiles),

        n_repeated_pair_patterns =
          sum(profiles$n_records > 1L),

        n_records_in_repeated_pairs =
          sum(
            profiles$n_records[
              profiles$n_records > 1L
            ]
          ),

        maximum_pair_frequency =
          if (nrow(profiles)) {
            max(profiles$n_records)
          } else {
            NA_integer_
          }
      )
    }
  )
)

# ------------------------------------------------------------
# 14. Expression modeling readiness
# ------------------------------------------------------------

# Availability checks do not establish clinical validity.
# Recorded QTc remains subject to the earlier ECG audit.

expression_data <- expression_data |>
  mutate(

    genotype_available =
      !is.na(k897t_genotype),

    demographics_available = (
      is.finite(age_years) &
      !is.na(sex)
    ),

    valid_qt = (
      is.finite(qt_ms) &
      qt_ms > 0
    ),

    valid_recorded_qtc = (
      is.finite(qtc_recorded_ms) &
      qtc_recorded_ms > 0
    ),

    valid_hr = (
      is.finite(heart_rate_bpm) &
      heart_rate_bpm > 0
    ),

    valid_balance =
      is.finite(herg_isoform_balance_log2),

    genotype_expression_ready = (
      genotype_available &
      valid_expression_pair &
      demographics_available
    ),

    qt_expression_ready = (
      genotype_expression_ready &
      valid_qt &
      valid_hr
    ),

    qtc_expression_ready = (
      genotype_expression_ready &
      valid_recorded_qtc
    ),

    qtc_balance_ready = (
      qtc_expression_ready &
      valid_balance
    ),

    recalculated_qtc_ready = (
      genotype_expression_ready &
      valid_qt &
      valid_hr
    )
  )

readiness_summary <- expression_data |>
  group_by(group) |>
  summarise(

    n_total = n(),

    n_herg1a_log2_available =
      sum(is.finite(herg1a_log2)),

    n_herg1b_log2_available =
      sum(is.finite(herg1b_log2)),

    n_balance_available =
      sum(valid_balance),

    n_genotype_expression_ready =
      sum(genotype_expression_ready),

    n_qt_expression_ready =
      sum(qt_expression_ready),

    n_recorded_qtc_expression_ready =
      sum(qtc_expression_ready),

    n_recorded_qtc_balance_ready =
      sum(qtc_balance_ready),

    n_recalculated_qtc_ready =
      sum(recalculated_qtc_ready),

    .groups = "drop"
  )

genotype_readiness_summary <- expression_data |>
  filter(!is.na(k897t_genotype)) |>
  group_by(
    group,
    k897t_genotype
  ) |>
  summarise(

    n_total = n(),

    n_expression_pairs =
      sum(valid_expression_pair),

    n_balance_available =
      sum(valid_balance),

    n_recorded_qtc_ready =
      sum(qtc_expression_ready),

    n_recalculated_qtc_ready =
      sum(recalculated_qtc_ready),

    .groups = "drop"
  )

# ------------------------------------------------------------
# 15. Overall expression QC summary
# ------------------------------------------------------------

qc_summary <- tibble(

  metric = c(

    "Total records assessed",

    "CAD records",

    "Control records",

    "Finite hERG1a expression values",

    "Finite hERG1b expression values",

    "Zero hERG1a expression values",

    "Zero hERG1b expression values",

    "Negative hERG1a expression values",

    "Negative hERG1b expression values",

    "Valid hERG1a log2 values",

    "Valid hERG1b log2 values",

    "Valid positive expression pairs",

    "Valid relative expression ratios",

    "Valid log2 expression balance values",

    "Records ready for genotype-expression models",

    "Records ready for recorded QTc-expression models",

    "Records excluded",

    "Original expression values modified",

    "Pseudocounts added"
  ),

  value = c(

    nrow(expression_data),

    sum(expression_data$group == "CAD"),

    sum(expression_data$group == "Control"),

    sum(is.finite(expression_data$herg1a_expression)),

    sum(is.finite(expression_data$herg1b_expression)),

    sum(
      is.finite(expression_data$herg1a_expression) &
      expression_data$herg1a_expression == 0
    ),

    sum(
      is.finite(expression_data$herg1b_expression) &
      expression_data$herg1b_expression == 0
    ),

    sum(
      is.finite(expression_data$herg1a_expression) &
      expression_data$herg1a_expression < 0
    ),

    sum(
      is.finite(expression_data$herg1b_expression) &
      expression_data$herg1b_expression < 0
    ),

    sum(is.finite(expression_data$herg1a_log2)),

    sum(is.finite(expression_data$herg1b_log2)),

    sum(expression_data$valid_expression_pair),

    sum(is.finite(expression_data$herg1b_1a_ratio)),

    sum(expression_data$valid_balance),

    sum(expression_data$genotype_expression_ready),

    sum(expression_data$qtc_expression_ready),

    0L,

    0L,

    0L
  )
)

# ------------------------------------------------------------
# 16. Validate analytical outputs
# ------------------------------------------------------------

stopifnot(

  nrow(expression_data) == nrow(data),

  identical(
    expression_data$record_id,
    data$record_id
  ),

  identical(
    expression_data$herg1a_expression,
    data$herg1a_expression
  ),

  identical(
    expression_data$herg1b_expression,
    data$herg1b_expression
  ),

  all(
    is.na(expression_data$herg1a_log2) |
    is.finite(expression_data$herg1a_log2)
  ),

  all(
    is.na(expression_data$herg1b_log2) |
    is.finite(expression_data$herg1b_log2)
  ),

  sum(
    is.finite(expression_data$herg1a_log2)
  ) ==
    sum(expression_data$valid_herg1a),

  sum(
    is.finite(expression_data$herg1b_log2)
  ) ==
    sum(expression_data$valid_herg1b),

  all(
    is.finite(
      expression_data$herg_isoform_balance_log2
    ) ==
      expression_data$valid_expression_pair
  ),

  nrow(value_screening) == 6L,

  nrow(expression_descriptive) == 18L,

  nrow(expression_outlier_summary) == 12L,

  nrow(transformation_summary) == 6L,

  nrow(correlation_summary) == 6L,

  identical(
    as_tibble(readRDS(input_file)),
    data
  )
)

ratio_check <- expression_data |>
  filter(
    is.finite(herg1b_1a_ratio),
    herg1b_1a_ratio > 0
  )

stopifnot(

  all(
    abs(
      log2(ratio_check$herg1b_1a_ratio) -
        ratio_check$herg_isoform_balance_log2
    ) < 1e-7
  )
)

assessable_outliers <- expression_outlier_summary |>
  filter(assessable)

stopifnot(

  all(
    assessable_outliers$n_outside_1_5_iqr <=
      assessable_outliers$n_finite
  ),

  all(
    assessable_outliers$total_outlier_percent >= 0
  ),

  all(
    assessable_outliers$total_outlier_percent <= 100
  )
)

# Synthetic checks for transformation functions.

stopifnot(

  identical(
    safe_log2(c(0.5, 1, 2, 0, -1, NA_real_)),
    c(-1, 0, 1, NA_real_, NA_real_, NA_real_)
  ),

  identical(
    safe_ratio(
      c(2, 1, 0),
      c(1, 2, 1)
    ),
    c(2, 0.5, NA_real_)
  )
)

# ------------------------------------------------------------
# 17. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  expression_qc_summary =
    qc_summary,

  expression_variable_metadata =
    expression_variables,

  expression_value_screening =
    value_screening,

  expression_descriptive_statistics =
    expression_descriptive,

  expression_outlier_summary =
    expression_outlier_summary,

  expression_transformation_summary =
    transformation_summary,

  isoform_balance_summary =
    balance_summary,

  isoform_correlation_summary =
    correlation_summary,

  genotype_expression_summary =
    genotype_expression_summary,

  expression_repetition_summary =
    expression_repetition_summary,

  expression_model_readiness =
    readiness_summary,

  genotype_expression_readiness =
    genotype_readiness_summary
)

for (table_name in names(output_tables)) {

  output_file <- file.path(

    output_dir,

    paste0(
      table_name,
      ".csv"
    )
  )

  write.csv(
    output_tables[[table_name]],
    output_file,
    row.names = FALSE,
    na = ""
  )

  Sys.chmod(
    output_file,
    mode = "0600"
  )
}

# ------------------------------------------------------------
# 18. Export confidential record-level data
# ------------------------------------------------------------

# These datasets must remain local and must not be
# committed to public GitHub repositories.

private_files <- list(

  expression_derived_PRIVATE.rds =
    expression_data,

  expression_outliers_PRIVATE.rds =
    expression_outlier_private
)

for (file_name in names(private_files)) {

  output_file <- file.path(
    output_dir,
    file_name
  )

  saveRDS(
    private_files[[file_name]],
    output_file,
    compress = "xz"
  )

  Sys.chmod(
    output_file,
    mode = "0600"
  )
}

# ------------------------------------------------------------
# 19. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: EXPRESSION QUALITY CONTROL\n")
cat("========================================\n")

cat("\nOVERALL EXPRESSION QC SUMMARY\n")

print(
  qc_summary,
  n = Inf,
  width = Inf
)

cat("\nORIGINAL EXPRESSION VALUE SCREENING\n")

print(
  value_screening,
  n = Inf,
  width = Inf
)

cat("\nEXPRESSION DESCRIPTIVE STATISTICS\n")

print(
  expression_descriptive |>
    select(
      scope,
      variable,
      n_available,
      mean,
      sd,
      median,
      q1,
      q3,
      minimum,
      maximum,
      skewness,
      excess_kurtosis,
      shapiro_p
    ),
  n = Inf,
  width = Inf
)

cat("\nEXPRESSION OUTLIER SCREENING\n")

print(
  expression_outlier_summary |>
    select(
      scope,
      variable,
      assessable,
      n_finite,
      n_moderate_only,
      n_extreme_outliers,
      total_outlier_percent
    ),
  n = Inf,
  width = Inf
)

cat("\nLOG2 TRANSFORMATION ASSESSMENT\n")

print(
  transformation_summary,
  n = Inf,
  width = Inf
)

cat("\nRELATIVE ISOFORM BALANCE\n")

print(
  balance_summary,
  n = Inf,
  width = Inf
)

cat("\nISOFORM CORRELATION ASSESSMENT\n")

print(
  correlation_summary,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE-STRATIFIED EXPRESSION\n")

print(
  genotype_expression_summary |>
    select(
      group,
      k897t_genotype,
      variable,
      n_available,
      median,
      q1,
      q3
    ),
  n = Inf,
  width = Inf
)

cat("\nREPEATED EXPRESSION PROFILE SCREENING\n")

print(
  expression_repetition_summary,
  n = Inf,
  width = Inf
)

cat("\nEXPRESSION MODELING READINESS\n")

print(
  readiness_summary,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE-SPECIFIC MODELING READINESS\n")

print(
  genotype_readiness_summary,
  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")

cat("- Original relative expression values were preserved.\n")
cat("- Only positive finite values were log2 transformed.\n")
cat("- No pseudocounts were added.\n")
cat("- No missing values were imputed.\n")
cat("- No outliers were automatically excluded.\n")
cat("- No original records were removed.\n")
cat("- Skewness and kurtosis use moment-based estimates.\n")
cat("- Shapiro-Wilk results are exploratory QC diagnostics.\n")
cat("- Expression ratios are exploratory relative contrasts.\n")
cat("- Isoform fractions were not calculated.\n")
cat("- Absolute transcript stoichiometry was not inferred.\n")
cat("- Myocardial expression was not inferred.\n")
cat("- Correlations are descriptive.\n")
cat("- No genotype-expression association tests were fitted.\n")
cat("- Repeated expression values do not prove duplication.\n")
cat("- Model readiness indicates availability, not validity.\n")
cat("- Participant independence remains unverified.\n")
cat("- Genotyping reliability requires further assessment.\n")
cat("- Record-level outputs are confidential.\n")

cat("\nEXPRESSION QUALITY CONTROL: PASS\n")

# ============================================================
# End of script
# ============================================================
