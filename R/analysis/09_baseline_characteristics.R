
# ============================================================
# Project: hERG-CAD-Repolarization
# Work package: WP3.1
# Script: 09_baseline_characteristics.R
# Purpose: Clinical baseline characteristics, effect sizes,
#          multiple testing and QC sensitivity analysis
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

input_file <- "data/processed/herg_cad_clean.rds"
output_dir <- "results/statistics/baseline"

BOOTSTRAP_B <- 2000L
CONF_LEVEL <- 0.95

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(input_file))

data <- as_tibble(readRDS(input_file))

variable_spec <- tribble(
  ~variable, ~label, ~category, ~digits, ~test_enabled,

  "age_years",
  "Age (years)",
  "Demographic", 1L, TRUE,

  "weight_kg",
  "Weight (kg)",
  "Anthropometric", 1L, TRUE,

  "height_cm",
  "Height (cm)",
  "Anthropometric", 1L, TRUE,

  "bmi_kg_m2",
  "BMI (kg/m2)",
  "Anthropometric", 2L, TRUE,

  "total_cholesterol_mg_dl",
  "Total cholesterol (mg/dL)",
  "Lipid profile", 1L, TRUE,

  "hdl_mg_dl",
  "HDL-C (mg/dL)",
  "Lipid profile", 1L, TRUE,

  "ldl_mg_dl",
  "LDL-C (mg/dL)",
  "Lipid profile", 1L, TRUE,

  "triglycerides_mg_dl",
  "Triglycerides (mg/dL)",
  "Lipid profile", 1L, TRUE,

  "hba1c_percent",
  "HbA1c (%)",
  "Glycemic profile", 2L, TRUE,

  "glucose_mg_dl",
  "Glucose (mg/dL)",
  "Glycemic profile", 1L, TRUE,

  "alt_u_l",
  "ALT (U/L)",
  "Liver enzymes", 1L, TRUE,

  "ast_u_l",
  "AST (U/L)",
  "Liver enzymes", 1L, TRUE,

  "qt_ms",
  "QT interval (ms)",
  "Electrocardiographic", 1L, FALSE,

  "qtc_recorded_ms",
  "Recorded QTc (ms)",
  "Electrocardiographic", 1L, FALSE,

  "heart_rate_bpm",
  "Heart rate (bpm)",
  "Electrocardiographic", 1L, FALSE
)

required_variables <- c(
  "record_id",
  "group",
  "sex",
  variable_spec$variable
)

stopifnot(
  all(required_variables %in% names(data)),
  nrow(data) == 130L,
  anyDuplicated(data$record_id) == 0L,
  !anyNA(data$group),
  sum(data$group == "CAD") == 58L,
  sum(data$group == "Control") == 72L,
  all(
    is.na(data$sex) |
      data$sex %in% c("Female", "Male")
  ),
  all(
    vapply(
      data[variable_spec$variable],
      is.numeric,
      logical(1)
    )
  )
)

# ------------------------------------------------------------
# 2. Analytical datasets
# ------------------------------------------------------------

study_groups <- c("CAD", "Control")

analysis_scopes <- list(
  Overall = data,
  CAD = filter(data, group == "CAD"),
  Control = filter(data, group == "Control")
)

finite_values <- function(x) {
  x[is.finite(x)]
}

# ------------------------------------------------------------
# 3. Descriptive statistics
# ------------------------------------------------------------

describe_continuous <- function(x) {

  z <- finite_values(x)

  n_total <- length(x)
  n_valid <- length(z)

  qs <- if (n_valid > 0L) {
    quantile(
      z,
      probs = c(0.25, 0.50, 0.75),
      names = FALSE,
      type = 7
    )
  } else {
    rep(NA_real_, 3L)
  }

  tibble(
    n_total = n_total,

    n_available = n_valid,

    n_missing = n_total - n_valid,

    missing_percent = if (n_total > 0L) {
      100 * (n_total - n_valid) / n_total
    } else {
      NA_real_
    },

    mean = if (n_valid > 0L) {
      mean(z)
    } else {
      NA_real_
    },

    sd = if (n_valid > 1L) {
      sd(z)
    } else {
      NA_real_
    },

    median = qs[2],

    q1 = qs[1],

    q3 = qs[3],

    iqr = qs[3] - qs[1],

    minimum = if (n_valid > 0L) {
      min(z)
    } else {
      NA_real_
    },

    maximum = if (n_valid > 0L) {
      max(z)
    } else {
      NA_real_
    }
  )
}

continuous_statistics <- bind_rows(
  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(
        lapply(
          variable_spec$variable,
          function(variable) {

            describe_continuous(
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
    variable_spec,
    by = "variable"
  )

# ------------------------------------------------------------
# 4. Rank-biserial correlation
# ------------------------------------------------------------

# Positive values:
# CAD tends to have higher measurements.
#
# Negative values:
# Control tends to have higher measurements.
#
# Ties contribute equally to either direction.

rank_biserial <- function(x, y) {

  x <- finite_values(x)
  y <- finite_values(y)

  nx <- length(x)
  ny <- length(y)

  if (nx == 0L || ny == 0L) {
    return(NA_real_)
  }

  ranks <- rank(
    c(x, y),
    ties.method = "average"
  )

  u <- sum(ranks[seq_len(nx)]) -
    nx * (nx + 1) / 2

  2 * u / (nx * ny) - 1
}

# ------------------------------------------------------------
# 5. Standardized mean difference
# ------------------------------------------------------------

standardized_mean_difference <- function(x, y) {

  x <- finite_values(x)
  y <- finite_values(y)

  if (
    length(x) < 2L ||
    length(y) < 2L
  ) {
    return(NA_real_)
  }

  denominator <- sqrt(
    (var(x) + var(y)) / 2
  )

  if (
    !is.finite(denominator) ||
    denominator <= 0
  ) {
    return(NA_real_)
  }

  (mean(x) - mean(y)) / denominator
}

# ------------------------------------------------------------
# 6. Bootstrap confidence intervals
# ------------------------------------------------------------

# Stratified resampling within each study group.
# Sample independence follows investigator confirmation.
# Repeated-profile sensitivity analyses remain planned.

bootstrap_rank_ci <- function(x, y, B = BOOTSTRAP_B) {

  x <- finite_values(x)
  y <- finite_values(y)

  nx <- length(x)
  ny <- length(y)

  if (
    nx < 2L ||
    ny < 2L ||
    B < 2L
  ) {
    return(c(NA_real_, NA_real_))
  }

  estimates <- replicate(
    B,
    {

      xb <- x[
        sample.int(
          nx,
          size = nx,
          replace = TRUE
        )
      ]

      yb <- y[
        sample.int(
          ny,
          size = ny,
          replace = TRUE
        )
      ]

      rank_biserial(xb, yb)
    }
  )

  alpha <- 1 - CONF_LEVEL

  as.numeric(
    quantile(
      estimates,
      probs = c(
        alpha / 2,
        1 - alpha / 2
      ),
      na.rm = TRUE,
      names = FALSE
    )
  )
}

# ------------------------------------------------------------
# 7. Continuous group comparisons
# ------------------------------------------------------------

compare_continuous <- function(
  x,
  y,
  test_enabled = TRUE,
  B = BOOTSTRAP_B
) {

  x <- finite_values(x)
  y <- finite_values(y)

  nx <- length(x)
  ny <- length(y)

  assessable <- (
    test_enabled &&
    nx >= 2L &&
    ny >= 2L
  )

  p_value <- NA_real_
  effect <- NA_real_
  smd <- NA_real_
  ci <- c(NA_real_, NA_real_)
  u_statistic <- NA_real_

  if (assessable) {

    effect <- rank_biserial(x, y)

    smd <- standardized_mean_difference(x, y)

    if (length(unique(c(x, y))) == 1L) {

      p_value <- 1
      u_statistic <- nx * ny / 2

    } else {

      test <- wilcox.test(
        x,
        y,
        alternative = "two.sided",
        exact = FALSE,
        correct = TRUE
      )

      p_value <- test$p.value

      u_statistic <- as.numeric(
        test$statistic
      )
    }

    ci <- bootstrap_rank_ci(
      x,
      y,
      B = B
    )
  }

  tibble(
    n_cad = nx,
    n_control = ny,

    median_cad = if (nx > 0L) {
      median(x)
    } else {
      NA_real_
    },

    median_control = if (ny > 0L) {
      median(y)
    } else {
      NA_real_
    },

    test = if (!test_enabled) {
      "Deferred to WP3.6"
    } else {
      "Wilcoxon rank-sum"
    },

    effect_measure = if (test_enabled) {
      "Rank-biserial correlation"
    } else {
      "Not estimated"
    },

    mann_whitney_u = u_statistic,

    effect_estimate = effect,

    ci_lower = ci[1],

    ci_upper = ci[2],

    standardized_mean_difference = smd,

    p_value = p_value
  )
}

continuous_comparisons <- bind_rows(
  lapply(
    seq_len(nrow(variable_spec)),
    function(i) {

      variable <- variable_spec$variable[i]

      compare_continuous(
        analysis_scopes$CAD[[variable]],
        analysis_scopes$Control[[variable]],
        test_enabled = variable_spec$test_enabled[i]
      ) |>
        mutate(
          variable = variable,
          .before = 1
        )
    }
  )
) |>
  left_join(
    variable_spec,
    by = "variable"
  )

# ------------------------------------------------------------
# 8. Sex distribution
# ------------------------------------------------------------

sex_distribution <- bind_rows(
  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      counts <- as.integer(
        table(
          factor(
            dataset$sex,
            levels = c("Female", "Male")
          )
        )
      )

      total_n <- nrow(dataset)
      valid_n <- sum(counts)
      missing_n <- total_n - valid_n

      percentages <- if (valid_n > 0L) {
        100 * counts / valid_n
      } else {
        rep(NA_real_, length(counts))
      }

      tibble(
        scope = scope_name,

        sex = c("Female", "Male"),

        n_total = total_n,

        n_available = valid_n,

        n_missing = missing_n,

        count = counts,

        percentage = percentages
      )
    }
  )
)

sex_table <- table(
  factor(
    data$group,
    levels = study_groups
  ),
  factor(
    data$sex,
    levels = c("Female", "Male")
  )
)

stopifnot(
  all(rowSums(sex_table) > 0L),
  all(colSums(sex_table) > 0L)
)

sex_test <- fisher.test(
  sex_table,
  alternative = "two.sided",
  conf.level = CONF_LEVEL
)

sex_comparison <- tibble(
  variable = "sex",

  label = "Sex",

  category = "Demographic",

  test = "Fisher's exact test",

  n_cad = sum(sex_table["CAD", ]),

  n_control = sum(sex_table["Control", ]),

  effect_measure =
    "Female-to-male odds ratio: CAD vs Control",

  effect_estimate = as.numeric(
    sex_test$estimate
  ),

  ci_lower = as.numeric(
    sex_test$conf.int[1]
  ),

  ci_upper = as.numeric(
    sex_test$conf.int[2]
  ),

  standardized_mean_difference =
    standardized_mean_difference(
      as.numeric(
        analysis_scopes$CAD$sex == "Female"
      ),
      as.numeric(
        analysis_scopes$Control$sex == "Female"
      )
    ),

  p_value = sex_test$p.value
)

# ------------------------------------------------------------
# 9. Multiple testing correction
# ------------------------------------------------------------

# One exploratory testing family:
# 12 continuous non-ECG variables and sex.
#
# ECG outcomes are intentionally excluded.

group_comparisons <- bind_rows(

  continuous_comparisons |>
    select(
      variable,
      label,
      category,
      test,
      n_cad,
      n_control,
      effect_measure,
      effect_estimate,
      ci_lower,
      ci_upper,
      standardized_mean_difference,
      p_value
    ),

  sex_comparison
)

group_comparisons$p_fdr <- NA_real_

valid_tests <- which(
  is.finite(group_comparisons$p_value)
)

group_comparisons$p_fdr[valid_tests] <-
  p.adjust(
    group_comparisons$p_value[valid_tests],
    method = "BH"
  )

group_comparisons <- group_comparisons |>
  mutate(
    inference_status = if_else(
      is.finite(p_value),

      paste(
        "Exploratory;",
        "investigator-reported independence"
      ),

      "Descriptive only"
    )
  )

# ------------------------------------------------------------
# 10. Clinical QC sensitivity analysis
# ------------------------------------------------------------

# Known HbA1c flag:
# CAD measurement recorded as 60%.
#
# Known lipid flag:
# HDL-C + LDL-C > total cholesterol + 1 mg/dL.
#
# These flags are not proof of measurement error.
# No source values are modified.

hba1c_flag <- (
  data$group == "CAD" &
    is.finite(data$hba1c_percent) &
    abs(data$hba1c_percent - 60) < 1e-8
)

lipid_comparable <- (
  is.finite(data$total_cholesterol_mg_dl) &
    is.finite(data$hdl_mg_dl) &
    is.finite(data$ldl_mg_dl)
)

lipid_flag <- (
  lipid_comparable &
    (
      data$hdl_mg_dl +
        data$ldl_mg_dl >
        data$total_cholesterol_mg_dl + 1
    )
)

stopifnot(
  !anyNA(hba1c_flag),
  !anyNA(lipid_flag)
)

qc_flag_summary <- tibble(
  group = study_groups,

  hba1c_flagged = vapply(
    study_groups,
    function(g) {
      sum(hba1c_flag & data$group == g)
    },
    integer(1)
  ),

  lipid_profiles_comparable = vapply(
    study_groups,
    function(g) {
      sum(lipid_comparable & data$group == g)
    },
    integer(1)
  ),

  lipid_profiles_flagged = vapply(
    study_groups,
    function(g) {
      sum(lipid_flag & data$group == g)
    },
    integer(1)
  )
)

# Only the implicated measurements are excluded
# from the corresponding sensitivity analysis.
#
# Triglycerides and other variables remain unchanged.

sensitivity_variables <- c(
  "hba1c_percent",
  "total_cholesterol_mg_dl",
  "hdl_mg_dl",
  "ldl_mg_dl"
)

clinical_sensitivity <- bind_rows(
  lapply(
    sensitivity_variables,
    function(variable) {

      flag <- if (variable == "hba1c_percent") {
        hba1c_flag
      } else {
        lipid_flag
      }

      x <- data[[variable]]

      primary <- compare_continuous(
        x[data$group == "CAD"],
        x[data$group == "Control"],
        B = 0L
      )

      sensitivity <- compare_continuous(
        x[data$group == "CAD" & !flag],
        x[data$group == "Control" & !flag],
        B = 0L
      )

      tibble(
        variable = variable,

        primary_n_cad = primary$n_cad,
        primary_n_control = primary$n_control,

        sensitivity_n_cad = sensitivity$n_cad,
        sensitivity_n_control = sensitivity$n_control,

        excluded_measurements_cad =
          primary$n_cad - sensitivity$n_cad,

        excluded_measurements_control =
          primary$n_control - sensitivity$n_control,

        primary_median_cad =
          primary$median_cad,

        primary_median_control =
          primary$median_control,

        sensitivity_median_cad =
          sensitivity$median_cad,

        sensitivity_median_control =
          sensitivity$median_control,

        primary_rank_biserial =
          primary$effect_estimate,

        sensitivity_rank_biserial =
          sensitivity$effect_estimate,

        primary_smd =
          primary$standardized_mean_difference,

        sensitivity_smd =
          sensitivity$standardized_mean_difference,

        primary_p_nominal =
          primary$p_value,

        sensitivity_p_nominal =
          sensitivity$p_value
      )
    }
  )
) |>
  left_join(
    variable_spec |>
      select(variable, label),
    by = "variable"
  ) |>
  mutate(
    interpretation =
      "Sensitivity analysis; source measurements preserved"
  )

# ------------------------------------------------------------
# 11. Manuscript-ready Table 1
# ------------------------------------------------------------

format_mean_sd <- function(m, s, digits) {

  if (!is.finite(m)) return("NA")

  if (!is.finite(s)) {
    return(
      sprintf(
        "%.*f (SD unavailable)",
        digits,
        m
      )
    )
  }

  sprintf(
    "%.*f +/- %.*f",
    digits, m,
    digits, s
  )
}

format_median_iqr <- function(m, q1, q3, digits) {

  if (!all(is.finite(c(m, q1, q3)))) {
    return("NA")
  }

  sprintf(
    "%.*f [%.*f-%.*f]",
    digits, m,
    digits, q1,
    digits, q3
  )
}

format_p <- function(p) {

  if (!is.finite(p)) return("Not tested")

  if (p < 0.001) return("<0.001")

  sprintf("%.3f", p)
}

format_effect <- function(effect, lower, upper) {

  if (is.na(effect)) return("NA")

  sprintf(
    "%.3f [%.3f, %.3f]",
    effect,
    lower,
    upper
  )
}

table1_continuous <- bind_rows(
  lapply(
    seq_len(nrow(variable_spec)),
    function(i) {

      variable <- variable_spec$variable[i]
      digits <- variable_spec$digits[i]

      cad <- continuous_statistics |>
        filter(
          scope == "CAD",
          .data$variable == .env$variable
        )

      control <- continuous_statistics |>
        filter(
          scope == "Control",
          .data$variable == .env$variable
        )

      comparison <- group_comparisons |>
        filter(
          .data$variable == .env$variable
        )

      stopifnot(
        nrow(cad) == 1L,
        nrow(control) == 1L,
        nrow(comparison) == 1L
      )

      tibble(
        category = variable_spec$category[i],

        variable = variable_spec$label[i],

        CAD_n = cad$n_available,

        CAD_missing = cad$n_missing,

        CAD_mean_SD = format_mean_sd(
          cad$mean,
          cad$sd,
          digits
        ),

        CAD_median_IQR = format_median_iqr(
          cad$median,
          cad$q1,
          cad$q3,
          digits
        ),

        Control_n = control$n_available,

        Control_missing = control$n_missing,

        Control_mean_SD = format_mean_sd(
          control$mean,
          control$sd,
          digits
        ),

        Control_median_IQR = format_median_iqr(
          control$median,
          control$q1,
          control$q3,
          digits
        ),

        effect_type = comparison$effect_measure,

        effect_95CI = format_effect(
          comparison$effect_estimate,
          comparison$ci_lower,
          comparison$ci_upper
        ),

        SMD = comparison$standardized_mean_difference,

        p_value = format_p(
          comparison$p_value
        ),

        p_FDR = format_p(
          comparison$p_fdr
        )
      )
    }
  )
)

# Sex appears as two descriptive rows.
# Fisher's exact test and its effect estimate
# appear once, on the Female row.

sex_result <- group_comparisons |>
  filter(variable == "sex")

table1_sex <- bind_rows(
  lapply(
    c("Female", "Male"),
    function(selected_sex) {

      cad <- sex_distribution |>
        filter(
          scope == "CAD",
          sex == selected_sex
        )

      control <- sex_distribution |>
        filter(
          scope == "Control",
          sex == selected_sex
        )

      show_test <- selected_sex == "Female"

      tibble(
        category = "Demographic",

        variable = paste(
          "Sex:",
          selected_sex
        ),

        CAD_n = cad$n_available,

        CAD_missing = cad$n_missing,

        CAD_mean_SD = "",

        CAD_median_IQR = sprintf(
          "%d (%.1f%%)",
          cad$count,
          cad$percentage
        ),

        Control_n = control$n_available,

        Control_missing = control$n_missing,

        Control_mean_SD = "",

        Control_median_IQR = sprintf(
          "%d (%.1f%%)",
          control$count,
          control$percentage
        ),

        effect_type = if (show_test) {
          sex_result$effect_measure
        } else {
          ""
        },

        effect_95CI = if (show_test) {
          format_effect(
            sex_result$effect_estimate,
            sex_result$ci_lower,
            sex_result$ci_upper
          )
        } else {
          ""
        },

        SMD = if (show_test) {
          sex_result$standardized_mean_difference
        } else {
          NA_real_
        },

        p_value = if (show_test) {
          format_p(sex_result$p_value)
        } else {
          ""
        },

        p_FDR = if (show_test) {
          format_p(sex_result$p_fdr)
        } else {
          ""
        }
      )
    }
  )
)

table1 <- bind_rows(
  table1_continuous |>
    filter(variable == "Age (years)"),

  table1_sex,

  table1_continuous |>
    filter(variable != "Age (years)")
)

# ------------------------------------------------------------
# 12. Validation checks
# ------------------------------------------------------------

stopifnot(

  nrow(continuous_statistics) ==
    nrow(variable_spec) * 3L,

  nrow(group_comparisons) ==
    nrow(variable_spec) + 1L,

  nrow(table1) ==
    nrow(variable_spec) + 2L,

  all(
    continuous_statistics$n_available +
      continuous_statistics$n_missing ==
      continuous_statistics$n_total
  ),

  all(
    group_comparisons$p_value[valid_tests] >= 0 &
    group_comparisons$p_value[valid_tests] <= 1
  ),

  all(
    group_comparisons$p_fdr[valid_tests] >= 0 &
    group_comparisons$p_fdr[valid_tests] <= 1
  ),

  all(
    is.na(
      group_comparisons$p_value[
        group_comparisons$category ==
          "Electrocardiographic"
      ]
    )
  ),

  identical(
    as_tibble(readRDS(input_file)),
    data
  )
)

continuous_effects <- group_comparisons |>
  filter(
    effect_measure ==
      "Rank-biserial correlation"
  )

stopifnot(
  all(
    is.na(continuous_effects$effect_estimate) |
    abs(continuous_effects$effect_estimate) <= 1
  ),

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

# ------------------------------------------------------------
# 13. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  baseline_continuous_statistics =
    continuous_statistics,

  baseline_sex_distribution =
    sex_distribution,

  baseline_group_comparisons =
    group_comparisons,

  baseline_table1 =
    table1,

  baseline_clinical_sensitivity =
    clinical_sensitivity,

  baseline_qc_flags_summary =
    qc_flag_summary
)

for (table_name in names(output_tables)) {

  path <- file.path(
    output_dir,
    paste0(table_name, ".csv")
  )

  write.csv(
    output_tables[[table_name]],
    path,
    row.names = FALSE,
    na = ""
  )

  Sys.chmod(
    path,
    mode = "0600"
  )
}

# ------------------------------------------------------------
# 14. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.1: CLINICAL BASELINE CHARACTERISTICS\n")
cat("========================================\n")

cat("\nSTUDY GROUPS\n")
print(table(data$group))

cat("\nCONTINUOUS DESCRIPTIVE STATISTICS\n")

print(
  continuous_statistics |>
    filter(scope != "Overall") |>
    select(
      scope,
      label,
      n_available,
      n_missing,
      mean,
      sd,
      median,
      q1,
      q3
    ),
  n = Inf,
  width = Inf
)

cat("\nSEX DISTRIBUTION\n")
print(sex_distribution, n = Inf, width = Inf)

cat("\nGROUP COMPARISONS\n")

print(
  group_comparisons |>
    select(
      label,
      n_cad,
      n_control,
      effect_measure,
      effect_estimate,
      ci_lower,
      ci_upper,
      standardized_mean_difference,
      p_value,
      p_fdr
    ),
  n = Inf,
  width = Inf
)

cat(
  "\nNumber of exploratory tests:",
  length(valid_tests),
  "\n"
)

cat(
  "Bootstrap replicates:",
  BOOTSTRAP_B,
  "\n"
)

cat("\nCLINICAL QC FLAGS\n")

print(
  qc_flag_summary,
  n = Inf,
  width = Inf
)

cat("\nCLINICAL SENSITIVITY ANALYSIS\n")

print(
  clinical_sensitivity,
  n = Inf,
  width = Inf
)

cat("\nMANUSCRIPT TABLE 1\n")

print(
  table1,
  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

cat("- All original records were retained.\n")
cat("- Participant independence was investigator-reported.\n")
cat("- Missing values were not imputed.\n")
cat("- Available-case analysis was performed per variable.\n")
cat("- Continuous group comparisons used rank-sum tests.\n")
cat("- Positive rank-biserial effects indicate higher CAD ranks.\n")
cat("- Effect confidence intervals used stratified bootstrap.\n")
cat("- Confidence intervals are nominal, not multiplicity-adjusted.\n")
cat("- Sex comparison used Fisher's exact test.\n")
cat("- BH adjustment was applied across baseline tests.\n")
cat("- ECG hypothesis tests were deferred to WP3.6.\n")
cat("- Clinical sensitivity analyses were measurement-specific.\n")
cat("- Sensitivity p-values are nominal and exploratory.\n")
cat("- No original measurements were modified.\n")
cat("- No participant-level results were exported.\n")

cat("\nBASELINE CHARACTERISTICS: PASS\n")

# ============================================================
# End of script
# ============================================================
