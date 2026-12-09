
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.7: Molecular-clinical associations
#
# Independent cohort: n = 130
# ECG-available individuals: n = 102
#
# Primary outcome: recorded QTc
# Secondary outcomes: QT interval and heart rate
# Sensitivity outcomes: alternative QTc corrections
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

ecg_file <- "results/qc/ecg_derived_PRIVATE.rds"

output_dir <- "results/statistics/molecular_clinical"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

N_FULL <- 130L
N_ECG <- 102L

GROUPS <- c("Control", "CAD")

stopifnot(
  file.exists(input_file),
  file.exists(ecg_file)
)

source_data <- as_tibble(readRDS(input_file))
ecg_source <- as_tibble(readRDS(ecg_file))

original_variables <- c(
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

derived_variables <- c(
  "qtc_bazett_ms",
  "qtc_fridericia_ms",
  "qtc_framingham_ms",
  "qtc_hodges_ms"
)

required_variables <- c(
  "record_id",
  "group",
  "age_years",
  "sex",
  "herg1a_expression",
  "herg1b_expression",
  original_variables
)

stopifnot(
  all(
    required_variables %in% names(source_data)
  ),

  all(
    c(
      "record_id",
      "group",
      "age_years",
      "sex",
      original_variables,
      derived_variables
    ) %in% names(ecg_source)
  ),

  nrow(source_data) == N_FULL,
  nrow(ecg_source) == N_FULL,

  !anyNA(source_data$record_id),
  !anyNA(ecg_source$record_id),

  anyDuplicated(source_data$record_id) == 0L,
  anyDuplicated(ecg_source$record_id) == 0L,

  setequal(
    source_data$record_id,
    ecg_source$record_id
  )
)

# ------------------------------------------------------------
# 2. Align source datasets
# ------------------------------------------------------------

ecg_aligned <- ecg_source[
  match(
    source_data$record_id,
    ecg_source$record_id
  ),
]

stopifnot(
  identical(
    as.character(source_data$record_id),
    as.character(ecg_aligned$record_id)
  )
)

for (v in c("group", "sex")) {

  stopifnot(
    identical(
      as.character(source_data[[v]]),
      as.character(ecg_aligned[[v]])
    )
  )
}

for (v in c("age_years", original_variables)) {

  stopifnot(
    isTRUE(
      all.equal(
        as.numeric(source_data[[v]]),
        as.numeric(ecg_aligned[[v]]),
        tolerance = 1e-10
      )
    )
  )
}

stopifnot(
  all(is.finite(source_data$herg1a_expression)),
  all(is.finite(source_data$herg1b_expression)),
  all(source_data$herg1a_expression > 0),
  all(source_data$herg1b_expression > 0)
)

# ------------------------------------------------------------
# 3. Molecular variables and ECG availability
# ------------------------------------------------------------

full_data <- bind_cols(
  source_data,

  ecg_aligned |>
    select(all_of(derived_variables))

) |>

  mutate(

    group = factor(
      group,
      levels = GROUPS
    ),

    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),

    herg1a_log2 =
      log2(herg1a_expression),

    herg1b_log2 =
      log2(herg1b_expression),

    isoform_balance =
      herg1b_log2 - herg1a_log2,

    ecg_available =
      is.finite(qt_ms) &
      is.finite(qtc_recorded_ms) &
      is.finite(heart_rate_bpm)
  )

stopifnot(

  !anyNA(full_data$group),
  !anyNA(full_data$sex),

  all(is.finite(full_data$age_years)),

  all(is.finite(full_data$herg1a_log2)),
  all(is.finite(full_data$herg1b_log2)),
  all(is.finite(full_data$isoform_balance)),

  sum(full_data$group == "CAD") == 58L,
  sum(full_data$group == "Control") == 72L,

  sum(full_data$ecg_available) == N_ECG
)

# Confirm identical missingness patterns
# across original ECG measurements.

for (v in original_variables) {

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

    age_centered =
      age_years - mean(age_years),

    hr_centered =
      heart_rate_bpm - mean(heart_rate_bpm),

    rr_estimated_s =
      60 / heart_rate_bpm
  )

stopifnot(
  nrow(dat) == N_ECG,

  sum(dat$group == "CAD") == 58L,
  sum(dat$group == "Control") == 44L,

  all(
    vapply(
      dat[c(original_variables, derived_variables)],
      function(x) {
        all(is.finite(x) & x > 0)
      },
      logical(1)
    )
  )
)

# ------------------------------------------------------------
# 4. Verify alternative QT correction formulas
# ------------------------------------------------------------

formula_errors <- c(

  Bazett = max(abs(
    dat$qtc_bazett_ms -
      dat$qt_ms / sqrt(dat$rr_estimated_s)
  )),

  Fridericia = max(abs(
    dat$qtc_fridericia_ms -
      dat$qt_ms / dat$rr_estimated_s^(1 / 3)
  )),

  Framingham = max(abs(
    dat$qtc_framingham_ms -
      (
        dat$qt_ms +
          154 * (1 - dat$rr_estimated_s)
      )
  )),

  Hodges = max(abs(
    dat$qtc_hodges_ms -
      (
        dat$qt_ms +
          1.75 * (dat$heart_rate_bpm - 60)
      )
  ))
)

stopifnot(
  all(formula_errors < 1e-8)
)

cat("\nSOURCE DATA ALIGNMENT: PASS\n")
cat("MOLECULAR VARIABLE VALIDATION: PASS\n")
cat("QT CORRECTION FORMULAS: PASS\n")

cat("\nFULL COHORT:", nrow(full_data), "\n")
cat("ECG-AVAILABLE COHORT:", nrow(dat), "\n")

# ------------------------------------------------------------
# 5. Predictor and phenotype specifications
# ------------------------------------------------------------

molecular_spec <- tibble(

  molecular_variable = c(
    "hERG1a",
    "hERG1b",
    "Relative isoform balance"
  ),

  variable = c(
    "herg1a_log2",
    "herg1b_log2",
    "isoform_balance"
  ),

  predictor_unit = c(
    "Per doubling of hERG1a expression",
    "Per doubling of hERG1b expression",
    "Per doubling of relative hERG1b/hERG1a ratio"
  )
)

phenotype_spec <- tibble(

  phenotype = c(
    "Recorded QTc",
    "QT interval",
    "Heart rate",
    "Bazett QTc",
    "Fridericia QTc",
    "Framingham QTc",
    "Hodges QTc"
  ),

  variable = c(
    "qtc_recorded_ms",
    "qt_ms",
    "heart_rate_bpm",
    derived_variables
  ),

  unit = c(
    "ms", "ms", "bpm", rep("ms", 4)
  ),

  role = c(
    "Primary",
    "Secondary",
    "Secondary",
    rep("Sensitivity", 4)
  )
)

# ------------------------------------------------------------
# 6. ECG availability summary
# ------------------------------------------------------------

availability_results <- full_data |>

  group_by(group) |>

  summarise(

    n_total = n(),

    n_available = sum(ecg_available),

    n_missing = sum(!ecg_available),

    available_percent =
      100 * n_available / n_total,

    .groups = "drop"
  )

stopifnot(
  sum(availability_results$n_total) == N_FULL,
  sum(availability_results$n_available) == N_ECG,
  sum(availability_results$n_missing) == 28L
)

# ------------------------------------------------------------
# 7. Molecular distribution summaries
# ------------------------------------------------------------

# These are descriptive summaries of individuals
# with available ECG measurements.
# No separate group-specific models are fitted.

distribution_results <- bind_rows(

  lapply(

    seq_len(nrow(molecular_spec)),

    function(i) {

      vn <- molecular_spec$variable[i]

      dat |>

        mutate(value = .data[[vn]]) |>

        group_by(group) |>

        summarise(

          n = n(),

          mean_log2 = mean(value),

          sd_log2 = sd(value),

          median_log2 = median(value),

          q1_log2 =
            quantile(value, 0.25, names = FALSE),

          q3_log2 =
            quantile(value, 0.75, names = FALSE),

          iqr_log2 = IQR(value),

          minimum_log2 = min(value),

          maximum_log2 = max(value),

          geometric_mean = 2^mean(value),

          n_unique_values = n_distinct(value),

          .groups = "drop"
        ) |>

        mutate(
          molecular_variable =
            molecular_spec$molecular_variable[i],

          .before = 1
        )
    }
  )
)

stopifnot(
  nrow(distribution_results) == 6L
)

# ------------------------------------------------------------
# 8. Pearson and Spearman correlations
# ------------------------------------------------------------

correlation_list <- list()

for (i in seq_len(nrow(molecular_spec))) {

  for (j in seq_len(nrow(phenotype_spec))) {

    predictor <- molecular_spec$variable[i]
    outcome <- phenotype_spec$variable[j]

    x <- dat[[predictor]]
    y <- dat[[outcome]]

    stopifnot(
      length(x) == N_ECG,
      length(y) == N_ECG,
      all(is.finite(x)),
      all(is.finite(y)),
      sd(x) > 0,
      sd(y) > 0
    )

    for (method in c("Pearson", "Spearman")) {

      test <- if (method == "Pearson") {

        cor.test(
          x,
          y,
          method = "pearson",
          conf.level = 0.95
        )

      } else {

        cor.test(
          x,
          y,
          method = "spearman",
          exact = FALSE
        )
      }

      ci <- if (is.null(test$conf.int)) {

        c(NA_real_, NA_real_)

      } else {

        as.numeric(test$conf.int)
      }

      key <- paste(i, j, method, sep = "_")

      correlation_list[[key]] <- tibble(

        molecular_variable =
          molecular_spec$molecular_variable[i],

        phenotype =
          phenotype_spec$phenotype[j],

        role =
          phenotype_spec$role[j],

        method = method,

        n = length(x),

        correlation =
          unname(test$estimate),

        ci_lower = ci[1],

        ci_upper = ci[2],

        statistic =
          unname(test$statistic),

        p_value =
          test$p.value,

        n_unique_predictor =
          length(unique(x)),

        n_unique_outcome =
          length(unique(y)),

        tied_predictor_values =
          length(x) - length(unique(x)),

        tied_outcome_values =
          length(y) - length(unique(y)),

        inference_method =
          if (method == "Pearson") {

            "Pearson correlation t-test"

          } else {

            "Asymptotic Spearman test with ties"
          },

        test_family = paste(

          method,

          phenotype_spec$role[j],

          "correlations"
        )
      )
    }
  }
}

correlation_results <- bind_rows(
  correlation_list
)

stopifnot(
  nrow(correlation_results) == 42L,
  all(correlation_results$n == N_ECG)
)

cat("\nCORRELATION ANALYSES: PASS\n")

# ------------------------------------------------------------
# 9. HC3 robust covariance
# ------------------------------------------------------------

vcov_hc3 <- function(fit) {

  X <- model.matrix(fit)
  e <- residuals(fit)
  h <- hatvalues(fit)

  stopifnot(

    nobs(fit) == N_ECG,

    fit$rank == ncol(X),

    all(is.finite(e)),

    all(h < 1 - 1e-10)
  )

  bread <- solve(
    crossprod(X)
  )

  scores <- X * (
    e / (1 - h)
  )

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
    all(diag(V) >= -1e-10)
  )

  V
}

# ------------------------------------------------------------
# 10. Linear contrast helper
# ------------------------------------------------------------

unit_contrast <- function(fit, term) {

  beta <- coef(fit)

  stopifnot(
    term %in% names(beta)
  )

  L <- setNames(
    numeric(length(beta)),
    names(beta)
  )

  L[term] <- 1

  L
}

estimate_contrast <- function(fit, V, L) {

  beta <- coef(fit)

  stopifnot(
    length(L) == length(beta)
  )

  L <- as.numeric(L)

  estimate <- sum(L * beta)

  variance <- as.numeric(
    crossprod(L, V %*% L)
  )

  stopifnot(
    is.finite(variance),
    variance >= -1e-10
  )

  se <- sqrt(max(variance, 0))

  df <- df.residual(fit)

  critical <- qt(0.975, df)

  t_value <- if (se > 0) {

    estimate / se

  } else {

    NA_real_
  }

  p <- if (is.finite(t_value)) {

    2 * pt(
      abs(t_value),
      df,
      lower.tail = FALSE
    )

  } else {

    NA_real_
  }

  tibble(

    n = nobs(fit),

    estimate = estimate,

    robust_se = se,

    ci_lower = if (se > 0) {
      estimate - critical * se
    } else {
      NA_real_
    },

    ci_upper = if (se > 0) {
      estimate + critical * se
    } else {
      NA_real_
    },

    t_statistic = t_value,

    inference_df = df,

    p_value = p,

    variance_estimator = "HC3",

    inference_status = if (se > 0) {

      "Estimable"

    } else {

      "Zero estimated contrast variance"
    }
  )
}

# ------------------------------------------------------------
# 11. Model diagnostics and partial R-squared
# ------------------------------------------------------------

model_diagnostics <- function(
  fit,
  reduced_fit,
  tested_term
) {

  N <- nobs(fit)
  P <- length(coef(fit))

  cook <- cooks.distance(fit)
  leverage <- hatvalues(fit)
  studentized <- rstudent(fit)

  rss_full <- deviance(fit)
  rss_reduced <- deviance(reduced_fit)

  stopifnot(
    nobs(reduced_fit) == N,
    rss_reduced > 0,
    rss_full <= rss_reduced + 1e-8
  )

  partial_r2 <- max(
    0,
    (rss_reduced - rss_full) / rss_reduced
  )

  shapiro_p <- if (
    length(unique(residuals(fit))) > 1L
  ) {

    shapiro.test(
      residuals(fit)
    )$p.value

  } else {

    NA_real_
  }

  tibble(

    n = N,

    n_parameters = P,

    residual_df =
      df.residual(fit),

    model_rank =
      fit$rank,

    r_squared =
      summary(fit)$r.squared,

    adjusted_r_squared =
      summary(fit)$adj.r.squared,

    reduced_model_r_squared =
      summary(reduced_fit)$r.squared,

    incremental_r_squared =
      summary(fit)$r.squared -
      summary(reduced_fit)$r.squared,

    partial_r_squared =
      partial_r2,

    partial_r2_term =
      tested_term,

    residual_sd =
      sigma(fit),

    residual_shapiro_p =
      shapiro_p,

    maximum_cooks_distance =
      max(cook),

    cooks_reference =
      4 / N,

    n_cooks_flagged =
      sum(cook > 4 / N),

    maximum_leverage =
      max(leverage),

    leverage_reference =
      2 * P / N,

    n_high_leverage =
      sum(leverage > 2 * P / N),

    n_abs_studentized_above_3 =
      sum(
        abs(studentized) > 3,
        na.rm = TRUE
      ),

    maximum_absolute_studentized =
      max(
        abs(studentized),
        na.rm = TRUE
      ),

    AIC = AIC(fit),

    BIC = BIC(fit)
  )
}

# ------------------------------------------------------------
# 12. Prepare result containers
# ------------------------------------------------------------

effect_list <- list()
coefficient_list <- list()
diagnostic_list <- list()

# ------------------------------------------------------------
# 13. Fit molecular-clinical regression models
# ------------------------------------------------------------

for (i in seq_len(nrow(molecular_spec))) {

  molecular_name <-
    molecular_spec$molecular_variable[i]

  predictor_name <-
    molecular_spec$variable[i]

  predictor_unit <-
    molecular_spec$predictor_unit[i]

  for (j in seq_len(nrow(phenotype_spec))) {

    phenotype <-
      phenotype_spec$phenotype[j]

    outcome_name <-
      phenotype_spec$variable[j]

    unit <-
      phenotype_spec$unit[j]

    role <-
      phenotype_spec$role[j]

    model_data <- dat |>

      mutate(

        x = .data[[predictor_name]],

        y = .data[[outcome_name]]
      )

    stopifnot(
      nrow(model_data) == N_ECG,
      all(is.finite(model_data$x)),
      all(is.finite(model_data$y))
    )

    # --------------------------------------------------------
    # Full models
    # --------------------------------------------------------

    formulas <- list(

      E0 = y ~ x,

      E1 = y ~
        x + group + age_centered + sex,

      E2 = y ~
        x * group + age_centered + sex
    )

    # --------------------------------------------------------
    # Nested reference models for partial R-squared
    # --------------------------------------------------------

    reduced_formulas <- list(

      E0 = y ~ 1,

      E1 = y ~
        group + age_centered + sex,

      E2 = y ~
        x + group + age_centered + sex
    )

    # E3 is not fitted when HR is the outcome.

    if (outcome_name != "heart_rate_bpm") {

      formulas$E3 <- y ~
        x + group + age_centered + sex +
        hr_centered

      reduced_formulas$E3 <- y ~
        group + age_centered + sex +
        hr_centered
    }

    fits <- lapply(

      formulas,

      function(f) {

        lm(
          f,
          data = model_data,
          na.action = na.fail
        )
      }
    )

    for (model_name in names(fits)) {

      fit <- fits[[model_name]]

      key <- paste(
        i, j, model_name,
        sep = "_"
      )

      stopifnot(

        nobs(fit) == N_ECG,

        !anyNA(coef(fit)),

        fit$rank ==
          length(coef(fit))
      )

      V <- vcov_hc3(fit)

      # ------------------------------------------------------
      # 13a. Model diagnostics
      # ------------------------------------------------------

      reduced_fit <- if (model_name == "E2") {

        fits$E1

      } else {

        lm(
          reduced_formulas[[model_name]],
          data = model_data,
          na.action = na.fail
        )
      }

      tested_term <- if (model_name == "E2") {

        "Expression x CAD interaction"

      } else {

        "Molecular predictor"
      }

      diagnostic_list[[key]] <-

        model_diagnostics(

          fit,

          reduced_fit,

          tested_term

        ) |>

        mutate(

          molecular_variable =
            molecular_name,

          phenotype =
            phenotype,

          unit =
            unit,

          role =
            role,

          model =
            model_name,

          .before = 1
        )

      # ------------------------------------------------------
      # 13b. Complete regression coefficients
      # ------------------------------------------------------

      coefficient_list[[key]] <- bind_rows(

        lapply(

          names(coef(fit)),

          function(term_name) {

            L <- unit_contrast(
              fit,
              term_name
            )

            estimate_contrast(fit, V, L) |>

              mutate(

                molecular_variable =
                  molecular_name,

                phenotype =
                  phenotype,

                unit =
                  unit,

                role =
                  role,

                model =
                  model_name,

                term =
                  term_name,

                .before = 1
              )
          }
        )
      )

      # ------------------------------------------------------
      # 13c. Overall molecular associations
      # ------------------------------------------------------

      if (model_name %in% c("E0", "E1", "E3")) {

        L <- unit_contrast(
          fit,
          "x"
        )

        effect_list[[key]] <-

          estimate_contrast(fit, V, L) |>

          mutate(

            molecular_variable =
              molecular_name,

            phenotype =
              phenotype,

            unit =
              unit,

            role =
              role,

            model =
              model_name,

            scope = "Overall",

            scope_n = N_ECG,

            effect_type =
              "Molecular slope",

            predictor_unit =
              predictor_unit,

            test_family = paste(

              model_name,

              role,

              "overall slopes"
            ),

            analysis_role = case_when(

              model_name == "E1" &
                role == "Primary" ~
                "Primary molecular association",

              model_name == "E1" &
                role == "Secondary" ~
                "Secondary molecular association",

              model_name == "E0" ~
                "Unadjusted supportive analysis",

              model_name == "E3" ~
                "Heart-rate-conditional sensitivity",

              TRUE ~
                "Alternative QT correction sensitivity"
            ),

            .before = 1
          )
      }

      # ------------------------------------------------------
      # 13d. Expression-by-CAD interaction
      # ------------------------------------------------------

      if (model_name == "E2") {

        interaction_term <- intersect(

          c(
            "x:groupCAD",
            "groupCAD:x"
          ),

          names(coef(fit))
        )

        stopifnot(
          length(interaction_term) == 1L
        )

        L_control <- unit_contrast(
          fit,
          "x"
        )

        L_interaction <- unit_contrast(
          fit,
          interaction_term
        )

        L_cad <- L_control +
          L_interaction

        # Group-specific slopes are derived
        # from the full n = 102 interaction model.

        group_contrasts <- list(

          Control = L_control,

          CAD = L_cad
        )

        for (g in names(group_contrasts)) {

          effect_list[[

            paste(key, g, sep = "_")

          ]] <- estimate_contrast(

            fit,

            V,

            group_contrasts[[g]]

          ) |>

            mutate(

              molecular_variable =
                molecular_name,

              phenotype =
                phenotype,

              unit =
                unit,

              role =
                role,

              model = "E2",

              scope =
                g,

              scope_n =
                sum(model_data$group == g),

              effect_type =
                "Molecular slope",

              predictor_unit =
                predictor_unit,

              test_family = paste(

                "E2",

                role,

                "group-specific slopes"
              ),

              analysis_role =
                "Supportive group-specific association",

              .before = 1
            )
        }

        # Direct difference of molecular slopes:
        # CAD slope minus Control slope.

        effect_list[[

          paste(key, "interaction", sep = "_")

        ]] <- estimate_contrast(

          fit,

          V,

          L_interaction

        ) |>

          mutate(

            molecular_variable =
              molecular_name,

            phenotype =
              phenotype,

            unit =
              unit,

            role =
              role,

            model = "E2",

            scope =
              "CAD minus Control",

            scope_n =
              N_ECG,

            effect_type =
              "Difference of molecular slopes",

            predictor_unit =
              predictor_unit,

            test_family = paste(

              "E2",

              role,

              "interaction contrasts"
            ),

            analysis_role = if (role == "Primary") {

              "Primary effect-modification analysis"

            } else {

              "Supportive effect-modification analysis"
            },

            .before = 1
          )
      }

      cat(

        molecular_name,

        "|",

        phenotype,

        "|",

        model_name,

        ": MODEL PASS\n"
      )
    }
  }
}

# ------------------------------------------------------------
# 14. Assemble aggregate results
# ------------------------------------------------------------

effect_results <- bind_rows(
  effect_list
)

coefficient_results <- bind_rows(
  coefficient_list
)

diagnostic_results <- bind_rows(
  diagnostic_list
)

# ------------------------------------------------------------
# 15. Benjamini-Hochberg FDR correction
# ------------------------------------------------------------

# Correlation test families:
# Pearson and Spearman handled separately.
#
# Per correlation method:
# Primary outcomes:      3 tests
# Secondary outcomes:    6 tests
# Sensitivity outcomes: 12 tests
#
# Regression effects:
# E0, E1 and E3 handled separately.
# E2 interaction and group-specific slopes
# constitute separate hypothesis families.
#
# Both group-specific slope sets are adjusted
# jointly within their corresponding outcome role.

adjust_fdr <- function(d) {

  d |>

    group_by(test_family) |>

    mutate(

      p_fdr = p.adjust(

        p_value,

        method = "BH"
      ),

      n_tests_in_family = n(),

      n_estimable_tests =
        sum(is.finite(p_value))
    ) |>

    ungroup()
}

correlation_results <- adjust_fdr(
  correlation_results
)

effect_results <- adjust_fdr(
  effect_results
)

# Complete coefficient tables are retained for
# transparency. Their p-values are nominal.
# Formal molecular inference uses effect_results.

# ------------------------------------------------------------
# 16. Internal numerical validation
# ------------------------------------------------------------

stopifnot(

  nrow(correlation_results) == 42L,

  nrow(effect_results) == 123L,

  nrow(coefficient_results) == 381L,

  nrow(diagnostic_results) == 81L,

  all(correlation_results$n == N_ECG),

  all(effect_results$n == N_ECG),

  all(coefficient_results$n == N_ECG),

  all(diagnostic_results$n == N_ECG),

  all(
    abs(
      correlation_results$correlation
    ) <= 1 + 1e-10
  ),

  all(
    diagnostic_results$partial_r_squared >= 0 &
      diagnostic_results$partial_r_squared <= 1
  )
)

# Check confidence interval consistency.

valid_ci <- effect_results |>
  filter(inference_status == "Estimable")

stopifnot(

  all(
    valid_ci$ci_lower <=
      valid_ci$estimate
  ),

  all(
    valid_ci$ci_upper >=
      valid_ci$estimate
  ),

  all(
    valid_ci$p_fdr >= 0 &
      valid_ci$p_fdr <= 1
  )
)

# ------------------------------------------------------------
# 16a. Validate E0 slopes against Pearson correlations
#
# OLS simple-regression slope = r * SD(y) / SD(x)
# ------------------------------------------------------------

for (i in seq_len(nrow(molecular_spec))) {

  for (j in seq_len(nrow(phenotype_spec))) {

    mol <- molecular_spec$molecular_variable[i]
    ph <- phenotype_spec$phenotype[j]

    x <- dat[[molecular_spec$variable[i]]]
    y <- dat[[phenotype_spec$variable[j]]]

    pearson_r <- correlation_results |>

      filter(

        molecular_variable == mol,

        phenotype == ph,

        method == "Pearson"
      ) |>

      pull(correlation)

    e0_beta <- effect_results |>

      filter(

        molecular_variable == mol,

        phenotype == ph,

        model == "E0",

        scope == "Overall"
      ) |>

      pull(estimate)

    expected_beta <- pearson_r *
      sd(y) / sd(x)

    stopifnot(

      length(pearson_r) == 1L,

      length(e0_beta) == 1L,

      isTRUE(
        all.equal(
          e0_beta,
          expected_beta,
          tolerance = 1e-8
        )
      )
    )
  }
}

cat("\nCORRELATION-REGRESSION CONSISTENCY: PASS\n")

# ------------------------------------------------------------
# 16b. Validate direct interaction contrasts
# ------------------------------------------------------------

interaction_validation <- effect_results |>

  filter(model == "E2") |>

  select(

    molecular_variable,

    phenotype,

    scope,

    estimate
  ) |>

  pivot_wider(

    names_from = scope,

    values_from = estimate
  )

stopifnot(

  nrow(interaction_validation) == 21L,

  all(

    abs(

      interaction_validation$CAD -

        interaction_validation$Control -

        interaction_validation[[
          "CAD minus Control"
        ]]

    ) < 1e-8
  )
)

cat("INTERACTION CONTRAST VALIDATION: PASS\n")

# ------------------------------------------------------------
# 16c. Validate the deterministic isoform identity
#
# balance = log2(hERG1b) - log2(hERG1a)
# ------------------------------------------------------------

stopifnot(

  all(

    abs(

      dat$herg1b_log2 -

        dat$herg1a_log2 -

        dat$isoform_balance

    ) < 1e-10
  )
)

# Confirm that no original data were modified.

stopifnot(

  identical(

    as_tibble(readRDS(input_file)),

    source_data
  ),

  identical(

    as_tibble(readRDS(ecg_file)),

    ecg_source
  )
)

cat("ORIGINAL DATA INTEGRITY: PASS\n")
cat("NUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 17. Primary hypothesis summary
# ------------------------------------------------------------

primary_summary <- effect_results |>

  filter(

    phenotype == "Recorded QTc",

    model == "E1" |

      (
        model == "E2" &

          effect_type ==
            "Difference of molecular slopes"
      )
  ) |>

  select(

    molecular_variable,

    phenotype,

    model,

    scope,

    effect_type,

    predictor_unit,

    n,

    estimate,

    robust_se,

    ci_lower,

    ci_upper,

    p_value,

    p_fdr,

    analysis_role
  )

stopifnot(
  nrow(primary_summary) == 6L
)

# ------------------------------------------------------------
# 18. Recorded QTc analysis summary
# ------------------------------------------------------------

recorded_qtc_summary <- effect_results |>

  filter(
    phenotype == "Recorded QTc"
  ) |>

  select(

    molecular_variable,

    phenotype,

    model,

    scope,

    effect_type,

    n,

    scope_n,

    estimate,

    ci_lower,

    ci_upper,

    p_value,

    p_fdr,

    analysis_role
  )

stopifnot(
  nrow(recorded_qtc_summary) == 18L
)

# ------------------------------------------------------------
# 19. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  molecular_clinical_availability =
    availability_results,

  molecular_clinical_distribution =
    distribution_results,

  molecular_clinical_correlations =
    correlation_results,

  molecular_clinical_regression_effects =
    effect_results,

  molecular_clinical_coefficients =
    coefficient_results,

  molecular_clinical_diagnostics =
    diagnostic_results,

  molecular_clinical_primary_summary =
    primary_summary,

  molecular_clinical_recorded_qtc_summary =
    recorded_qtc_summary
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
# 20. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.7: MOLECULAR-CLINICAL ASSOCIATIONS\n")
cat("========================================\n")

cat("\nECG AVAILABILITY\n")

print(
  availability_results,
  n = Inf,
  width = Inf
)

cat("\nPRIMARY HYPOTHESES\n")

print(
  primary_summary,
  n = Inf,
  width = Inf
)

cat("\nRECORDED QTc CORRELATIONS\n")

print(

  correlation_results |>

    filter(
      phenotype == "Recorded QTc"
    ) |>

    select(

      molecular_variable,

      phenotype,

      method,

      n,

      correlation,

      ci_lower,

      ci_upper,

      p_value,

      p_fdr
    ),

  n = Inf,

  width = Inf
)

cat("\nRECORDED QTc REGRESSION EFFECTS\n")

print(

  recorded_qtc_summary,

  n = Inf,

  width = Inf
)

cat("\nADJUSTED MOLECULAR ASSOCIATIONS\n")

print(

  effect_results |>

    filter(model == "E1") |>

    select(

      molecular_variable,

      phenotype,

      unit,

      n,

      estimate,

      ci_lower,

      ci_upper,

      p_value,

      p_fdr
    ),

  n = Inf,

  width = Inf
)

cat("\nDIRECT EXPRESSION x CAD INTERACTIONS\n")

print(

  effect_results |>

    filter(

      model == "E2",

      effect_type ==
        "Difference of molecular slopes"
    ) |>

    select(

      molecular_variable,

      phenotype,

      n,

      estimate,

      ci_lower,

      ci_upper,

      p_value,

      p_fdr
    ),

  n = Inf,

  width = Inf
)

cat("\nRECORDED QTc MODEL DIAGNOSTICS\n")

print(

  diagnostic_results |>

    filter(
      phenotype == "Recorded QTc"
    ),

  n = Inf,

  width = Inf
)

cat("\nANALYTICAL NOTES\n")

notes <- c(

  "Independent full cohort: n = 130.",

  "ECG-available observations: n = 102.",

  "CAD: n = 58; Control: n = 44.",

  "All fitted molecular-clinical models use 102 observations.",

  "No missing ECG measurements were imputed.",

  "No expression pseudocounts were introduced.",

  "Expression predictors were log2 transformed.",

  "Relative isoform balance is log2(hERG1b/hERG1a).",

  "Relative isoform balance is not absolute transcript stoichiometry.",

  "Each molecular predictor was modeled separately.",

  "Pearson and Spearman correlations are pooled and unadjusted.",

  "Spearman p-values use asymptotic inference with ties.",

  "Pearson confidence intervals are nominal 95% intervals.",

  "Spearman confidence intervals were not estimated.",

  "E1 is the primary adjusted molecular association model.",

  "E2 evaluates expression-by-CAD effect modification.",

  "Group-specific slopes are derived from the full E2 model.",

  "E3 evaluates heart-rate-conditional associations.",

  "Regression inference uses HC3 robust covariance.",

  "Regression confidence intervals are nominal 95% intervals.",

  "BH correction is applied within defined hypothesis families.",

  "E2 partial R-squared measures incremental interaction contribution.",

  "E0, E1 and E3 partial R-squared measure molecular predictor contribution.",

  "Alternative QT correction formulas are sensitivity outcomes.",

  "Alternative correction formulas are not independent replication datasets.",

  "Recorded QTc remains a provisional primary outcome.",

  "ECG source verification remains necessary.",

  "No observations were removed using model diagnostic criteria.",

  "No separate subgroup regression models were fitted.",

  "No individual-level data were exported.",

  "No mediation or causal inference was performed.",

  "No inference of diagnosed LQTS or SCD risk is made."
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

cat("\n\nMOLECULAR-CLINICAL ASSOCIATIONS: PASS\n")

# ============================================================
# End of script
# ============================================================
