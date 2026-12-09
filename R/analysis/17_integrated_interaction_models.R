
# ============================================================
# Project: hERG-CAD-Repolarization
# WP4.2: Integrated interaction and sensitivity models
#
# Full cohort: n = 130
# ECG-available observations: n = 102
#
# 3 molecular predictors
# 5 QTc definitions
# 5 model specifications
# 75 regression models
#
# Inference: OLS + HC3 robust covariance
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(sandwich)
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

input_file <-
  "data/processed/herg_cad_clean.rds"

ecg_file <-
  "results/qc/ecg_derived_PRIVATE.rds"

output_dir <-
  "results/statistics/integrated_interaction"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(input_file),
  file.exists(ecg_file)
)

source_data <- as_tibble(
  readRDS(input_file)
)

ecg_data <- as_tibble(
  readRDS(ecg_file)
)

required <- c(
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

qtc_variables <- c(
  "qtc_recorded_ms",
  "qtc_bazett_ms",
  "qtc_fridericia_ms",
  "qtc_framingham_ms",
  "qtc_hodges_ms"
)

stopifnot(
  nrow(source_data) == N_FULL,
  all(required %in% names(source_data)),
  !anyNA(source_data$record_id),
  !anyNA(ecg_data$record_id),
  anyDuplicated(source_data$record_id) == 0L,
  anyDuplicated(ecg_data$record_id) == 0L,
  all(
    c("record_id", qtc_variables) %in%
      names(ecg_data)
  ),
  all(is.finite(source_data$herg1a_expression)),
  all(is.finite(source_data$herg1b_expression)),
  all(source_data$herg1a_expression > 0),
  all(source_data$herg1b_expression > 0)
)

# ------------------------------------------------------------
# 2. Prepare and validate cohort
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
    age_centered =
      age_years - mean(age_years),

    hr_centered =
      heart_rate_bpm - mean(heart_rate_bpm),

    rr_estimated = 60 / heart_rate_bpm,

    qtc_bazett_ms =
      qt_ms / sqrt(rr_estimated),

    qtc_fridericia_ms =
      qt_ms / rr_estimated^(1/3),

    qtc_framingham_ms =
      qt_ms + 154 * (1 - rr_estimated),

    qtc_hodges_ms =
      qt_ms + 1.75 * (heart_rate_bpm - 60)
  )

stopifnot(
  nrow(dat) == N_ECG,
  sum(dat$group == "CAD") == 58L,
  sum(dat$group == "Control") == 44L,
  all(dat$heart_rate_bpm > 0),
  all(dat$qt_ms > 0)
)

expected_cells <- matrix(
  c(
    32, 10, 2,
    10, 38, 10
  ),
  nrow = 2,
  byrow = TRUE
)

stopifnot(
  all(
    unname(
      table(dat$group, dat$genotype)
    ) == expected_cells
  )
)

# Verify that QTc definitions match the earlier ECG QC.

ecg_index <- match(
  dat$record_id,
  ecg_data$record_id
)

stopifnot(!anyNA(ecg_index))

qtc_validation <- bind_rows(

  lapply(
    qtc_variables,

    function(v) {

      previous <- ecg_data[[v]][ecg_index]
      current <- dat[[v]]

      stopifnot(
        all(is.finite(previous)),
        all(is.finite(current))
      )

      error <- max(abs(previous - current))

      stopifnot(error < 1e-8)

      tibble(
        variable = v,
        n = N_ECG,
        maximum_absolute_error = error,
        validation = "PASS"
      )
    }
  )
)

cat("\nDATA VALIDATION: PASS\n")
cat("FULL COHORT:", nrow(full_data), "\n")
cat("ECG AVAILABLE:", nrow(dat), "\n")
cat("QTc FORMULA CONSISTENCY: PASS\n\n")

print(
  table(dat$group, dat$genotype)
)

# ------------------------------------------------------------
# 3. Model specifications
# ------------------------------------------------------------

phenotype_spec <- tribble(

  ~phenotype, ~variable, ~endpoint_family,

  "Recorded QTc",
  "qtc_recorded_ms",
  "Recorded QTc",

  "Bazett QTc",
  "qtc_bazett_ms",
  "Alternative QTc",

  "Fridericia QTc",
  "qtc_fridericia_ms",
  "Alternative QTc",

  "Framingham QTc",
  "qtc_framingham_ms",
  "Alternative QTc",

  "Hodges QTc",
  "qtc_hodges_ms",
  "Alternative QTc"
)

molecular_spec <- tribble(

  ~molecule, ~variable,

  "hERG1a", "a",

  "hERG1b", "b",

  "Relative isoform balance", "balance"
)

formulas <- list(

  I1 = y ~
    group * x +
    age_centered + sex,

  I2 = y ~
    group * x +
    age_centered + sex +
    hr_centered,

  I3 = y ~
    group * x +
    age_centered + sex +
    genotype,

  I4 = y ~
    group * x +
    age_centered + sex +
    genotype + hr_centered,

  I5 = y ~
    group * x +
    age_centered + sex +
    genotype + hr_centered +
    group:hr_centered
)

model_labels <- c(

  I1 = "Baseline interaction",

  I2 = "HR-adjusted interaction",

  I3 = "Genotype-adjusted interaction",

  I4 = "Integrated interaction",

  I5 = "Group-dependent HR adjustment"
)

expected_p <- c(
  I1 = 6L,
  I2 = 7L,
  I3 = 8L,
  I4 = 9L,
  I5 = 10L
)

# ------------------------------------------------------------
# 4. Robust inference functions
# ------------------------------------------------------------

get_hc3 <- function(fit) {

  V <- sandwich::vcovHC(
    fit,
    type = "HC3"
  )

  stopifnot(
    all(is.finite(V)),
    all(diag(V) > 0),
    identical(
      colnames(V),
      names(coef(fit))
    )
  )

  V
}

unit_contrast <- function(fit, term) {

  nm <- names(coef(fit))

  stopifnot(term %in% nm)

  L <- setNames(
    numeric(length(nm)),
    nm
  )

  L[term] <- 1

  L
}

estimate_contrast <- function(fit, V, L) {

  beta <- coef(fit)

  stopifnot(
    identical(names(beta), names(L))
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

  statistic <- estimate / se

  critical <- qt(
    0.975,
    df = df
  )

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
      df = df,
      lower.tail = FALSE
    ),

    variance_estimator = "HC3"
  )
}

# ------------------------------------------------------------
# 5. Molecular common-support assessment
#
# Descriptive assessment only.
# No observations are removed.
# ------------------------------------------------------------

support_list <- list()

for (j in seq_len(nrow(molecular_spec))) {

  mol <- molecular_spec$molecule[j]
  v <- molecular_spec$variable[j]

  x_cad <- dat[[v]][dat$group == "CAD"]

  x_control <- dat[[v]][dat$group == "Control"]

  lower <- max(
    min(x_cad),
    min(x_control)
  )

  upper <- min(
    max(x_cad),
    max(x_control)
  )

  has_overlap <- lower <= upper

  for (g in levels(dat$group)) {

    values <- dat[[v]][dat$group == g]

    inside <- if (has_overlap) {

      values >= lower &
        values <= upper

    } else {

      rep(FALSE, length(values))
    }

    support_list[[
      paste(mol, g, sep = "_")
    ]] <- tibble(

      molecule = mol,

      group = g,

      n_group = length(values),

      observed_min = min(values),

      observed_max = max(values),

      observed_sd = sd(values),

      observed_iqr = IQR(values),

      overlap_lower =
        if (has_overlap) lower else NA_real_,

      overlap_upper =
        if (has_overlap) upper else NA_real_,

      n_within_overlap = sum(inside),

      proportion_within_overlap = mean(inside)
    )
  }
}

support_results <- bind_rows(
  support_list
)

stopifnot(
  nrow(support_results) == 6L
)

cat("\nMOLECULAR SUPPORT ASSESSMENT: PASS\n")

# ------------------------------------------------------------
# 6. Fit all interaction models
# ------------------------------------------------------------

coefficient_list <- list()
contrast_list <- list()
comparison_list <- list()
diagnostic_list <- list()
hr_list <- list()

for (i in seq_len(nrow(phenotype_spec))) {

  phenotype_name <- phenotype_spec$phenotype[i]

  outcome_variable <- phenotype_spec$variable[i]

  endpoint_family <- phenotype_spec$endpoint_family[i]

  for (j in seq_len(nrow(molecular_spec))) {

    molecular_name <- molecular_spec$molecule[j]

    molecular_variable <- molecular_spec$variable[j]

    dd <- dat

    dd$y <- dd[[outcome_variable]]

    dd$x <- dd[[molecular_variable]]

    stopifnot(
      all(is.finite(dd$y)),
      all(is.finite(dd$x)),
      nrow(dd) == N_ECG
    )

    for (m in names(formulas)) {

      index <- paste(
        phenotype_name,
        molecular_name,
        m,
        sep = "_"
      )

      fit <- lm(
        formulas[[m]],
        data = dd,
        na.action = na.fail
      )

      stopifnot(
        nobs(fit) == N_ECG,
        fit$rank == expected_p[[m]],
        all(is.finite(coef(fit))),
        all(hatvalues(fit) < 1 - 1e-10),
        all(
          c("x", "groupCAD:x") %in%
            names(coef(fit))
        )
      )

      V <- get_hc3(fit)

      # ------------------------------------------------------
      # 6a. Complete coefficient table
      # ------------------------------------------------------

      coefficient_list[[index]] <- bind_rows(

        lapply(
          names(coef(fit)),

          function(term) {

            estimate_contrast(
              fit,
              V,
              unit_contrast(fit, term)
            ) |>

              mutate(
                term = term,
                .before = 1
              )
          }
        )
      ) |>

        mutate(
          phenotype = phenotype_name,

          endpoint_family = endpoint_family,

          molecule = molecular_name,

          model = m,

          model_label =
            unname(model_labels[m]),

          .before = 1
        )

      # ------------------------------------------------------
      # 6b. Group-specific molecular slopes
      # ------------------------------------------------------

      L_control <- unit_contrast(
        fit, "x"
      )

      L_interaction <- unit_contrast(
        fit, "groupCAD:x"
      )

      L_cad <- L_control + L_interaction

      contrast_spec <- list(
        "Control slope" = L_control,

        "CAD slope" = L_cad,

        "CAD minus Control slope" =
          L_interaction
      )

      contrast_results <- bind_rows(

        lapply(
          names(contrast_spec),

          function(cn) {

            estimate_contrast(
              fit,
              V,
              contrast_spec[[cn]]
            ) |>

              mutate(
                contrast = cn,
                .before = 1
              )
          }
        )
      ) |>

        mutate(
          phenotype = phenotype_name,

          endpoint_family = endpoint_family,

          molecule = molecular_name,

          model = m,

          model_label =
            unname(model_labels[m]),

          test_family = if_else(
            contrast == "CAD minus Control slope",

            "Molecular interaction",

            "Group-specific molecular slopes"
          ),

          unit = if (
            molecular_variable == "balance"
          ) {

            "ms per doubling of relative isoform ratio"

          } else {

            "ms per doubling of relative expression"
          },

          .before = 1
        )

      contrast_list[[index]] <-
        contrast_results

      # Validate contrast identity.

      control_beta <- contrast_results$estimate[
        contrast_results$contrast ==
          "Control slope"
      ]

      cad_beta <- contrast_results$estimate[
        contrast_results$contrast ==
          "CAD slope"
      ]

      interaction_result <- contrast_results |>
        filter(
          contrast == "CAD minus Control slope"
        )

      stopifnot(
        abs(
          cad_beta -
            control_beta -
            interaction_result$estimate
        ) < 1e-10
      )

      # ------------------------------------------------------
      # 6c. Nested interaction test
      #
      # Reduced model removes only the molecular
      # interaction and retains all other covariates.
      # ------------------------------------------------------

      reduced_formula <- update(
        formulas[[m]],
        . ~ . - group:x
      )

      reduced <- lm(
        reduced_formula,
        data = dd,
        na.action = na.fail
      )

      Xr <- model.matrix(reduced)
      Xf <- model.matrix(fit)

      stopifnot(
        nobs(reduced) == N_ECG,

        fit$rank - reduced$rank == 1L,

        all(colnames(Xr) %in% colnames(Xf)),

        identical(
          rownames(Xr),
          rownames(Xf)
        ),

        isTRUE(
          all.equal(
            as.numeric(Xr),

            as.numeric(
              Xf[, colnames(Xr), drop = FALSE]
            ),

            tolerance = 1e-10
          )
        ),

        identical(
          setdiff(
            colnames(Xf),
            colnames(Xr)
          ),
          "groupCAD:x"
        )
      )

      r2_reduced <- summary(reduced)$r.squared

      r2_full <- summary(fit)$r.squared

      delta_r2 <- r2_full - r2_reduced

      partial_r2 <-
        (deviance(reduced) - deviance(fit)) /
        deviance(reduced)

      F_stat <- interaction_result$t_statistic^2

      p_wald <- pf(
        F_stat,
        df1 = 1,
        df2 = df.residual(fit),
        lower.tail = FALSE
      )

      stopifnot(
        delta_r2 >= -1e-10,

        partial_r2 >= -1e-10,

        partial_r2 <= 1 + 1e-10,

        abs(
          partial_r2 -
            delta_r2 / (1 - r2_reduced)
        ) < 1e-8,

        abs(
          p_wald -
            interaction_result$p_value
        ) < 1e-10
      )

      comparison_list[[index]] <- tibble(

        phenotype = phenotype_name,

        endpoint_family = endpoint_family,

        molecule = molecular_name,

        model = m,

        n = N_ECG,

        tested_block =
          "Molecular predictor x CAD",

        numerator_df = 1L,

        denominator_df = df.residual(fit),

        wald_F = F_stat,

        p_value = p_wald,

        reduced_r_squared = r2_reduced,

        full_r_squared = r2_full,

        incremental_r_squared = delta_r2,

        partial_r_squared = partial_r2,

        AIC_change =
          AIC(fit) - AIC(reduced),

        BIC_change =
          BIC(fit) - BIC(reduced)
      )

      # ------------------------------------------------------
      # 6d. Group-specific HR effects in I5
      # ------------------------------------------------------

      if (m == "I5") {

        L_hr_control <- unit_contrast(
          fit,
          "hr_centered"
        )

        L_hr_interaction <- unit_contrast(
          fit,
          "groupCAD:hr_centered"
        )

        hr_contrasts <- list(

          "Control HR slope" =
            L_hr_control,

          "CAD HR slope" =
            L_hr_control + L_hr_interaction,

          "CAD minus Control HR slope" =
            L_hr_interaction
        )

        hr_list[[index]] <- bind_rows(

          lapply(
            names(hr_contrasts),

            function(cn) {

              estimate_contrast(
                fit,
                V,
                hr_contrasts[[cn]]
              ) |>

                mutate(
                  contrast = cn,
                  .before = 1
                )
            }
          )
        ) |>

          mutate(
            phenotype = phenotype_name,

            endpoint_family = endpoint_family,

            molecule = molecular_name,

            model = m,

            unit = "ms per bpm",

            test_family = if_else(
              contrast ==
                "CAD minus Control HR slope",

              "HR interaction",

              "Group-specific HR slopes"
            ),

            .before = 1
          )
      }

      # ------------------------------------------------------
      # 6e. Model fit and diagnostics
      # ------------------------------------------------------

      residual_vector <- residuals(fit)

      h <- hatvalues(fit)

      cook <- cooks.distance(fit)

      p <- fit$rank

      K <- attr(logLik(fit), "df")

      aic <- AIC(fit)

      aicc <- aic +
        2 * K * (K + 1) /
        (N_ECG - K - 1)

      diagnostic_list[[index]] <- tibble(

        phenotype = phenotype_name,

        endpoint_family = endpoint_family,

        molecule = molecular_name,

        model = m,

        model_label =
          unname(model_labels[m]),

        formula = paste(
          deparse(formula(fit)),
          collapse = " "
        ),

        n = N_ECG,

        n_parameters = p,

        residual_df = df.residual(fit),

        r_squared = r2_full,

        adjusted_r_squared =
          summary(fit)$adj.r.squared,

        rmse = sqrt(
          mean(residual_vector^2)
        ),

        mae = mean(
          abs(residual_vector)
        ),

        AIC = aic,

        AICc = aicc,

        BIC = BIC(fit),

        shapiro_p =
          shapiro.test(residual_vector)$p.value,

        maximum_cooks_distance = max(cook),

        n_cooks_flagged =
          sum(cook > 4 / N_ECG),

        maximum_leverage = max(h),

        n_high_leverage =
          sum(h > 2 * p / N_ECG),

        maximum_absolute_studentized =
          max(abs(rstudent(fit))),

        n_abs_studentized_above_3 =
          sum(abs(rstudent(fit)) > 3)
      )

      cat(
        phenotype_name, "|",
        molecular_name, "|",
        m, ": MODEL PASS\n"
      )
    }
  }
}

# ------------------------------------------------------------
# 7. Assemble outputs and apply FDR
# ------------------------------------------------------------

adjust_fdr <- function(d) {

  d |>

    group_by(
      model,
      endpoint_family,
      test_family
    ) |>

    mutate(
      p_fdr = p.adjust(
        p_value,
        method = "BH"
      ),

      n_tests_in_family = n()
    ) |>

    ungroup()
}

coefficient_results <- bind_rows(
  coefficient_list
)

contrast_results <- bind_rows(
  contrast_list
) |>
  adjust_fdr()

hr_results <- bind_rows(
  hr_list
) |>
  adjust_fdr()

interaction_results <- contrast_results |>

  filter(
    contrast == "CAD minus Control slope"
  )

comparison_results <- bind_rows(
  comparison_list
) |>

  left_join(

    interaction_results |>

      select(
        phenotype,
        molecule,
        model,
        p_fdr,
        n_tests_in_family
      ),

    by = c(
      "phenotype",
      "molecule",
      "model"
    )
  )

diagnostic_results <- bind_rows(
  diagnostic_list
) |>

  group_by(
    phenotype,
    molecule
  ) |>

  mutate(
    delta_AIC = AIC - min(AIC),

    delta_AICc = AICc - min(AICc),

    delta_BIC = BIC - min(BIC)
  ) |>

  ungroup()

# ------------------------------------------------------------
# 8. Interaction effect stability
# ------------------------------------------------------------

reference_interactions <- interaction_results |>

  filter(model == "I1") |>

  select(
    phenotype,
    molecule,

    I1_estimate = estimate,

    I1_p_fdr = p_fdr
  )

stability_results <- interaction_results |>

  left_join(

    reference_interactions,

    by = c(
      "phenotype",
      "molecule"
    )
  ) |>

  mutate(

    absolute_change_from_I1 =
      estimate - I1_estimate,

    direction_retained =
      sign(estimate) == sign(I1_estimate),

    significant =
      p_fdr < 0.05,

    significance_pattern = case_when(

      I1_p_fdr < 0.05 &
        p_fdr < 0.05 ~ "Retained",

      I1_p_fdr < 0.05 &
        p_fdr >= 0.05 ~ "Not retained",

      I1_p_fdr >= 0.05 &
        p_fdr < 0.05 ~ "Detected after adjustment",

      TRUE ~ "Not significant"
    )
  )

# ------------------------------------------------------------
# 9. Verify WP3.7 interaction estimates
#
# Compare against the previously reported rounded
# figure estimates for recorded QTc.
# ------------------------------------------------------------

previous_reference <- tribble(

  ~molecule, ~previous_rounded_estimate,

  "hERG1a", -1.64,

  "hERG1b", 6.09,

  "Relative isoform balance", 4.25
)

previous_validation <- interaction_results |>

  filter(
    phenotype == "Recorded QTc",
    model == "I1"
  ) |>

  select(
    molecule,
    current_estimate = estimate
  ) |>

  left_join(
    previous_reference,
    by = "molecule"
  ) |>

  mutate(
    current_rounded_estimate =
      round(current_estimate, 2),

    rounded_absolute_error =
      abs(
        current_rounded_estimate -
          previous_rounded_estimate
      ),

    validation = if_else(
      rounded_absolute_error < 1e-8,

      "PASS",

      "REVIEW"
    )
  )

stopifnot(
  nrow(previous_validation) == 3L,
  !anyNA(
    previous_validation$previous_rounded_estimate
  )
)

if (
  all(previous_validation$validation == "PASS")
) {

  cat(
    "\nWP3.7 ROUNDED INTERACTION CHECK: PASS\n"
  )

} else {

  warning(
    "Review I1 estimates against exact WP3.7 CSV results."
  )

  print(previous_validation)
}

# ------------------------------------------------------------
# 10. Primary and sensitivity summaries
# ------------------------------------------------------------

primary_results <- interaction_results |>

  filter(
    phenotype == "Recorded QTc",
    model == "I3"
  )

recorded_results <- contrast_results |>

  filter(
    phenotype == "Recorded QTc"
  )

recorded_stability <- stability_results |>

  filter(
    phenotype == "Recorded QTc"
  )

# ------------------------------------------------------------
# 11. Numerical and structural validation
# ------------------------------------------------------------

stopifnot(

  nrow(coefficient_results) == 600L,

  nrow(contrast_results) == 225L,

  nrow(interaction_results) == 75L,

  nrow(comparison_results) == 75L,

  nrow(diagnostic_results) == 75L,

  nrow(stability_results) == 75L,

  nrow(hr_results) == 45L,

  nrow(primary_results) == 3L,

  nrow(recorded_results) == 45L,

  nrow(recorded_stability) == 15L,

  all(coefficient_results$n == N_ECG),

  all(contrast_results$n == N_ECG),

  all(comparison_results$n == N_ECG),

  all(diagnostic_results$n == N_ECG),

  all(hr_results$n == N_ECG),

  all(
    comparison_results$incremental_r_squared >=
      -1e-10
  ),

  all(
    comparison_results$partial_r_squared >=
      -1e-10
  ),

  !anyNA(comparison_results$p_fdr)
)

for (d in list(
  coefficient_results,
  contrast_results,
  hr_results
)) {

  stopifnot(
    all(is.finite(d$estimate)),

    all(is.finite(d$robust_se)),

    all(d$ci_lower <= d$estimate),

    all(d$ci_upper >= d$estimate),

    all(is.finite(d$p_value)),

    all(d$p_value >= 0 & d$p_value <= 1)
  )
}

for (d in list(
  contrast_results,
  hr_results
)) {

  stopifnot(
    all(is.finite(d$p_fdr)),
    all(d$p_fdr >= 0 & d$p_fdr <= 1)
  )
}

fdr_validation <- interaction_results |>

  distinct(
    model,
    endpoint_family,
    n_tests_in_family
  )

stopifnot(

  nrow(fdr_validation) == 10L,

  all(
    fdr_validation$n_tests_in_family[
      fdr_validation$endpoint_family ==
        "Recorded QTc"
    ] == 3L
  ),

  all(
    fdr_validation$n_tests_in_family[
      fdr_validation$endpoint_family ==
        "Alternative QTc"
    ] == 12L
  )
)

# Validate p-value equivalence between the
# nested tests and direct interaction contrasts.

p_validation <- comparison_results |>

  select(
    phenotype,
    molecule,
    model,
    p_value
  ) |>

  left_join(

    interaction_results |>

      select(
        phenotype,
        molecule,
        model,
        interaction_p = p_value
      ),

    by = c(
      "phenotype",
      "molecule",
      "model"
    )
  )

stopifnot(

  nrow(p_validation) == 75L,

  all(
    abs(
      p_validation$p_value -
        p_validation$interaction_p
    ) < 1e-10
  ),

  identical(
    as_tibble(readRDS(input_file)),
    source_data
  ),

  identical(
    as_tibble(readRDS(ecg_file)),
    ecg_data
  )
)

cat("\nCOEFFICIENT VALIDATION: PASS\n")
cat("CONTRAST VALIDATION: PASS\n")
cat("NESTED WALD VALIDATION: PASS\n")
cat("FDR FAMILY VALIDATION: PASS\n")
cat("ORIGINAL DATA INTEGRITY: PASS\n")
cat("NUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 12. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  integrated_interaction_coefficients =
    coefficient_results,

  integrated_interaction_contrasts =
    contrast_results,

  integrated_interaction_effects =
    interaction_results,

  integrated_interaction_block_tests =
    comparison_results,

  integrated_interaction_diagnostics =
    diagnostic_results,

  integrated_interaction_stability =
    stability_results,

  integrated_interaction_hr_effects =
    hr_results,

  integrated_interaction_molecular_support =
    support_results,

  integrated_interaction_primary_summary =
    primary_results,

  integrated_interaction_recorded_qtc =
    recorded_results,

  integrated_interaction_qtc_validation =
    qtc_validation,

  integrated_interaction_previous_validation =
    previous_validation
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
# 13. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP4.2: INTEGRATED INTERACTION MODELS\n")
cat("========================================\n")

cat("\nPRIMARY INTERACTION RESULTS: I3\n")

print(

  primary_results |>

    select(
      molecule,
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

cat("\nRECORDED QTc INTERACTION STABILITY\n")

print(

  recorded_stability |>

    select(
      molecule,
      model,
      estimate,
      ci_lower,
      ci_upper,
      p_value,
      p_fdr,
      absolute_change_from_I1,
      significance_pattern
    ),

  n = Inf,
  width = Inf
)

cat("\nRECORDED QTc GROUP-SPECIFIC SLOPES\n")

print(

  recorded_results |>

    filter(
      contrast != "CAD minus Control slope"
    ) |>

    select(
      molecule,
      model,
      contrast,
      estimate,
      ci_lower,
      ci_upper,
      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nALTERNATIVE QTc INTERACTION RESULTS\n")

print(

  interaction_results |>

    filter(
      endpoint_family == "Alternative QTc",
      model %in% c("I3", "I4", "I5")
    ) |>

    select(
      phenotype,
      molecule,
      model,
      estimate,
      ci_lower,
      ci_upper,
      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nGROUP-SPECIFIC HEART RATE EFFECTS\n")

print(

  hr_results |>

    filter(
      phenotype == "Recorded QTc"
    ) |>

    select(
      molecule,
      contrast,
      estimate,
      ci_lower,
      ci_upper,
      p_fdr
    ),

  n = Inf,
  width = Inf
)

cat("\nMOLECULAR COMMON SUPPORT\n")

print(
  support_results,
  n = Inf,
  width = Inf
)

cat("\nMODEL DIAGNOSTICS: RECORDED QTc\n")

print(

  diagnostic_results |>

    filter(
      phenotype == "Recorded QTc"
    ) |>

    select(
      molecule,
      model,
      r_squared,
      adjusted_r_squared,
      rmse,
      AICc,
      BIC,
      shapiro_p,
      maximum_cooks_distance,
      maximum_leverage
    ),

  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

notes <- c(

  "Independent full cohort: n = 130.",

  "All regression models use the same 102 ECG-available observations.",

  "No observations were removed on diagnostic grounds.",

  "Recorded QTc remains the provisional primary outcome.",

  "The four alternative QTc values are sensitivity endpoints.",

  "Alternative QTc definitions are not independent replication.",

  "Molecular predictors are evaluated in separate models.",

  "Relative isoform balance is log2(hERG1b) minus log2(hERG1a).",

  "Relative isoform balance is not a molecular stoichiometry estimate.",

  "I3 recorded-QTc interactions form the primary hypothesis family.",

  "BH correction is applied separately by model and endpoint family.",

  "Recorded-QTc interaction families contain three tests.",

  "Alternative-QTc interaction families contain twelve tests.",

  "Group-specific slope tests use separate FDR families.",

  "Complete coefficient-table p-values are nominal.",

  "Confidence intervals are nominal 95% intervals.",

  "I5 allows the HR association to differ by CAD status.",

  "HR adjustment is a sensitivity analysis for corrected QT intervals.",

  "The Control-CC ECG cell contains only two individuals.",

  "Common-support assessment is descriptive and does not alter the sample.",

  "Differences in significance across models do not establish differences in coefficients.",

  "Molecular slope differences are not causal interaction effects.",

  "Peripheral blood expression does not establish myocardial expression.",

  "No prediction of sudden cardiac death or clinical LQTS was performed.",

  "All exported tables contain aggregate statistical results."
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

cat("\n\nINTEGRATED INTERACTION MODELS: PASS\n")

# ============================================================
# End of script
# ============================================================
