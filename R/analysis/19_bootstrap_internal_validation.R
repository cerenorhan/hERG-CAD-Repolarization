
# ============================================================
# Project: hERG-CAD-Repolarization
# WP4.3-B: Bootstrap internal validation
#
# Full cohort: n = 130
# ECG available: n = 102
#
# 17 fixed OLS models
# 2,000 stratified bootstrap repetitions
# Harrell-type optimism correction
# Percentile coefficient confidence intervals
#
# Primary endpoint: Recorded QTc
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(sandwich)
})

options(
  contrasts = c(
    "contr.treatment",
    "contr.poly"
  )
)

Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

N_FULL <- 130L
N_ECG <- 102L

B <- 2000L

SEED <- 20261202L

MIN_VALID_RATE <- 0.95

set.seed(SEED)

input_file <-
  "data/processed/herg_cad_clean.rds"

robustness_dir <-
  "results/statistics/model_robustness"

output_dir <-
  "results/statistics/bootstrap_validation"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

performance_file <- file.path(
  robustness_dir,
  "model_robustness_apparent_performance.csv"
)

contrast_file <- file.path(
  robustness_dir,
  "model_robustness_mm_effects.csv"
)

stopifnot(
  file.exists(input_file),
  file.exists(performance_file),
  file.exists(contrast_file)
)

source_data <- as_tibble(
  readRDS(input_file)
)

ref_performance <- as_tibble(
  read.csv(performance_file)
)

ref_contrasts <- as_tibble(
  read.csv(contrast_file)
)

stopifnot(

  nrow(source_data) == N_FULL,

  nrow(ref_performance) == 17L,

  nrow(ref_contrasts) == 28L,

  !anyNA(source_data$record_id),

  anyDuplicated(
    source_data$record_id
  ) == 0L,

  all(
    is.finite(
      source_data$herg1a_expression
    )
  ),

  all(
    is.finite(
      source_data$herg1b_expression
    )
  ),

  all(source_data$herg1a_expression > 0),

  all(source_data$herg1b_expression > 0)
)

# ------------------------------------------------------------
# 2. Data preparation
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
      heart_rate_bpm -
      mean(heart_rate_bpm)
  )

stopifnot(

  nrow(dat) == N_ECG,

  sum(dat$group == "CAD") == 58L,

  sum(dat$group == "Control") == 44L,

  all(dat$qt_ms > 0),

  all(dat$heart_rate_bpm > 0),

  all(
    unname(
      table(dat$group, dat$genotype)
    ) == matrix(
      c(32, 10, 2, 10, 38, 10),
      nrow = 2,
      byrow = TRUE
    )
  )
)

y <- dat$y

idx_control <- which(
  dat$group == "Control"
)

idx_cad <- which(
  dat$group == "CAD"
)

cat("\nDATA VALIDATION: PASS\n")
cat("FULL COHORT:", N_FULL, "\n")
cat("ECG AVAILABLE:", N_ECG, "\n")

print(
  table(dat$group, dat$genotype)
)

# ------------------------------------------------------------
# 3. Performance metric function
#
# R2 = 1 - SSE/SST
# RMSE and MAE in milliseconds.
#
# Calibration-in-the-large:
# mean observed minus mean predicted.
#
# Calibration slope:
# slope from observed ~ predicted.
# ------------------------------------------------------------

metric_names <- c(

  "R_squared",

  "RMSE_ms",

  "MAE_ms",

  "Calibration_slope",

  "Calibration_in_the_large_ms"
)

performance_metrics <- function(
  observed,
  predicted
) {

  stopifnot(

    length(observed) == length(predicted),

    length(observed) > 2L,

    all(is.finite(observed)),

    all(is.finite(predicted))
  )

  errors <- observed - predicted

  centered_y <-
    observed - mean(observed)

  centered_p <-
    predicted - mean(predicted)

  sst <- sum(centered_y^2)

  ssp <- sum(centered_p^2)

  if (
    sst <= 1e-12 ||
    ssp <= 1e-12
  ) {

    return(
      setNames(
        rep(
          NA_real_,
          length(metric_names)
        ),
        metric_names
      )
    )
  }

  slope <-

    sum(centered_y * centered_p) /

    ssp

  setNames(

    c(

      1 - sum(errors^2) / sst,

      sqrt(mean(errors^2)),

      mean(abs(errors)),

      slope,

      mean(errors)
    ),

    metric_names
  )
}

# ------------------------------------------------------------
# 4. Reconstruct all 17 models
# ------------------------------------------------------------

expected_ids <- c(

  "A0", "A1",

  "A2a", "A2b", "A2c",

  "A3", "A4",

  "A0H", "A1H", "A3H", "A5",

  "I3_hERG1a", "I5_hERG1a",

  "I3_hERG1b", "I5_hERG1b",

  "I3_Balance", "I5_Balance"
)

stopifnot(

  anyDuplicated(
    ref_performance$model_id
  ) == 0L,

  setequal(
    ref_performance$model_id,
    expected_ids
  ),

  all(ref_performance$n == N_ECG),

  all(ref_contrasts$n == N_ECG)
)

model_ids <- ref_performance$model_id

K <- length(model_ids)

M <- length(metric_names)

fits <- list()

designs <- list()

apparent <- matrix(

  NA_real_,

  nrow = K,

  ncol = M,

  dimnames = list(
    model_ids,
    metric_names
  )
)

reconstruction_list <- list()

for (id in model_ids) {

  rr <- ref_performance |>
    filter(model_id == id)

  stopifnot(
    nrow(rr) == 1L
  )

  dd <- dat

  if (
    grepl("^I[35]_", id)
  ) {

    dd$x <- switch(

      sub("^I[35]_", "", id),

      hERG1a = dd$a,

      hERG1b = dd$b,

      Balance = dd$balance,

      stop(
        "Unknown molecular variable: ",
        id
      )
    )
  }

  ff <- as.formula(rr$formula)

  fit <- lm(

    ff,

    data = dd,

    na.action = na.fail
  )

  X <- model.matrix(fit)

  stopifnot(

    nobs(fit) == N_ECG,

    fit$rank == ncol(X),

    fit$rank == rr$n_parameters,

    identical(

      as.numeric(
        model.response(
          model.frame(fit)
        )
      ),

      as.numeric(y)
    ),

    all(is.finite(X)),

    all(is.finite(coef(fit)))
  )

  fits[[id]] <- fit

  designs[[id]] <- X

  current <- performance_metrics(

    y,

    fitted(fit)
  )

  apparent[id, ] <- current

  reference <- c(

    rr$r_squared,

    rr$rmse,

    rr$mae,

    1,

    0
  )

  absolute_error <- abs(

    as.numeric(current) -
      reference
  )

  reconstruction_list[[id]] <- tibble(

    model_id = id,

    metric = metric_names,

    reference = reference,

    reconstructed =
      as.numeric(current),

    absolute_error = absolute_error,

    validation = ifelse(

      absolute_error < 1e-8,

      "PASS",

      "REVIEW"
    )
  )

  stopifnot(

    all(absolute_error < 1e-8)
  )

  cat(id, ": RECONSTRUCTION PASS\n")
}

reconstruction_results <- bind_rows(

  reconstruction_list
)

stopifnot(

  nrow(reconstruction_results) == 85L,

  all(
    reconstruction_results$validation ==
      "PASS"
  )
)

cat("\nMODEL RECONSTRUCTION: PASS\n")

# ------------------------------------------------------------
# 5. Reconstruct key coefficient contrasts
# ------------------------------------------------------------

unit_contrast <- function(
  fit,
  term
) {

  nm <- names(coef(fit))

  stopifnot(
    term %in% nm
  )

  ans <- setNames(

    numeric(length(nm)),

    nm
  )

  ans[term] <- 1

  ans
}

get_contrast <- function(
  fit,
  contrast_name
) {

  switch(

    contrast_name,

    "AC vs AA" =

      unit_contrast(
        fit, "genotypeAC"
      ),

    "CC vs AA" =

      unit_contrast(
        fit, "genotypeCC"
      ),

    "AC vs CC" =

      unit_contrast(fit, "genotypeAC") -
      unit_contrast(fit, "genotypeCC"),

    "hERG1a slope" =

      unit_contrast(fit, "a"),

    "hERG1b slope" =

      unit_contrast(fit, "b"),

    "Control molecular slope" =

      unit_contrast(fit, "x"),

    "CAD molecular slope" =

      unit_contrast(fit, "x") +
      unit_contrast(fit, "groupCAD:x"),

    "CAD minus Control molecular slope" =

      unit_contrast(
        fit, "groupCAD:x"
      ),

    stop(
      "Unknown contrast: ",
      contrast_name
    )
  )
}

C <- nrow(ref_contrasts)

contrast_matrices <- list()

contrast_rows <- list()

for (id in unique(
  ref_contrasts$model_id
)) {

  jj <- which(

    ref_contrasts$model_id == id
  )

  fit <- fits[[id]]

  L <- do.call(

    rbind,

    lapply(

      ref_contrasts$contrast[jj],

      function(cn) {

        get_contrast(fit, cn)
      }
    )
  )

  rownames(L) <-
    ref_contrasts$contrast[jj]

  stopifnot(

    identical(
      colnames(L),
      names(coef(fit))
    )
  )

  est <- as.numeric(

    L %*% coef(fit)
  )

  V <- sandwich::vcovHC(

    fit,

    type = "HC3"
  )

  se <- sqrt(

    diag(
      L %*% V %*% t(L)
    )
  )

  stopifnot(

    max(
      abs(
        est -
          ref_contrasts$ols_estimate[jj]
      )
    ) < 1e-8,

    max(
      abs(
        as.numeric(se) -
          ref_contrasts$ols_hc3_se[jj]
      )
    ) < 1e-8
  )

  contrast_matrices[[id]] <- L

  contrast_rows[[id]] <- jj
}

cat("\nCONTRAST RECONSTRUCTION: PASS\n")

# ------------------------------------------------------------
# 6. Shared stratified bootstrap indices
#
# Sampling with replacement within each group.
#
# Every bootstrap repetition contains
# 44 Control and 58 CAD observations.
#
# No permanent record exclusion.
# No new cohorts are created.
# ------------------------------------------------------------

set.seed(SEED)

boot_indices <- replicate(

  B,

  c(

    sample(
      idx_control,
      size = length(idx_control),
      replace = TRUE
    ),

    sample(
      idx_cad,
      size = length(idx_cad),
      replace = TRUE
    )
  )
)

stopifnot(

  nrow(boot_indices) == N_ECG,

  ncol(boot_indices) == B,

  all(
    boot_indices >= 1L &
      boot_indices <= N_ECG
  )
)

for (i in seq_len(B)) {

  ii <- boot_indices[, i]

  stopifnot(

    sum(
      dat$group[ii] == "Control"
    ) == 44L,

    sum(
      dat$group[ii] == "CAD"
    ) == 58L
  )
}

cat("\nBOOTSTRAP INDICES: PASS\n")
cat("REQUESTED REPETITIONS:", B, "\n")

# ------------------------------------------------------------
# 7. Allocate bootstrap result arrays
# ------------------------------------------------------------

train_metrics <- array(

  NA_real_,

  dim = c(B, K, M),

  dimnames = list(

    NULL,

    model_ids,

    metric_names
  )
)

test_metrics <- train_metrics

bootstrap_effects <- matrix(

  NA_real_,

  nrow = B,

  ncol = C
)

status <- matrix(

  "Not run",

  nrow = B,

  ncol = K,

  dimnames = list(
    NULL,
    model_ids
  )
)

# ------------------------------------------------------------
# 8. Bootstrap model fitting
#
# Fit using fixed model design matrices.
#
# The same formula, factor coding and model
# structure are preserved in every repetition.
#
# Fixed centering does not affect OLS predictions
# or the slope contrasts of interest here.
# ------------------------------------------------------------

cat("\nSTARTING BOOTSTRAP\n")

start_time <- proc.time()[["elapsed"]]

for (i in seq_len(B)) {

  ii <- boot_indices[, i]

  y_boot <- y[ii]

  for (j in seq_along(model_ids)) {

    id <- model_ids[j]

    X <- designs[[id]]

    X_boot <- X[ii, , drop = FALSE]

    fit_boot <- tryCatch(

      lm.fit(

        x = X_boot,

        y = y_boot,

        singular.ok = TRUE
      ),

      error = function(e) NULL
    )

    if (is.null(fit_boot)) {

      status[i, j] <- "Fitting error"

      next
    }

    if (

      fit_boot$rank != ncol(X) ||

      any(
        !is.finite(
          fit_boot$coefficients
        )
      )

    ) {

      status[i, j] <- "Rank deficient"

      next
    }

    beta <- as.numeric(
      fit_boot$coefficients
    )

    pred_train <- as.numeric(

      X_boot %*% beta
    )

    pred_test <- as.numeric(

      X %*% beta
    )

    if (

      any(!is.finite(pred_train)) ||

      any(!is.finite(pred_test))

    ) {

      status[i, j] <- "Invalid predictions"

      next
    }

    train <- performance_metrics(

      observed = y_boot,

      predicted = pred_train
    )

    test <- performance_metrics(

      observed = y,

      predicted = pred_test
    )

    if (

      any(!is.finite(train)) ||

      any(!is.finite(test))

    ) {

      status[i, j] <- "Invalid metrics"

      next
    }

    train_metrics[i, j, ] <- train

    test_metrics[i, j, ] <- test

    if (

      id %in% names(
        contrast_matrices
      )

    ) {

      L <- contrast_matrices[[id]]

      jj <- contrast_rows[[id]]

      bootstrap_effects[i, jj] <-
        as.numeric(
          L %*% beta
        )
    }

    status[i, j] <- "PASS"
  }

  if (

    i %% 100L == 0L ||

    i == B

  ) {

    cat(

      sprintf(

        "BOOTSTRAP: %d/%d (%.1f%%)\n",

        i,

        B,

        100 * i / B
      )
    )

    flush.console()
  }
}

elapsed_seconds <-

  proc.time()[["elapsed"]] -
  start_time

# ------------------------------------------------------------
# 9. Bootstrap success audit
#
# Use a shared set of successful repetitions
# for all model comparisons.
#
# Failed repetitions are not silently replaced.
# ------------------------------------------------------------

status_results <- bind_rows(

  lapply(

    seq_along(model_ids),

    function(j) {

      tt <- table(
        status[, j]
      )

      tibble(

        model_id = model_ids[j],

        status = names(tt),

        n_repetitions =
          as.integer(tt)
      )
    }
  )
)

status_results <- status_results |>

  mutate(

    requested_repetitions = B,

    proportion =
      n_repetitions / B
  )

shared_valid <- apply(

  status == "PASS",

  MARGIN = 1,

  FUN = all
)

shared_valid <- shared_valid &

  apply(

    is.finite(bootstrap_effects),

    MARGIN = 1,

    FUN = all
  )

B_VALID <- sum(shared_valid)

valid_rate <- B_VALID / B

run_summary <- tibble(

  full_cohort_n = N_FULL,

  ecg_available_n = N_ECG,

  cad_n = 58L,

  control_n = 44L,

  n_models = K,

  requested_repetitions = B,

  valid_shared_repetitions = B_VALID,

  failed_shared_repetitions =
    B - B_VALID,

  valid_rate = valid_rate,

  attempted_model_fits = B * K,

  successful_model_fits =
    sum(status == "PASS"),

  seed = SEED,

  elapsed_seconds =
    elapsed_seconds
)

write.csv(

  status_results,

  file.path(
    output_dir,
    "bootstrap_model_status.csv"
  ),

  row.names = FALSE
)

write.csv(

  run_summary,

  file.path(
    output_dir,
    "bootstrap_run_summary.csv"
  ),

  row.names = FALSE
)

cat("\nBOOTSTRAP SUCCESS AUDIT\n")

print(

  run_summary,

  n = Inf,

  width = Inf
)

stopifnot(

  valid_rate >= MIN_VALID_RATE,

  B_VALID >= 2L
)

cat("\nBOOTSTRAP SUCCESS AUDIT: PASS\n")

# ------------------------------------------------------------
# 10. Optimism-corrected performance
#
# corrected = apparent - mean(train - test)
#
# This formula applies to both loss metrics
# and metrics where higher values are better.
#
# No truncation of corrected R2 values.
# ------------------------------------------------------------

percentile <- function(
  x,
  p
) {

  as.numeric(

    quantile(

      x,

      probs = p,

      names = FALSE,

      type = 7
    )
  )
}

performance_list <- list()

for (id in model_ids) {

  performance_list[[id]] <- bind_rows(

    lapply(

      metric_names,

      function(metric) {

        train <- train_metrics[
          shared_valid, id, metric
        ]

        test <- test_metrics[
          shared_valid, id, metric
        ]

        optimism <- train - test

        app <- apparent[id, metric]

        corrected <- app -
          mean(optimism)

        # Distribution of per-repetition
        # correction estimates.
        #
        # These are variability summaries,
        # NOT confidence intervals for
        # corrected population performance.

        corrected_draws <-
          app - optimism

        tibble(

          model_id = id,

          n = N_ECG,

          metric = metric,

          apparent = app,

          bootstrap_train_mean =
            mean(train),

          bootstrap_original_mean =
            mean(test),

          optimism_signed =
            mean(optimism),

          optimism_mcse =
            sd(optimism) /
            sqrt(B_VALID),

          optimism_corrected =
            corrected,

          correction_change =
            corrected - app,

          correction_draw_sd =
            sd(corrected_draws),

          correction_draw_p025 =
            percentile(
              corrected_draws,
              0.025
            ),

          correction_draw_p975 =
            percentile(
              corrected_draws,
              0.975
            ),

          valid_repetitions =
            B_VALID
        )
      }
    )
  )
}

model_metadata <- ref_performance |>

  select(

    model_id,

    model,

    model_family,

    molecule,

    n_parameters
  )

performance_results <- bind_rows(

  performance_list
) |>

  left_join(

    model_metadata,

    by = "model_id"
  )

# ------------------------------------------------------------
# 11. Bootstrap coefficient inference
#
# Percentile intervals for OLS contrasts.
# MM regression remains a separate sensitivity
# analysis.
#
# Sign stability is descriptive; not a p-value.
# ------------------------------------------------------------

effect_list <- list()

for (j in seq_len(C)) {

  values <- bootstrap_effects[
    shared_valid, j
  ]

  reference <- ref_contrasts[j, ]

  original <- reference$ols_estimate

  lower <- percentile(

    values,

    0.025
  )

  upper <- percentile(

    values,

    0.975
  )

  effect_list[[j]] <- tibble(

    model_id =
      reference$model_id,

    model =
      reference$model,

    molecule =
      reference$molecule,

    contrast =
      reference$contrast,

    n = N_ECG,

    ols_estimate = original,

    ols_hc3_se =
      reference$ols_hc3_se,

    ols_ci_lower =
      reference$ols_ci_lower,

    ols_ci_upper =
      reference$ols_ci_upper,

    mm_estimate =
      reference$mm_estimate,

    bootstrap_mean =
      mean(values),

    bootstrap_median =
      median(values),

    bootstrap_se =
      sd(values),

    bootstrap_bias =
      mean(values) - original,

    bootstrap_ci_lower =
      lower,

    bootstrap_ci_upper =
      upper,

    bootstrap_ci_excludes_zero =
      lower > 0 || upper < 0,

    proportion_positive =
      mean(values > 0),

    proportion_negative =
      mean(values < 0),

    sign_stability =
      mean(
        sign(values) == sign(original)
      ),

    bootstrap_to_hc3_se_ratio =
      sd(values) /
      reference$ols_hc3_se,

    valid_repetitions =
      B_VALID
  )
}

bootstrap_contrasts <- bind_rows(

  effect_list
)

# ------------------------------------------------------------
# 12. Paired model comparisons
#
# Compare fixed models using the same
# successful bootstrap repetitions.
#
# Positive improvement = better performance
# of the candidate model.
#
# R2: candidate - reference.
# RMSE and MAE: reference - candidate.
# ------------------------------------------------------------

comparisons <- tribble(

  ~comparison, ~reference_model, ~candidate_model,

  "Genetic contribution", "A0", "A1",

  "Molecular contribution", "A0", "A3",

  "Combined contribution", "A0", "A4",

  "Molecular beyond genetics", "A1", "A4",

  "Genetics beyond molecular", "A3", "A4",

  "Genetic contribution HR-adjusted",
    "A0H", "A1H",

  "Molecular contribution HR-adjusted",
    "A0H", "A3H",

  "Combined contribution HR-adjusted",
    "A0H", "A5",

  "Molecular beyond genetics HR-adjusted",
    "A1H", "A5",

  "Genetics beyond molecular HR-adjusted",
    "A3H", "A5",

  "Heart rate contribution to integrated model",
    "A4", "A5",

  "hERG1b interaction model versus genetic model",
    "A1", "I3_hERG1b",

  "Isoform balance interaction model versus genetic model",
    "A1", "I3_Balance"
)

comparison_metrics <- c(

  "R_squared",

  "RMSE_ms",

  "MAE_ms"
)

comparison_list <- list()

for (j in seq_len(
  nrow(comparisons)
)) {

  specification <- comparisons[j, ]

  ref <- specification$reference_model

  cand <- specification$candidate_model

  comparison_list[[j]] <- bind_rows(

    lapply(

      comparison_metrics,

      function(metric) {

        direction <- if (

          metric == "R_squared"

        ) 1 else -1

        apparent_difference <-

          direction *

          (
            apparent[cand, metric] -
            apparent[ref, metric]
          )

        train_difference <-

          direction *

          (
            train_metrics[
              shared_valid, cand, metric
            ] -

            train_metrics[
              shared_valid, ref, metric
            ]
          )

        test_difference <-

          direction *

          (
            test_metrics[
              shared_valid, cand, metric
            ] -

            test_metrics[
              shared_valid, ref, metric
            ]
          )

        optimism_difference <-

          train_difference -
          test_difference

        corrected_difference <-

          apparent_difference -

          mean(optimism_difference)

        corrected_draws <-

          apparent_difference -
          optimism_difference

        tibble(

          comparison =
            specification$comparison,

          reference_model = ref,

          candidate_model = cand,

          metric = metric,

          apparent_improvement =
            apparent_difference,

          bootstrap_train_improvement =
            mean(train_difference),

          bootstrap_original_improvement =
            mean(test_difference),

          optimism_corrected_improvement =
            corrected_difference,

          optimism_mcse =
            sd(optimism_difference) /
            sqrt(B_VALID),

          correction_draw_sd =
            sd(corrected_draws),

          correction_draw_p025 =
            percentile(
              corrected_draws,
              0.025
            ),

          correction_draw_p975 =
            percentile(
              corrected_draws,
              0.975
            ),

          valid_repetitions =
            B_VALID
        )
      }
    )
  )
}

comparison_results <- bind_rows(

  comparison_list
)

# ------------------------------------------------------------
# 13. Calibration summary
# ------------------------------------------------------------

calibration_results <-

  performance_results |>

  filter(

    metric %in% c(

      "Calibration_slope",

      "Calibration_in_the_large_ms"
    )
  ) |>

  mutate(

    ideal_value = ifelse(

      metric == "Calibration_slope",

      1,

      0
    ),

    distance_from_ideal = abs(

      optimism_corrected -
        ideal_value
    )
  ) |>

  select(

    model_id,

    model,

    model_family,

    molecule,

    n,

    metric,

    ideal_value,

    apparent,

    optimism_signed,

    optimism_corrected,

    distance_from_ideal,

    optimism_mcse,

    valid_repetitions
  )

# ------------------------------------------------------------
# 14. Structural and numerical validation
# ------------------------------------------------------------

stopifnot(

  nrow(performance_results) ==
    K * M,

  nrow(bootstrap_contrasts) == 28L,

  nrow(comparison_results) ==
    nrow(comparisons) *
    length(comparison_metrics),

  nrow(calibration_results) == 34L,

  all(
    performance_results$n == N_ECG
  ),

  all(
    bootstrap_contrasts$n == N_ECG
  ),

  all(

    performance_results$valid_repetitions ==
      B_VALID
  ),

  all(

    bootstrap_contrasts$valid_repetitions ==
      B_VALID
  ),

  all(

    comparison_results$valid_repetitions ==
      B_VALID
  ),

  all(

    is.finite(
      performance_results$optimism_corrected
    )
  ),

  all(

    bootstrap_contrasts$bootstrap_ci_lower <=
      bootstrap_contrasts$bootstrap_ci_upper
  ),

  all(

    bootstrap_contrasts$sign_stability >= 0 &

    bootstrap_contrasts$sign_stability <= 1
  ),

  all(

    abs(

      performance_results$apparent -

        performance_results$optimism_signed -

        performance_results$optimism_corrected

    ) < 1e-10
  ),

  identical(

    as_tibble(readRDS(input_file)),

    source_data
  )
)

# Verify that paired improvement equals the
# difference between individually corrected
# performances calculated on shared draws.

for (j in seq_len(
  nrow(comparison_results)
)) {

  rr <- comparison_results[j, ]

  ref_corrected <- performance_results |>

    filter(

      model_id == rr$reference_model,

      metric == rr$metric
    ) |>

    pull(
      optimism_corrected
    )

  cand_corrected <- performance_results |>

    filter(

      model_id == rr$candidate_model,

      metric == rr$metric
    ) |>

    pull(
      optimism_corrected
    )

  direction <- if (

    rr$metric == "R_squared"

  ) 1 else -1

  expected <-

    direction *

    (
      cand_corrected -
        ref_corrected
    )

  stopifnot(

    length(expected) == 1L,

    abs(

      expected -

        rr$optimism_corrected_improvement

    ) < 1e-10
  )
}

cat("\nSTRUCTURAL VALIDATION: PASS\n")
cat("PAIRED COMPARISONS: PASS\n")
cat("ORIGINAL DATA INTEGRITY: PASS\n")

# ------------------------------------------------------------
# 15. Export aggregate results
#
# No resampling indices, patient-level
# predictions or individual data exported.
# ------------------------------------------------------------

tables <- list(

  bootstrap_reconstruction =
    reconstruction_results,

  bootstrap_model_status =
    status_results,

  bootstrap_run_summary =
    run_summary,

  bootstrap_performance =
    performance_results,

  bootstrap_contrasts =
    bootstrap_contrasts,

  bootstrap_model_comparisons =
    comparison_results,

  bootstrap_calibration =
    calibration_results
)

paths <- character()

for (nm in names(tables)) {

  path <- file.path(

    output_dir,

    paste0(nm, ".csv")
  )

  write.csv(

    tables[[nm]],

    path,

    row.names = FALSE,

    na = ""
  )

  Sys.chmod(

    path,

    mode = "0600"
  )

  paths <- c(

    paths,

    path
  )
}

stopifnot(

  all(file.exists(paths)),

  all(file.info(paths)$size > 0)
)

# ------------------------------------------------------------
# 16. Console output
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP4.3-B: BOOTSTRAP INTERNAL VALIDATION\n")
cat("========================================\n")

cat("\nRUN SUMMARY\n")

print(

  run_summary,

  n = Inf,

  width = Inf
)

cat("\nOPTIMISM-CORRECTED PERFORMANCE\n")

print(

  performance_results |>

    filter(
      metric %in% comparison_metrics
    ) |>

    select(

      model_id,

      metric,

      apparent,

      optimism_signed,

      optimism_corrected,

      optimism_mcse
    ),

  n = Inf,

  width = Inf
)

cat("\nBOOTSTRAP COEFFICIENT CONTRASTS\n")

print(

  bootstrap_contrasts |>

    select(

      model_id,

      contrast,

      ols_estimate,

      mm_estimate,

      bootstrap_mean,

      bootstrap_bias,

      bootstrap_ci_lower,

      bootstrap_ci_upper,

      sign_stability
    ),

  n = Inf,

  width = Inf
)

cat("\nPAIRED MODEL COMPARISONS\n")

print(

  comparison_results |>

    select(

      comparison,

      reference_model,

      candidate_model,

      metric,

      apparent_improvement,

      optimism_corrected_improvement
    ),

  n = Inf,

  width = Inf
)

cat("\nCALIBRATION RESULTS\n")

print(

  calibration_results |>

    select(

      model_id,

      metric,

      apparent,

      optimism_corrected,

      distance_from_ideal
    ),

  n = Inf,

  width = Inf
)

# ------------------------------------------------------------
# 17. Analytical notes
# ------------------------------------------------------------

notes <- c(

  "Full cohort: 130 independent participants.",

  "QTc models include all 102 ECG-available observations.",

  "Recorded QTc remains the provisional endpoint.",

  "The bootstrap preserves the original ECG group counts.",

  "No permanent participant exclusion was performed.",

  "All models use identical bootstrap resampling indices.",

  "Rank-deficient repetitions are explicitly reported.",

  "Paired comparisons use shared successful repetitions.",

  "At least 95% of repetitions must be jointly valid.",

  "Optimism correction uses bootstrap training minus original-sample performance.",

  "R-squared is defined as one minus SSE divided by SST.",

  "Negative corrected R-squared values are not truncated.",

  "RMSE and MAE are reported in milliseconds.",

  "Calibration slope has an ideal value of one.",

  "Calibration-in-the-large is mean observed minus mean predicted.",

  "Calibration-in-the-large has an ideal value of zero.",

  "Coefficient intervals are nominal 95% percentile intervals.",

  "Bootstrap intervals refer to OLS coefficients, not MM coefficients.",

  "Coefficient sign stability is descriptive, not a p-value.",

  "Percentiles of correction draws describe variability, not formal confidence intervals for corrected performance.",

  "MCSE describes Monte Carlo error, not population sampling uncertainty.",

  "Positive paired improvement favors the candidate model.",

  "The two interaction-versus-genetic comparisons assess the full molecular main-effect and interaction contribution together.",

  "The validation conditions on fixed candidate model formulas.",

  "The entire preceding exploratory model-selection process is not validated.",

  "Internal validation is conditional on the observed ECG-available population and case-control composition.",

  "ECG missingness and measurement limitations remain unresolved.",

  "No external clinical validation was performed.",

  "No SCD prediction was attempted.",

  "No individual predictions or resampling indices were exported."
)

cat("\nANALYTICAL NOTES\n")

cat(

  paste0(

    "- ",

    notes,

    collapse = "\n"
  )
)

cat("\n\nEXPORTED FILES\n")

cat(

  paste(

    paths,

    collapse = "\n"
  )
)

cat("\n\nBOOTSTRAP INTERNAL VALIDATION: PASS\n")

# ============================================================
# End of script
# ============================================================
