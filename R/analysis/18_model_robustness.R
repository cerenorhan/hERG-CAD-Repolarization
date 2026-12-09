
# ============================================================
# Project: hERG-CAD-Repolarization
# WP4.3-A: Model robustness assessment
#
# Full cohort: n = 130
# ECG observations: n = 102
#
# 17 reconstructed OLS models
# 8 robust MM regression models
# Multicollinearity assessment
# 8 nonlinear model comparisons
#
# Primary endpoint: Recorded QTc
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(sandwich)
})

stopifnot(
  requireNamespace("MASS", quietly = TRUE)
)

options(
  contrasts = c(
    "contr.treatment",
    "contr.poly"
  )
)

Sys.umask("0077")

set.seed(20261202)

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

N_FULL <- 130L
N_ECG <- 102L

input_file <-
  "data/processed/herg_cad_clean.rds"

interaction_dir <-
  "results/statistics/integrated_interaction"

output_dir <-
  "results/statistics/model_robustness"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(input_file)
)

source_data <- as_tibble(
  readRDS(input_file)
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

stopifnot(
  nrow(source_data) == N_FULL,
  all(required %in% names(source_data)),
  !anyNA(source_data$record_id),
  anyDuplicated(source_data$record_id) == 0L,
  all(is.finite(source_data$herg1a_expression)),
  all(is.finite(source_data$herg1b_expression)),
  all(source_data$herg1a_expression > 0),
  all(source_data$herg1b_expression > 0)
)

# ------------------------------------------------------------
# 2. Cohort preparation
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
  all(dat$heart_rate_bpm > 0),
  all(dat$qt_ms > 0),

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

cat("\nDATA VALIDATION: PASS\n")
cat("FULL COHORT:", N_FULL, "\n")
cat("ECG AVAILABLE:", N_ECG, "\n\n")

print(
  table(dat$group, dat$genotype)
)

# ------------------------------------------------------------
# 3. WP4.1 model reconstruction
# ------------------------------------------------------------

A_formulas <- list(

  A0 = y ~
    group + age_centered + sex,

  A1 = y ~
    group + age_centered + sex +
    genotype,

  A2a = y ~
    group + age_centered + sex + a,

  A2b = y ~
    group + age_centered + sex + b,

  A2c = y ~
    group + age_centered + sex + balance,

  A3 = y ~
    group + age_centered + sex + a + b,

  A4 = y ~
    group + age_centered + sex +
    genotype + a + b,

  A0H = y ~
    group + age_centered + sex +
    hr_centered,

  A1H = y ~
    group + age_centered + sex +
    genotype + hr_centered,

  A3H = y ~
    group + age_centered + sex +
    a + b + hr_centered,

  A5 = y ~
    group + age_centered + sex +
    genotype + a + b + hr_centered
)

models <- list()
model_data <- list()
model_meta <- list()

for (m in names(A_formulas)) {

  models[[m]] <- lm(
    A_formulas[[m]],
    data = dat,
    na.action = na.fail
  )

  model_data[[m]] <- dat

  model_meta[[m]] <- tibble(
    model_id = m,
    model = m,
    model_family = "Integrated regression",
    molecule = "Multiple / clinical"
  )
}

# ------------------------------------------------------------
# 4. WP4.2 model reconstruction
# ------------------------------------------------------------

molecular_variables <- c(

  hERG1a = "a",

  hERG1b = "b",

  Balance = "balance"
)

molecular_labels <- c(

  hERG1a = "hERG1a",

  hERG1b = "hERG1b",

  Balance = "Relative isoform balance"
)

I_formulas <- list(

  I3 = y ~
    group * x +
    age_centered + sex + genotype,

  I5 = y ~
    group * x +
    age_centered + sex + genotype +
    hr_centered + group:hr_centered
)

for (mol in names(molecular_variables)) {

  dd <- dat

  dd$x <- dd[[
    molecular_variables[[mol]]
  ]]

  for (m in names(I_formulas)) {

    id <- paste(
      m, mol,
      sep = "_"
    )

    models[[id]] <- lm(
      I_formulas[[m]],
      data = dd,
      na.action = na.fail
    )

    model_data[[id]] <- dd

    model_meta[[id]] <- tibble(

      model_id = id,

      model = m,

      model_family =
        "Molecular interaction",

      molecule =
        unname(molecular_labels[[mol]])
    )
  }
}

stopifnot(
  length(models) == 17L
)

meta <- bind_rows(model_meta)

for (id in names(models)) {

  fit <- models[[id]]

  X <- model.matrix(fit)

  stopifnot(
    nobs(fit) == N_ECG,
    fit$rank == ncol(X),
    all(is.finite(coef(fit))),
    all(hatvalues(fit) < 1 - 1e-10)
  )

  cat(id, ": RECONSTRUCTION PASS\n")
}

# ------------------------------------------------------------
# 5. Verify earlier model results
# ------------------------------------------------------------

# WP4.1 values previously displayed in the figures.
# These are rounded values, not full-precision references.

reference_r2 <- c(

  A0 = 0.576,

  A1 = 0.617,

  A2a = 0.586,

  A2b = 0.576,

  A2c = 0.579,

  A3 = 0.586,

  A4 = 0.634,

  A0H = 0.689,

  A1H = 0.713,

  A3H = 0.710,

  A5 = 0.735
)

reconstruction_A <- bind_rows(

  lapply(
    names(reference_r2),

    function(id) {

      current <- summary(
        models[[id]]
      )$r.squared

      reference <- reference_r2[[id]]

      tibble(

        model_id = id,

        metric = "R-squared",

        reference = reference,

        reconstructed = current,

        absolute_error =
          abs(round(current, 3) - reference),

        comparison_precision =
          "Rounded to 3 decimals"
      )
    }
  )
)

# Additional coefficient-level checks for A4 and A5.

reference_beta <- tribble(

  ~model_id, ~term, ~reference,

  "A4", "a", -1.34,

  "A4", "b", -0.43,

  "A4", "genotypeAC", 11.05,

  "A4", "genotypeCC", 11.75,

  "A5", "a", -1.65,

  "A5", "b", 0.28,

  "A5", "genotypeAC", 8.52,

  "A5", "genotypeCC", 5.05
)

reconstruction_beta <- bind_rows(

  lapply(
    seq_len(nrow(reference_beta)),

    function(i) {

      id <- reference_beta$model_id[i]

      term <- reference_beta$term[i]

      reference <- reference_beta$reference[i]

      stopifnot(
        term %in% names(coef(models[[id]]))
      )

      current <- coef(models[[id]])[[term]]

      tibble(

        model_id = id,

        metric = term,

        reference = reference,

        reconstructed = current,

        absolute_error =
          abs(round(current, 2) - reference),

        comparison_precision =
          "Rounded to 2 decimals"
      )
    }
  )
)

# WP4.2: full-precision CSV verification.

ref_file <- file.path(
  interaction_dir,
  "integrated_interaction_effects.csv"
)

diag_file <- file.path(
  interaction_dir,
  "integrated_interaction_diagnostics.csv"
)

stopifnot(
  file.exists(ref_file),
  file.exists(diag_file)
)

ref_effects <- as_tibble(
  read.csv(ref_file)
)

ref_diag <- as_tibble(
  read.csv(diag_file)
)

interaction_ids <- meta$model_id[
  meta$model_family ==
    "Molecular interaction"
]

reconstruction_I <- bind_rows(

  lapply(
    interaction_ids,

    function(id) {

      info <- meta |>
        filter(model_id == id)

      fit <- models[[id]]

      er <- ref_effects |>

        filter(
          phenotype == "Recorded QTc",
          model == info$model,
          molecule == info$molecule
        )

      dr <- ref_diag |>

        filter(
          phenotype == "Recorded QTc",
          model == info$model,
          molecule == info$molecule
        )

      stopifnot(
        nrow(er) == 1L,
        nrow(dr) == 1L,
        er$n == N_ECG,
        dr$n == N_ECG
      )

      V <- sandwich::vcovHC(
        fit,
        type = "HC3"
      )

      current <- c(

        coef(fit)[["groupCAD:x"]],

        sqrt(
          V["groupCAD:x", "groupCAD:x"]
        ),

        summary(fit)$r.squared,

        max(cooks.distance(fit)),

        max(hatvalues(fit))
      )

      reference <- c(

        er$estimate,

        er$robust_se,

        dr$r_squared,

        dr$maximum_cooks_distance,

        dr$maximum_leverage
      )

      tibble(

        model_id = id,

        metric = c(
          "Interaction coefficient",
          "Interaction HC3 SE",
          "R-squared",
          "Maximum Cooks distance",
          "Maximum leverage"
        ),

        reference = reference,

        reconstructed = current,

        absolute_error =
          abs(current - reference),

        comparison_precision =
          "Full precision"
      )
    }
  )
)

reconstruction_results <- bind_rows(

  reconstruction_A,

  reconstruction_beta,

  reconstruction_I
) |>

  mutate(

    validation = if_else(

      absolute_error < 1e-8,

      "PASS",

      "REVIEW"
    )
  )

if (any(reconstruction_results$validation != "PASS")) {

  print(
    reconstruction_results |>
      filter(validation != "PASS"),

    n = Inf,
    width = Inf
  )

  stop(
    "Model reconstruction differs from previous results."
  )
}

cat("\nMODEL RECONSTRUCTION VALIDATION: PASS\n")

# ------------------------------------------------------------
# 6. Robust inference utilities
# ------------------------------------------------------------

unit_contrast <- function(fit, term) {

  nm <- names(coef(fit))

  stopifnot(
    term %in% nm
  )

  L <- setNames(
    numeric(length(nm)),
    nm
  )

  L[term] <- 1

  L
}

hc3_contrast <- function(fit, V, L) {

  estimate <- sum(
    L * coef(fit)
  )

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

  tibble(

    ols_estimate = estimate,

    ols_hc3_se = se,

    ols_ci_lower =
      estimate - critical * se,

    ols_ci_upper =
      estimate + critical * se,

    ols_p = 2 * pt(
      abs(estimate / se),
      df = df,
      lower.tail = FALSE
    )
  )
}

# ------------------------------------------------------------
# 7. Key contrast definitions
# ------------------------------------------------------------

get_contrasts <- function(fit, id) {

  if (id %in% c("A4", "A5")) {

    L_ac <- unit_contrast(
      fit, "genotypeAC"
    )

    L_cc <- unit_contrast(
      fit, "genotypeCC"
    )

    return(

      list(

        "AC vs AA" = L_ac,

        "CC vs AA" = L_cc,

        "AC vs CC" = L_ac - L_cc,

        "hERG1a slope" =
          unit_contrast(fit, "a"),

        "hERG1b slope" =
          unit_contrast(fit, "b")
      )
    )
  }

  L_control <- unit_contrast(
    fit, "x"
  )

  L_interaction <- unit_contrast(
    fit, "groupCAD:x"
  )

  list(

    "Control molecular slope" =
      L_control,

    "CAD molecular slope" =
      L_control + L_interaction,

    "CAD minus Control molecular slope" =
      L_interaction
  )
}

selected_models <- c(
  "A4",
  "A5",
  interaction_ids
)

stopifnot(
  length(selected_models) == 8L
)

# ------------------------------------------------------------
# 8. Robust MM regression
#
# All 102 observations enter each fit.
# Robust weights are not exclusion criteria.
#
# MM estimates are reported descriptively.
# OLS-HC3 intervals remain the primary inference.
# ------------------------------------------------------------

mm_effect_list <- list()
mm_fit_list <- list()
mm_weight_list <- list()

for (i in seq_along(selected_models)) {

  id <- selected_models[i]

  fit <- models[[id]]

  dd <- model_data[[id]]

  X <- model.matrix(fit)

  yy <- model.response(
    model.frame(fit)
  )

  V <- sandwich::vcovHC(
    fit,
    type = "HC3"
  )

  set.seed(20261202 + i)

  warning_messages <- character()

  error_message <- NA_character_

  mm <- tryCatch(

    withCallingHandlers(

      MASS::rlm(

        x = X,

        y = yy,

        method = "MM",

        maxit = 200,

        acc = 1e-7,

        lqs.control = list(
          nsamp = 500L
        )
      ),

      warning = function(w) {

        warning_messages <<- c(
          warning_messages,
          conditionMessage(w)
        )

        invokeRestart("muffleWarning")
      }
    ),

    error = function(e) {

      error_message <<-
        conditionMessage(e)

      NULL
    }
  )

  valid_fit <- !is.null(mm) &&
    isTRUE(mm$converged) &&
    length(coef(mm)) == ncol(X) &&
    all(is.finite(coef(mm))) &&
    length(mm$w) == N_ECG &&
    all(is.finite(mm$w)) &&
    all(mm$w >= 0) &&
    is.finite(mm$s) &&
    mm$s > 0

  if (valid_fit) {

    stopifnot(
      identical(
        names(coef(mm)),
        names(coef(fit))
      )
    )

    beta_mm <- coef(mm)

    robust_weights <- as.numeric(mm$w)

  } else {

    beta_mm <- setNames(
      rep(NA_real_, ncol(X)),
      colnames(X)
    )

    robust_weights <- rep(
      NA_real_,
      N_ECG
    )
  }

  # Model-level robust fitting summary.

  mm_fit_list[[id]] <- tibble(

    model_id = id,

    n = N_ECG,

    converged = valid_fit,

    robust_scale =
      if (valid_fit) mm$s else NA_real_,

    iterations =
      if (!is.null(mm)) {
        length(mm$conv)
      } else {
        NA_integer_
      },

    minimum_weight =
      if (valid_fit) {
        min(robust_weights)
      } else {
        NA_real_
      },

    median_weight =
      if (valid_fit) {
        median(robust_weights)
      } else {
        NA_real_
      },

    n_weight_below_0_5 =
      if (valid_fit) {
        sum(robust_weights < 0.5)
      } else {
        NA_integer_
      },

    n_zero_weight =
      if (valid_fit) {
        sum(robust_weights <= 1e-12)
      } else {
        NA_integer_
      },

    warnings = paste(
      unique(warning_messages),
      collapse = " | "
    ),

    error = error_message
  )

  # Aggregate weight summaries only.

  for (g in levels(dd$group)) {

    ww <- robust_weights[
      dd$group == g
    ]

    mm_weight_list[[
      paste(id, g, sep = "_")
    ]] <- tibble(

      model_id = id,

      group = g,

      n_group = length(ww),

      converged = valid_fit,

      mean_weight =
        if (valid_fit) mean(ww) else NA_real_,

      median_weight =
        if (valid_fit) median(ww) else NA_real_,

      minimum_weight =
        if (valid_fit) min(ww) else NA_real_,

      n_weight_below_0_5 =
        if (valid_fit) {
          sum(ww < 0.5)
        } else {
          NA_integer_
        },

      n_zero_weight =
        if (valid_fit) {
          sum(ww <= 1e-12)
        } else {
          NA_integer_
        }
    )
  }

  # Compare corresponding OLS and MM contrasts.

  contrasts <- get_contrasts(
    fit, id
  )

  mm_effect_list[[id]] <- bind_rows(

    lapply(
      names(contrasts),

      function(cn) {

        L <- contrasts[[cn]]

        ols <- hc3_contrast(
          fit, V, L
        )

        mm_estimate <- if (valid_fit) {

          sum(L * beta_mm)

        } else {

          NA_real_
        }

        bind_cols(

          tibble(
            model_id = id,
            contrast = cn,
            n = N_ECG,
            mm_converged = valid_fit
          ),

          ols

        ) |>

          mutate(

            mm_estimate = mm_estimate,

            mm_minus_ols =
              mm_estimate - ols_estimate,

            absolute_shift =
              abs(mm_minus_ols),

            shift_in_ols_se_units =
              absolute_shift / ols_hc3_se,

            direction_retained =
              sign(mm_estimate) ==
              sign(ols_estimate),

            mm_within_ols_ci =
              mm_estimate >= ols_ci_lower &
              mm_estimate <= ols_ci_upper
          )
      }
    )
  )

  cat(

    id,

    ": MM",

    if (valid_fit) "PASS" else "REVIEW",

    "\n"
  )
}

mm_effects <- bind_rows(
  mm_effect_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

mm_fit_summary <- bind_rows(
  mm_fit_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

mm_weights <- bind_rows(
  mm_weight_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

# ------------------------------------------------------------
# 9. Multicollinearity assessment
#
# Column-level VIF for all models.
#
# Term-level GVIF for noninteraction models.
#
# Scaled-design condition number for all models.
# ------------------------------------------------------------

vif_list <- list()
gvif_list <- list()
collinearity_list <- list()

log_determinant <- function(M) {

  if (nrow(M) == 0L) {
    return(0)
  }

  ans <- determinant(
    M,
    logarithm = TRUE
  )

  stopifnot(
    ans$sign > 0
  )

  as.numeric(ans$modulus)
}

for (id in names(models)) {

  fit <- models[[id]]

  X <- model.matrix(fit)

  index <- colnames(X) != "(Intercept)"

  Z <- X[, index, drop = FALSE]

  stopifnot(
    all(apply(Z, 2, sd) > 0)
  )

  correlation_matrix <- cor(Z)

  inverse_correlation <- solve(
    correlation_matrix
  )

  vif <- diag(
    inverse_correlation
  )

  stopifnot(
    all(is.finite(vif)),
    all(vif >= 1 - 1e-8)
  )

  assignment <- attr(
    X, "assign"
  )[index]

  terms <- attr(
    terms(fit),
    "term.labels"
  )

  vif_list[[id]] <- tibble(

    model_id = id,

    n = N_ECG,

    column = colnames(Z),

    term = terms[assignment],

    VIF = as.numeric(vif),

    tolerance = 1 / VIF
  )

  singular_values <- svd(
    scale(Z),
    nu = 0,
    nv = 0
  )$d

  condition_number <-
    max(singular_values) /
    min(singular_values)

  stopifnot(
    is.finite(condition_number)
  )

  collinearity_list[[id]] <- tibble(

    model_id = id,

    n = N_ECG,

    n_predictor_columns =
      ncol(Z),

    maximum_vif = max(vif),

    median_vif = median(vif),

    n_vif_above_5 =
      sum(vif > 5),

    n_vif_above_10 =
      sum(vif > 10),

    scaled_condition_number =
      condition_number
  )

  # GVIF is restricted to models without interactions.

  if (id %in% names(A_formulas)) {

    C <- cov2cor(
      vcov(fit)[index, index, drop = FALSE]
    )

    gvif_list[[id]] <- bind_rows(

      lapply(
        seq_along(terms),

        function(j) {

          a_index <- which(
            assignment == j
          )

          b_index <- which(
            assignment != j
          )

          df_term <- length(a_index)

          gvif <- exp(

            log_determinant(
              C[a_index, a_index, drop = FALSE]
            ) +

            log_determinant(
              C[b_index, b_index, drop = FALSE]
            ) -

            log_determinant(C)
          )

          adjusted_gvif <-
            gvif^(1 / (2 * df_term))

          stopifnot(
            is.finite(gvif),
            gvif >= 1 - 1e-8
          )

          tibble(

            model_id = id,

            n = N_ECG,

            term = terms[j],

            df = df_term,

            GVIF = gvif,

            adjusted_GVIF =
              adjusted_gvif
          )
        }
      )
    )
  }
}

vif_results <- bind_rows(
  vif_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

gvif_results <- bind_rows(
  gvif_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

collinearity_results <- bind_rows(
  collinearity_list
) |>

  left_join(
    meta,
    by = "model_id"
  )

cat("\nMULTICOLLINEARITY ASSESSMENT: PASS\n")

# ------------------------------------------------------------
# 10. Nonlinearity assessment
#
# A4/A5:
# Add quadratic terms for both isoforms.
#
# I3/I5:
# Add a molecular quadratic term and its
# interaction with CAD status.
#
# Joint HC3 Wald test of the two added terms.
#
# No automated model selection.
# ------------------------------------------------------------

nonlinear_list <- list()

for (id in selected_models) {

  reduced <- models[[id]]

  dd <- model_data[[id]]

  full_formula <- if (
    id %in% c("A4", "A5")
  ) {

    update(
      formula(reduced),
      . ~ . + I(a^2) + I(b^2)
    )

  } else {

    update(
      formula(reduced),
      . ~ . + I(x^2) + group:I(x^2)
    )
  }

  full <- lm(

    full_formula,

    data = dd,

    na.action = na.fail
  )

  Xr <- model.matrix(reduced)

  Xf <- model.matrix(full)

  stopifnot(

    nobs(reduced) == N_ECG,

    nobs(full) == N_ECG,

    full$rank == ncol(Xf),

    full$rank - reduced$rank == 2L,

    identical(
      rownames(Xr),
      rownames(Xf)
    ),

    all(
      colnames(Xr) %in% colnames(Xf)
    ),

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

  stopifnot(
    length(added_terms) == 2L
  )

  beta <- coef(full)[added_terms]

  V <- sandwich::vcovHC(
    full,
    type = "HC3"
  )

  V_block <- V[
    added_terms,
    added_terms,
    drop = FALSE
  ]

  stopifnot(
    all(is.finite(V_block))
  )

  W <- as.numeric(

    crossprod(
      beta,
      solve(V_block, beta)
    )
  )

  numerator_df <- length(beta)

  denominator_df <- df.residual(full)

  F_stat <- W / numerator_df

  p_value <- pf(

    F_stat,

    df1 = numerator_df,

    df2 = denominator_df,

    lower.tail = FALSE
  )

  r2_reduced <- summary(
    reduced
  )$r.squared

  r2_full <- summary(
    full
  )$r.squared

  delta_r2 <- r2_full - r2_reduced

  partial_r2 <-

    (deviance(reduced) - deviance(full)) /

    deviance(reduced)

  stopifnot(

    is.finite(p_value),

    delta_r2 >= -1e-10,

    partial_r2 >= -1e-10,

    abs(

      partial_r2 -

        delta_r2 / (1 - r2_reduced)

    ) < 1e-8
  )

  nonlinear_list[[id]] <- tibble(

    model_id = id,

    n = N_ECG,

    added_terms = paste(
      added_terms,
      collapse = " + "
    ),

    numerator_df = numerator_df,

    denominator_df = denominator_df,

    wald_F = F_stat,

    p_value = p_value,

    reduced_r_squared = r2_reduced,

    nonlinear_r_squared = r2_full,

    incremental_r_squared = delta_r2,

    partial_r_squared = partial_r2,

    reduced_AIC = AIC(reduced),

    nonlinear_AIC = AIC(full),

    delta_AIC =
      AIC(full) - AIC(reduced),

    reduced_BIC = BIC(reduced),

    nonlinear_BIC = BIC(full),

    delta_BIC =
      BIC(full) - BIC(reduced),

    maximum_leverage =
      max(hatvalues(full)),

    maximum_cooks_distance =
      max(cooks.distance(full))
  )

  cat(id, ": NONLINEAR MODEL PASS\n")
}

nonlinearity_results <- bind_rows(

  nonlinear_list
) |>

  mutate(

    p_fdr = p.adjust(
      p_value,
      method = "BH"
    ),

    significant =
      p_fdr < 0.05,

    n_tests_in_family = n()
  ) |>

  left_join(
    meta,
    by = "model_id"
  )

# ------------------------------------------------------------
# 11. Model performance references
#
# Apparent performance only.
# Bootstrap correction is performed in WP4.3-B.
# ------------------------------------------------------------

performance_results <- bind_rows(

  lapply(
    names(models),

    function(id) {

      fit <- models[[id]]

      K <- attr(
        logLik(fit),
        "df"
      )

      aic <- AIC(fit)

      tibble(

        model_id = id,

        n = nobs(fit),

        n_parameters = fit$rank,

        formula = paste(
          deparse(formula(fit)),
          collapse = " "
        ),

        r_squared =
          summary(fit)$r.squared,

        adjusted_r_squared =
          summary(fit)$adj.r.squared,

        rmse =
          sqrt(mean(residuals(fit)^2)),

        mae =
          mean(abs(residuals(fit))),

        AIC = aic,

        AICc = aic +
          2 * K * (K + 1) /
          (N_ECG - K - 1),

        BIC = BIC(fit),

        maximum_cooks_distance =
          max(cooks.distance(fit)),

        maximum_leverage =
          max(hatvalues(fit))
      )
    }
  )
) |>

  left_join(
    meta,
    by = "model_id"
  )

# ------------------------------------------------------------
# 12. Structural validation
# ------------------------------------------------------------

stopifnot(

  nrow(reconstruction_results) == 49L,

  nrow(mm_effects) == 28L,

  nrow(mm_fit_summary) == 8L,

  nrow(mm_weights) == 16L,

  nrow(collinearity_results) == 17L,

  nrow(nonlinearity_results) == 8L,

  nrow(performance_results) == 17L,

  all(mm_effects$n == N_ECG),

  all(mm_fit_summary$n == N_ECG),

  all(vif_results$n == N_ECG),

  all(gvif_results$n == N_ECG),

  all(nonlinearity_results$n == N_ECG),

  all(performance_results$n == N_ECG),

  all(
    nonlinearity_results$p_fdr >= 0 &
    nonlinearity_results$p_fdr <= 1
  ),

  identical(
    as_tibble(readRDS(input_file)),
    source_data
  )
)

cat("\nSTRUCTURAL VALIDATION: PASS\n")
cat("ORIGINAL DATA INTEGRITY: PASS\n")

# ------------------------------------------------------------
# 13. Export aggregate results
# ------------------------------------------------------------

tables <- list(

  model_robustness_reconstruction =
    reconstruction_results,

  model_robustness_mm_effects =
    mm_effects,

  model_robustness_mm_fit_summary =
    mm_fit_summary,

  model_robustness_mm_weights =
    mm_weights,

  model_robustness_vif =
    vif_results,

  model_robustness_gvif =
    gvif_results,

  model_robustness_collinearity =
    collinearity_results,

  model_robustness_nonlinearity =
    nonlinearity_results,

  model_robustness_apparent_performance =
    performance_results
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

  paths <- c(paths, path)
}

stopifnot(
  all(file.exists(paths)),
  all(file.info(paths)$size > 0)
)

# ------------------------------------------------------------
# 14. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP4.3-A: MODEL ROBUSTNESS\n")
cat("========================================\n")

cat("\nMM REGRESSION: EFFECT STABILITY\n")

print(

  mm_effects |>

    select(

      model_id,

      contrast,

      ols_estimate,

      ols_ci_lower,

      ols_ci_upper,

      mm_estimate,

      mm_minus_ols,

      shift_in_ols_se_units,

      direction_retained,

      mm_within_ols_ci
    ),

  n = Inf,

  width = Inf
)

cat("\nMM REGRESSION: CONVERGENCE\n")

print(

  mm_fit_summary,

  n = Inf,

  width = Inf
)

cat("\nMM REGRESSION: GROUP WEIGHTS\n")

print(

  mm_weights,

  n = Inf,

  width = Inf
)

cat("\nMULTICOLLINEARITY SUMMARY\n")

print(

  collinearity_results |>

    select(

      model_id,

      n_predictor_columns,

      maximum_vif,

      median_vif,

      n_vif_above_5,

      n_vif_above_10,

      scaled_condition_number
    ),

  n = Inf,

  width = Inf
)

cat("\nGENERALIZED VIF: INTEGRATED MODELS\n")

print(

  gvif_results |>

    filter(model_id %in% c("A4", "A5")) |>

    select(

      model_id,

      term,

      df,

      GVIF,

      adjusted_GVIF
    ),

  n = Inf,

  width = Inf
)

cat("\nNONLINEARITY ASSESSMENT\n")

print(

  nonlinearity_results |>

    select(

      model_id,

      wald_F,

      p_value,

      p_fdr,

      incremental_r_squared,

      partial_r_squared,

      delta_AIC,

      delta_BIC
    ),

  n = Inf,

  width = Inf
)

cat("\nAPPARENT MODEL PERFORMANCE\n")

print(

  performance_results |>

    select(

      model_id,

      r_squared,

      adjusted_r_squared,

      rmse,

      mae,

      AICc,

      BIC
    ),

  n = Inf,

  width = Inf
)

cat("\nANALYTICAL NOTES\n")

notes <- c(

  "Independent full cohort: n = 130.",

  "All original models use all 102 ECG-available observations.",

  "Recorded QTc is the provisional primary endpoint.",

  "No permanent observation exclusion was performed.",

  "Robust MM regression is a sensitivity analysis.",

  "All observations enter the robust fitting procedure.",

  "MM residual weights may approach or equal zero.",

  "Robust weights are not used to modify the primary cohort.",

  "MM estimates are descriptive; no MM confidence intervals or p-values are reported.",

  "OLS-HC3 confidence intervals are nominal 95% intervals.",

  "The OLS versus MM coefficient comparison is descriptive.",

  "MM estimates within OLS intervals do not establish equivalence.",

  "Direction changes near zero should not be overinterpreted.",

  "Column-level VIF is dependent on predictor coding.",

  "GVIF is reported only for models without interaction terms.",

  "Adjusted GVIF is GVIF raised to 1/(2*df).",

  "Scaled-design condition numbers exclude the intercept.",

  "Collinearity measures are diagnostic, not automatic exclusion rules.",

  "Quadratic tests are exploratory assessments of nonlinearity.",

  "Eight nonlinear tests form one BH correction family.",

  "Nonsignificant quadratic tests do not prove linearity.",

  "No automatic nonlinear model selection was performed.",

  "WP4.1 reconstruction uses rounded figure references.",

  "WP4.2 reconstruction uses full-precision CSV references.",

  "Apparent performance is not externally validated performance.",

  "Bootstrap internal validation is deferred to WP4.3-B.",

  "ECG source-data limitations remain unresolved.",

  "No sudden cardiac death risk prediction was performed."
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

if (

  all(mm_fit_summary$converged) &&

  all(mm_fit_summary$warnings == "")

) {

  cat("\n\nMODEL ROBUSTNESS: PASS\n")

} else {

  cat(
    "\n\nMODEL ROBUSTNESS: COMPLETED WITH MM REVIEW\n"
  )
}

# ============================================================
# End of script
# ============================================================
