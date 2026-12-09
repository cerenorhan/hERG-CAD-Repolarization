
# ============================================================
# Project: hERG-CAD-Repolarization
# WP3.6: QT/QTc phenotype analysis
# Independent cohort: n = 130
# ECG-available individuals: n = 102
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

output_dir <- "results/statistics/ecg_phenotype"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

N_FULL <- 130L
N_ECG <- 102L

GROUPS <- c("Control", "CAD")
GENOTYPES <- c("AA", "AC", "CC")

stopifnot(
  file.exists(input_file),
  file.exists(ecg_file)
)

source_data <- as_tibble(readRDS(input_file))
ecg_source <- as_tibble(readRDS(ecg_file))

derived_variables <- c(
  "qtc_bazett_ms",
  "qtc_fridericia_ms",
  "qtc_framingham_ms",
  "qtc_hodges_ms"
)

original_variables <- c(
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

# ------------------------------------------------------------
# 2. Record alignment
# ------------------------------------------------------------

stopifnot(
  nrow(source_data) == N_FULL,
  nrow(ecg_source) == N_FULL,
  !anyNA(source_data$record_id),
  !anyNA(ecg_source$record_id),
  anyDuplicated(source_data$record_id) == 0L,
  anyDuplicated(ecg_source$record_id) == 0L,
  setequal(
    source_data$record_id,
    ecg_source$record_id
  ),
  all(
    derived_variables %in%
      names(ecg_source)
  )
)

ecg_aligned <- ecg_source[
  match(
    source_data$record_id,
    ecg_source$record_id
  ),
]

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

full_data <- bind_cols(
  source_data,
  ecg_aligned |>
    select(all_of(derived_variables))
) |>
  mutate(
    group = factor(group, levels = GROUPS),
    genotype = factor(
      k897t_genotype,
      levels = GENOTYPES
    ),
    sex = factor(
      sex,
      levels = c("Male", "Female")
    ),
    ecg_available =
      is.finite(qt_ms) &
      is.finite(qtc_recorded_ms) &
      is.finite(heart_rate_bpm)
  )

stopifnot(
  !anyNA(full_data$group),
  !anyNA(full_data$genotype),
  !anyNA(full_data$sex),
  all(is.finite(full_data$age_years)),
  sum(full_data$group == "CAD") == 58L,
  sum(full_data$group == "Control") == 72L,
  sum(full_data$ecg_available) == N_ECG
)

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
# 3. Verify QT correction formulas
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

stopifnot(all(formula_errors < 1e-8))

cat("\nDATA ALIGNMENT: PASS\n")
cat("QT CORRECTION FORMULAS: PASS\n")

cat("\nFULL COHORT:", nrow(full_data), "\n")
cat("ECG COHORT:", nrow(dat), "\n")

print(table(dat$group, dat$genotype))

# ------------------------------------------------------------
# 4. Phenotype specification
# ------------------------------------------------------------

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

  unit = c("ms", "ms", "bpm", rep("ms", 4)),

  role = c(
    "Primary",
    "Secondary",
    "Secondary",
    rep("Sensitivity", 4)
  ),

  is_qtc = c(TRUE, FALSE, FALSE, rep(TRUE, 4))
)

contrast_spec <- tibble(
  numerator = c("AC", "CC", "AC"),
  denominator = c("AA", "AA", "CC"),
  contrast = c(
    "AC vs AA",
    "CC vs AA",
    "AC vs CC"
  )
)

# ------------------------------------------------------------
# 5. ECG availability
# ------------------------------------------------------------

availability <- function(data, groups) {

  data |>
    group_by(across(all_of(groups))) |>
    summarise(
      n_total = n(),
      n_available = sum(ecg_available),
      n_missing = sum(!ecg_available),
      available_percent =
        100 * n_available / n_total,
      .groups = "drop"
    )
}

availability_group <- availability(
  full_data, "group"
)

availability_genotype <- availability(
  full_data, c("group", "genotype")
)

stopifnot(
  sum(availability_group$n_total) == N_FULL,
  sum(availability_group$n_available) == N_ECG,
  sum(availability_group$n_missing) == 28L,
  sum(availability_genotype$n_available) == N_ECG
)

# ------------------------------------------------------------
# 6. Descriptive statistics
# ------------------------------------------------------------

long_data <- dat |>
  select(
    group,
    genotype,
    all_of(phenotype_spec$variable)
  ) |>
  pivot_longer(
    cols = all_of(phenotype_spec$variable),
    names_to = "variable",
    values_to = "value"
  ) |>
  left_join(
    phenotype_spec,
    by = "variable"
  )

describe <- function(data, groups) {

  data |>
    group_by(across(all_of(groups))) |>
    summarise(
      n = n(),
      mean = mean(value),
      sd = sd(value),
      median = median(value),
      q1 = quantile(value, 0.25, names = FALSE),
      q3 = quantile(value, 0.75, names = FALSE),
      iqr = IQR(value),
      minimum = min(value),
      maximum = max(value),
      n_unique_values = n_distinct(value),
      .groups = "drop"
    )
}

descriptive_group <- describe(
  long_data,
  c("phenotype", "unit", "role", "group")
)

descriptive_genotype <- describe(
  long_data,
  c("phenotype", "unit", "role", "group", "genotype")
)

stopifnot(nrow(descriptive_group) == 14L)

# ------------------------------------------------------------
# 7. HC3 robust covariance
# ------------------------------------------------------------

vcov_hc3 <- function(fit) {

  X <- model.matrix(fit)
  e <- residuals(fit)
  h <- hatvalues(fit)

  stopifnot(
    fit$rank == ncol(X),
    nrow(X) == N_ECG,
    all(is.finite(e)),
    all(h < 1 - 1e-10)
  )

  bread <- solve(crossprod(X))
  scores <- X * (e / (1 - h))

  V <- bread %*% crossprod(scores) %*% bread
  V <- (V + t(V)) / 2

  dimnames(V) <- list(
    colnames(X),
    colnames(X)
  )

  stopifnot(all(is.finite(V)))

  V
}

# ------------------------------------------------------------
# 8. Standardized reference vectors
# ------------------------------------------------------------

reference_vector <- function(
  fit,
  group_value = NULL,
  genotype_value = NULL
) {

  nd <- dat

  if (!is.null(group_value)) {
    nd$group <- factor(
      rep(group_value, N_ECG),
      levels = GROUPS
    )
  }

  if (!is.null(genotype_value)) {
    nd$genotype <- factor(
      rep(genotype_value, N_ECG),
      levels = GENOTYPES
    )
  }

  X <- model.matrix(
    delete.response(terms(fit)),
    data = nd,
    contrasts.arg = fit$contrasts,
    xlev = fit$xlevels
  )

  X <- X[, names(coef(fit)), drop = FALSE]

  stopifnot(
    nrow(X) == N_ECG,
    all(is.finite(X))
  )

  colMeans(X)
}

# ------------------------------------------------------------
# 9. Robust contrast estimation
# ------------------------------------------------------------

estimate_contrast <- function(fit, V, L) {

  L <- as.numeric(L)

  estimate <- sum(L * coef(fit))

  variance <- as.numeric(
    crossprod(L, V %*% L)
  )

  stopifnot(
    is.finite(variance),
    variance >= -1e-10
  )

  se <- sqrt(max(0, variance))
  df <- df.residual(fit)
  critical <- qt(0.975, df)

  statistic <- if (se > 0) {
    estimate / se
  } else {
    NA_real_
  }

  p <- if (is.finite(statistic)) {
    2 * pt(
      abs(statistic),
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
    ci_lower = estimate - critical * se,
    ci_upper = estimate + critical * se,
    t_statistic = statistic,
    inference_df = df,
    p_value = p,
    variance_estimator = "HC3"
  )
}

joint_wald <- function(fit, V, L) {

  L <- as.matrix(L)

  difference <- L %*% coef(fit)
  covariance <- L %*% V %*% t(L)

  df1 <- nrow(L)
  df2 <- df.residual(fit)

  stopifnot(qr(L)$rank == df1)

  if (qr(covariance)$rank < df1) {

    return(tibble(
      n = nobs(fit),
      f_statistic = NA_real_,
      df1 = df1,
      df2 = df2,
      p_value = NA_real_,
      test_status = "Singular contrast covariance"
    ))
  }

  F_value <- as.numeric(
    crossprod(
      difference,
      solve(covariance, difference)
    )
  ) / df1

  tibble(
    n = nobs(fit),
    f_statistic = F_value,
    df1 = df1,
    df2 = df2,
    p_value = pf(
      F_value,
      df1,
      df2,
      lower.tail = FALSE
    ),
    test_status = "Estimable"
  )
}

# ------------------------------------------------------------
# 10. Model diagnostics
# ------------------------------------------------------------

model_diagnostics <- function(fit) {

  N <- nobs(fit)
  P <- length(coef(fit))

  cook <- cooks.distance(fit)
  leverage <- hatvalues(fit)
  studentized <- rstudent(fit)

  shapiro_p <- if (
    length(unique(residuals(fit))) > 1L
  ) {
    shapiro.test(residuals(fit))$p.value
  } else {
    NA_real_
  }

  tibble(
    n = N,
    n_parameters = P,
    residual_df = df.residual(fit),
    model_rank = fit$rank,
    r_squared = summary(fit)$r.squared,
    adjusted_r_squared =
      summary(fit)$adj.r.squared,
    residual_sd = sigma(fit),
    residual_shapiro_p = shapiro_p,
    maximum_cooks_distance = max(cook),
    cooks_reference = 4 / N,
    n_cooks_flagged = sum(cook > 4 / N),
    maximum_leverage = max(leverage),
    leverage_reference = 2 * P / N,
    n_high_leverage =
      sum(leverage > 2 * P / N),
    n_abs_studentized_above_3 =
      sum(abs(studentized) > 3, na.rm = TRUE),
    maximum_absolute_studentized =
      max(abs(studentized), na.rm = TRUE),
    model_status = "Estimable"
  )
}

# ------------------------------------------------------------
# 11. Result containers
# ------------------------------------------------------------

clinical_list <- list()
omnibus_list <- list()
contrast_list <- list()
interaction_list <- list()
means_list <- list()
coefficient_list <- list()
diagnostic_list <- list()

cell_counts <- table(
  dat$group,
  dat$genotype
)

interaction_available <- all(cell_counts >= 2L)

if (!interaction_available) {

  cat(
    "\nWARNING: At least one genotype-by-group",
    "cell contains fewer than two observations.\n"
  )

  cat(
    "G2 interaction models will be skipped",
    "to avoid unsupported HC3 inference.\n"
  )
}

# ------------------------------------------------------------
# 12. Fit clinical and genetic models
# ------------------------------------------------------------

for (i in seq_len(nrow(phenotype_spec))) {

  ph <- phenotype_spec$phenotype[i]
  vn <- phenotype_spec$variable[i]
  un <- phenotype_spec$unit[i]
  rl <- phenotype_spec$role[i]

  model_data <- dat
  model_data$response <- model_data[[vn]]

  formulas <- list(
    C0 = response ~ group,
    C1 = response ~ group + age_centered + sex
  )

  if (vn != "heart_rate_bpm") {

    formulas$C2 <-
      response ~ group +
      age_centered + sex + hr_centered
  }

  if (phenotype_spec$is_qtc[i]) {

    formulas$G0 <- response ~ genotype

    formulas$G1 <-
      response ~ genotype +
      group + age_centered + sex

    if (interaction_available) {

      formulas$G2 <-
        response ~ genotype * group +
        age_centered + sex
    }
  }

  for (md in names(formulas)) {

    key <- paste(ph, md, sep = "_")

    fit <- lm(
      formulas[[md]],
      data = model_data,
      na.action = na.fail
    )

    stopifnot(nobs(fit) == N_ECG)

    if (
      fit$rank != length(coef(fit)) ||
      any(hatvalues(fit) >= 1 - 1e-10)
    ) {

      diagnostic_list[[key]] <- tibble(
        phenotype = ph,
        model = md,
        n = nobs(fit),
        model_rank = fit$rank,
        model_status =
          "Not estimable: rank or leverage"
      )

      if (md == "G2") {

        cat(key, ": NOT ESTIMABLE\n")
        next
      }

      stop("Unsupported model: ", key)
    }

    V <- vcov_hc3(fit)

    diagnostic_list[[key]] <-
      model_diagnostics(fit) |>
      mutate(
        phenotype = ph,
        model = md,
        .before = 1
      )

    coefficient_list[[key]] <- bind_rows(
      lapply(
        seq_along(coef(fit)),
        function(j) {

          L <- rep(0, length(coef(fit)))
          L[j] <- 1

          estimate_contrast(fit, V, L) |>
            mutate(
              phenotype = ph,
              model = md,
              term = names(coef(fit))[j],
              unit = un,
              .before = 1
            )
        }
      )
    )

    # Clinical group contrasts

    if (md %in% c("C0", "C1", "C2")) {

      cad <- reference_vector(
        fit, group_value = "CAD"
      )

      ctrl <- reference_vector(
        fit, group_value = "Control"
      )

      clinical_list[[key]] <-
        estimate_contrast(fit, V, cad - ctrl) |>
        mutate(
          phenotype = ph,
          unit = un,
          role = rl,
          model = md,
          contrast = "CAD vs Control",
          test_family = paste(md, rl),
          analysis_role = case_when(
            md == "C1" & rl == "Primary" ~
              "Primary clinical comparison",
            md == "C1" & rl == "Secondary" ~
              "Secondary clinical comparison",
            md == "C0" ~
              "Unadjusted supportive analysis",
            md == "C2" ~
              "Heart-rate-conditional sensitivity",
            TRUE ~
              "Alternative correction sensitivity"
          ),
          .before = 1
        )

      if (md == "C1") {

        for (g in GROUPS) {

          L <- reference_vector(
            fit,
            group_value = g
          )

          est <- estimate_contrast(fit, V, L)

          means_list[[
            paste(key, g, sep = "_")
          ]] <- tibble(
            phenotype = ph,
            unit = un,
            role = rl,
            model = md,
            group = g,
            genotype = "Overall",
            model_n = N_ECG,
            reference_n = N_ECG,
            observed_cell_n = sum(dat$group == g),
            adjusted_mean = est$estimate,
            robust_se = est$robust_se,
            ci_lower = est$ci_lower,
            ci_upper = est$ci_upper
          )
        }
      }
    }

    # Overall genotype associations

    if (md %in% c("G0", "G1")) {

      rAA <- reference_vector(
        fit, genotype_value = "AA"
      )

      rAC <- reference_vector(
        fit, genotype_value = "AC"
      )

      rCC <- reference_vector(
        fit, genotype_value = "CC"
      )

      omnibus_list[[key]] <- joint_wald(
        fit, V,
        rbind(rAC - rAA, rCC - rAA)
      ) |>
        mutate(
          phenotype = ph,
          role = rl,
          model = md,
          scope = "Overall",
          hypothesis = "Overall genotype association",
          test_family = paste(
            md, rl, "genotype omnibus"
          ),
          .before = 1
        )

      for (j in seq_len(nrow(contrast_spec))) {

        numerator <- reference_vector(
          fit,
          genotype_value =
            contrast_spec$numerator[j]
        )

        denominator <- reference_vector(
          fit,
          genotype_value =
            contrast_spec$denominator[j]
        )

        contrast_list[[
          paste(key, j, sep = "_")
        ]] <- estimate_contrast(
          fit, V, numerator - denominator
        ) |>
          mutate(
            phenotype = ph,
            unit = un,
            role = rl,
            model = md,
            scope = "Overall",
            contrast = contrast_spec$contrast[j],
            test_family = paste(
              md, rl, "genotype contrasts"
            ),
            .before = 1
          )
      }
    }

    # Genotype-by-CAD interaction

    if (md == "G2") {

      reference_grid <- list()

      for (g in GROUPS) {

        for (gt in GENOTYPES) {

          reference_grid[[
            paste(g, gt, sep = "_")
          ]] <- reference_vector(
            fit,
            group_value = g,
            genotype_value = gt
          )
        }
      }

      r <- function(g, gt) {
        reference_grid[[
          paste(g, gt, sep = "_")
        ]]
      }

      L_interaction <- rbind(
        (r("CAD", "AC") - r("CAD", "AA")) -
          (r("Control", "AC") - r("Control", "AA")),

        (r("CAD", "CC") - r("CAD", "AA")) -
          (r("Control", "CC") - r("Control", "AA"))
      )

      omnibus_list[[
        paste0(key, "_interaction")
      ]] <- joint_wald(fit, V, L_interaction) |>
        mutate(
          phenotype = ph,
          role = rl,
          model = md,
          scope = "Overall",
          hypothesis = "Genotype x CAD interaction",
          test_family = paste(
            rl, "interaction omnibus"
          ),
          .before = 1
        )

      # Group-specific contrasts derived from full G2

      for (g in GROUPS) {

        L_group <- rbind(
          r(g, "AC") - r(g, "AA"),
          r(g, "CC") - r(g, "AA")
        )

        omnibus_list[[
          paste(key, g, sep = "_")
        ]] <- joint_wald(fit, V, L_group) |>
          mutate(
            phenotype = ph,
            role = rl,
            model = md,
            scope = g,
            hypothesis =
              "Group-specific genotype association",
            test_family = paste(
              rl, "group-specific omnibus"
            ),
            .before = 1
          )

        for (j in seq_len(nrow(contrast_spec))) {

          L <-
            r(g, contrast_spec$numerator[j]) -
            r(g, contrast_spec$denominator[j])

          contrast_list[[
            paste(key, g, j, sep = "_")
          ]] <- estimate_contrast(fit, V, L) |>
            mutate(
              phenotype = ph,
              unit = un,
              role = rl,
              model = md,
              scope = g,
              contrast = contrast_spec$contrast[j],
              test_family = paste(
                rl, "group-specific genotype contrasts"
              ),
              .before = 1
            )
        }

        for (gt in GENOTYPES) {

          est <- estimate_contrast(
            fit, V, r(g, gt)
          )

          means_list[[
            paste(key, g, gt, sep = "_")
          ]] <- tibble(
            phenotype = ph,
            unit = un,
            role = rl,
            model = md,
            group = g,
            genotype = gt,
            model_n = N_ECG,
            reference_n = N_ECG,
            observed_cell_n = sum(
              dat$group == g &
                dat$genotype == gt
            ),
            adjusted_mean = est$estimate,
            robust_se = est$robust_se,
            ci_lower = est$ci_lower,
            ci_upper = est$ci_upper
          )
        }
      }

      # Direct differences of genotype effects

      for (j in seq_len(nrow(contrast_spec))) {

        num <- contrast_spec$numerator[j]
        den <- contrast_spec$denominator[j]

        L <-
          (r("CAD", num) - r("CAD", den)) -
          (r("Control", num) - r("Control", den))

        interaction_list[[
          paste(key, j, sep = "_")
        ]] <- estimate_contrast(fit, V, L) |>
          mutate(
            phenotype = ph,
            unit = un,
            role = rl,
            model = md,
            contrast = contrast_spec$contrast[j],
            effect_measure =
              "CAD minus Control genotype effect",
            test_family = paste(
              rl, "interaction contrasts"
            ),
            .before = 1
          )
      }
    }

    cat(ph, md, ": MODEL PASS\n")
  }
}

# ------------------------------------------------------------
# 13. Assemble tables and adjust FDR
# ------------------------------------------------------------

adjust_fdr <- function(data) {

  if (nrow(data) == 0L) {
    return(data)
  }

  data |>
    group_by(test_family) |>
    mutate(
      p_fdr = p.adjust(p_value, method = "BH"),
      n_tests_in_family = n(),
      n_estimable_tests = sum(is.finite(p_value))
    ) |>
    ungroup()
}

clinical_results <- adjust_fdr(
  bind_rows(clinical_list)
)

genetic_omnibus_results <- adjust_fdr(
  bind_rows(omnibus_list)
)

genetic_contrast_results <- adjust_fdr(
  bind_rows(contrast_list)
)

interaction_results <- adjust_fdr(
  bind_rows(interaction_list)
)

adjusted_means <- bind_rows(means_list)
coefficient_results <- bind_rows(coefficient_list)
diagnostic_results <- bind_rows(diagnostic_list)

if (nrow(interaction_results) == 0L) {

  interaction_results <- genetic_contrast_results |>
    slice(0) |>
    select(-scope) |>
    mutate(effect_measure = character())
}

# ------------------------------------------------------------
# 14. Validate statistical results
# ------------------------------------------------------------

stopifnot(
  nrow(clinical_results) == 20L,
  all(clinical_results$n == N_ECG),
  all(genetic_omnibus_results$n == N_ECG),
  all(genetic_contrast_results$n == N_ECG),
  all(interaction_results$n == N_ECG),
  all(coefficient_results$n == N_ECG),
  all(adjusted_means$model_n == N_ECG),
  all(diagnostic_results$n == N_ECG)
)

# C1 effects must equal adjusted mean differences.

for (i in which(clinical_results$model == "C1")) {

  cr <- clinical_results[i, ]

  m <- adjusted_means |>
    filter(
      model == "C1",
      phenotype == cr$phenotype
    )

  cad <- m$adjusted_mean[m$group == "CAD"]
  ctrl <- m$adjusted_mean[m$group == "Control"]

  stopifnot(
    length(cad) == 1L,
    length(ctrl) == 1L,
    abs(cad - ctrl - cr$estimate) < 1e-8
  )
}

# G2 genotype contrasts must equal adjusted
# genotype-specific mean differences.

g2 <- genetic_contrast_results |>
  filter(model == "G2")

for (i in seq_len(nrow(g2))) {

  cr <- g2[i, ]

  definition <- contrast_spec |>
    filter(contrast == cr$contrast)

  m <- adjusted_means |>
    filter(
      model == "G2",
      phenotype == cr$phenotype,
      group == cr$scope
    )

  numerator <- m$adjusted_mean[
    m$genotype == definition$numerator
  ]

  denominator <- m$adjusted_mean[
    m$genotype == definition$denominator
  ]

  stopifnot(
    length(numerator) == 1L,
    length(denominator) == 1L,
    abs(
      numerator - denominator - cr$estimate
    ) < 1e-8
  )
}

# Direct interaction consistency checks.

for (i in seq_len(nrow(interaction_results))) {

  ir <- interaction_results[i, ]

  e <- g2 |>
    filter(
      phenotype == ir$phenotype,
      contrast == ir$contrast
    )

  cad <- e$estimate[e$scope == "CAD"]
  ctrl <- e$estimate[e$scope == "Control"]

  stopifnot(
    length(cad) == 1L,
    length(ctrl) == 1L,
    abs(cad - ctrl - ir$estimate) < 1e-8
  )
}

all_G2_estimable <- sum(
  diagnostic_results$model == "G2" &
    diagnostic_results$model_status == "Estimable"
) == 5L

if (all_G2_estimable) {

  stopifnot(
    nrow(genetic_omnibus_results) == 25L,
    nrow(genetic_contrast_results) == 60L,
    nrow(interaction_results) == 15L,
    nrow(adjusted_means) == 44L,
    nrow(diagnostic_results) == 35L
  )
}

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

cat("\nNUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 15. Primary hypothesis summary
# ------------------------------------------------------------

primary_clinical <- clinical_results |>
  filter(
    phenotype == "Recorded QTc",
    model == "C1"
  ) |>
  transmute(
    analysis = "Adjusted CAD vs Control",
    phenotype,
    model,
    n,
    effect_measure = "Mean difference (ms)",
    estimate,
    ci_lower,
    ci_upper,
    f_statistic = NA_real_,
    df1 = NA_integer_,
    df2 = inference_df,
    p_value,
    p_fdr
  )

primary_genetic <- genetic_omnibus_results |>
  filter(
    phenotype == "Recorded QTc",
    scope == "Overall",
    model %in% c("G1", "G2")
  ) |>
  transmute(
    analysis = hypothesis,
    phenotype,
    model,
    n,
    effect_measure = "Joint Wald F-test",
    estimate = NA_real_,
    ci_lower = NA_real_,
    ci_upper = NA_real_,
    f_statistic,
    df1,
    df2,
    p_value,
    p_fdr
  )

primary_summary <- bind_rows(
  primary_clinical,
  primary_genetic
)

# ------------------------------------------------------------
# 16. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(
  ecg_phenotype_availability_group =
    availability_group,

  ecg_phenotype_availability_genotype =
    availability_genotype,

  ecg_phenotype_descriptive_group =
    descriptive_group,

  ecg_phenotype_descriptive_genotype =
    descriptive_genotype,

  ecg_phenotype_clinical_comparisons =
    clinical_results,

  ecg_phenotype_genetic_omnibus =
    genetic_omnibus_results,

  ecg_phenotype_genetic_contrasts =
    genetic_contrast_results,

  ecg_phenotype_interaction =
    interaction_results,

  ecg_phenotype_adjusted_means =
    adjusted_means,

  ecg_phenotype_coefficients =
    coefficient_results,

  ecg_phenotype_diagnostics =
    diagnostic_results,

  ecg_phenotype_primary_summary =
    primary_summary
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

  Sys.chmod(path, mode = "0600")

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
cat("WP3.6: QT/QTc PHENOTYPE ANALYSIS\n")
cat("========================================\n")

cat("\nECG AVAILABILITY BY GROUP\n")
print(availability_group, n = Inf, width = Inf)

cat("\nECG AVAILABILITY BY GENOTYPE\n")
print(availability_genotype, n = Inf, width = Inf)

cat("\nPRIMARY HYPOTHESES\n")
print(primary_summary, n = Inf, width = Inf)

cat("\nCLINICAL GROUP COMPARISONS\n")
print(
  clinical_results |>
    select(
      phenotype, model, n,
      estimate, ci_lower, ci_upper,
      p_value, p_fdr
    ),
  n = Inf,
  width = Inf
)

cat("\nGENETIC OMNIBUS TESTS\n")
print(
  genetic_omnibus_results |>
    select(
      phenotype, model, scope,
      hypothesis, n, f_statistic,
      p_value, p_fdr, test_status
    ),
  n = Inf,
  width = Inf
)

cat("\nRECORDED QTc GENOTYPE CONTRASTS\n")
print(
  genetic_contrast_results |>
    filter(
      phenotype == "Recorded QTc",
      model != "G0"
    ),
  n = Inf,
  width = Inf
)

cat("\nRECORDED QTc INTERACTION CONTRASTS\n")

if (nrow(interaction_results) > 0L) {

  print(
    interaction_results |>
      filter(phenotype == "Recorded QTc"),
    n = Inf,
    width = Inf
  )

} else {

  cat("No estimable G2 interaction contrasts.\n")
}

cat("\nMODEL DIAGNOSTICS\n")
print(diagnostic_results, n = Inf, width = Inf)

cat("\nANALYTICAL NOTES\n")

notes <- c(
  "Full independent cohort: n = 130.",
  "ECG-available individuals: n = 102.",
  "CAD: n = 58; Control: n = 44.",
  "Missing ECG measurements were not imputed.",
  "All fitted regression models use 102 individuals.",
  "Recorded QTc is the provisional primary outcome.",
  "Recorded QTc correction method requires verification.",
  "Alternative QTc formulas use RR estimated from HR.",
  "Alternative corrections are sensitivity analyses.",
  "All regression inference uses HC3 covariance.",
  "AA is the reference genotype.",
  "Control is the reference disease group.",
  "Disease-specific estimates derive from the full G2 model.",
  "Confidence intervals are nominal 95% intervals.",
  "BH correction is performed within hypothesis families.",
  "Primary single-test families have q equal to p.",
  "ECG availability differs by disease group.",
  "Control HWE deviation remains a limitation.",
  "No original ECG measurements were modified.",
  "No individual-level datasets were exported.",
  "No inference of diagnosed LQTS or SCD risk is made."
)

cat(paste0("- ", notes, collapse = "\n"))

cat("\n\nEXPORTED FILES\n")
cat(paste(paths, collapse = "\n"))

cat("\n\nQT/QTc PHENOTYPE ANALYSIS: PASS\n")

# ============================================================
# End of script
# ============================================================
