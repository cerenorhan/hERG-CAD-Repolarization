
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 05_ecg_quality_control.R
# Purpose: Electrocardiographic quality control and
#          comparison of heart rate correction methods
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

data <- readRDS(input_file)

required_variables <- c(
  "record_id",
  "group",
  "age_years",
  "sex",
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

stopifnot(
  all(required_variables %in% names(data)),
  anyDuplicated(data$record_id) == 0L,
  !anyNA(data$group),
  all(as.character(data$group) %in% c("CAD", "Control"))
)

# ------------------------------------------------------------
# 2. Define ECG availability and validity
# ------------------------------------------------------------

ecg_data <- data |>
  select(all_of(required_variables)) |>
  mutate(

    ecg_complete = (
      is.finite(qt_ms) &
      is.finite(qtc_recorded_ms) &
      is.finite(heart_rate_bpm)
    ),

    valid_qt = (
      is.finite(qt_ms) &
      qt_ms > 0
    ),

    valid_recorded_qtc = (
      is.finite(qtc_recorded_ms) &
      qtc_recorded_ms > 0
    ),

    valid_heart_rate = (
      is.finite(heart_rate_bpm) &
      heart_rate_bpm > 0
    ),

    correction_eligible = (
      valid_qt &
      valid_heart_rate
    ),

    comparison_eligible = (
      correction_eligible &
      valid_recorded_qtc
    )
  )

# ------------------------------------------------------------
# 3. Calculate alternative QT corrections
# ------------------------------------------------------------

# QT and QTc are expressed in milliseconds.
# RR is expressed in seconds.
#
# RR is estimated from the recorded heart rate rather than
# measured directly from the original ECG tracing.
#
# Recorded clinical QT and QTc values are preserved.

ecg_data <- ecg_data |>
  mutate(

    rr_estimated_s = if_else(
      valid_heart_rate,
      60 / heart_rate_bpm,
      NA_real_
    ),

    qtc_bazett_ms = if_else(
      correction_eligible,
      qt_ms / sqrt(rr_estimated_s),
      NA_real_
    ),

    qtc_fridericia_ms = if_else(
      correction_eligible,
      qt_ms / rr_estimated_s^(1 / 3),
      NA_real_
    ),

    qtc_framingham_ms = if_else(
      correction_eligible,
      qt_ms + 154 * (1 - rr_estimated_s),
      NA_real_
    ),

    qtc_hodges_ms = if_else(
      correction_eligible,
      qt_ms + 1.75 * (heart_rate_bpm - 60),
      NA_real_
    ),

    # RR implied by the recorded QT and QTc if the Bazett
    # formula was originally used.

    rr_implied_bazett_s = if_else(
      valid_qt & valid_recorded_qtc,
      (qt_ms / qtc_recorded_ms)^2,
      NA_real_
    ),

    hr_implied_bazett_bpm =
      60 / rr_implied_bazett_s,

    hr_signed_difference_bpm =
      heart_rate_bpm - hr_implied_bazett_bpm
  )

# ------------------------------------------------------------
# 4. Define numerical screening flags
# ------------------------------------------------------------

# Broad audit ranges are used only for source verification.
# They are not diagnostic thresholds or exclusion criteria.

ecg_data <- ecg_data |>
  mutate(

    qt_nonpositive = (
      is.finite(qt_ms) &
      qt_ms <= 0
    ),

    qtc_nonpositive = (
      is.finite(qtc_recorded_ms) &
      qtc_recorded_ms <= 0
    ),

    hr_nonpositive = (
      is.finite(heart_rate_bpm) &
      heart_rate_bpm <= 0
    ),

    qt_outside_audit_range = (
      is.finite(qt_ms) &
      (qt_ms < 200 | qt_ms > 700)
    ),

    qtc_outside_audit_range = (
      is.finite(qtc_recorded_ms) &
      (qtc_recorded_ms < 250 |
         qtc_recorded_ms > 750)
    ),

    hr_outside_audit_range = (
      is.finite(heart_rate_bpm) &
      (heart_rate_bpm < 30 |
         heart_rate_bpm > 220)
    ),

    hr_below_60 = (
      valid_heart_rate &
      heart_rate_bpm < 60
    ),

    hr_above_100 = (
      valid_heart_rate &
      heart_rate_bpm > 100
    )
  )

# ------------------------------------------------------------
# 5. Define analytical scopes
# ------------------------------------------------------------

scopes <- list(

  Overall = ecg_data,

  CAD = ecg_data |>
    filter(group == "CAD"),

  Control = ecg_data |>
    filter(group == "Control")
)

# ------------------------------------------------------------
# 6. Safe descriptive functions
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

safe_cor <- function(x, y, method) {

  keep <- is.finite(x) & is.finite(y)

  x <- x[keep]
  y <- y[keep]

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

safe_percent <- function(numerator, denominator) {

  if (denominator == 0L) {
    return(NA_real_)
  }

  100 * numerator / denominator
}

# ------------------------------------------------------------
# 7. ECG availability summary
# ------------------------------------------------------------

availability_summary <- bind_rows(

  lapply(
    names(scopes),
    function(scope_name) {

      x <- scopes[[scope_name]]

      tibble(

        scope = scope_name,

        n_total = nrow(x),

        n_qt_available =
          sum(is.finite(x$qt_ms)),

        n_qtc_available =
          sum(is.finite(x$qtc_recorded_ms)),

        n_hr_available =
          sum(is.finite(x$heart_rate_bpm)),

        n_complete_ecg =
          sum(x$ecg_complete),

        n_correction_eligible =
          sum(x$correction_eligible),

        n_comparison_eligible =
          sum(x$comparison_eligible),

        complete_ecg_percent =
          safe_percent(
            sum(x$ecg_complete),
            nrow(x)
          )
      )
    }
  )
)

# ------------------------------------------------------------
# 8. ECG descriptive statistics
# ------------------------------------------------------------

ecg_variables <- tribble(

  ~variable, ~label, ~unit,

  "qt_ms",
  "Recorded QT", "ms",

  "qtc_recorded_ms",
  "Recorded QTc", "ms",

  "heart_rate_bpm",
  "Heart rate", "bpm",

  "rr_estimated_s",
  "Estimated RR", "s",

  "qtc_bazett_ms",
  "Bazett QTc", "ms",

  "qtc_fridericia_ms",
  "Fridericia QTc", "ms",

  "qtc_framingham_ms",
  "Framingham QTc", "ms",

  "qtc_hodges_ms",
  "Hodges QTc", "ms",

  "hr_implied_bazett_bpm",
  "Bazett-implied heart rate", "bpm"
)

ecg_descriptive <- bind_rows(

  lapply(
    names(scopes),
    function(scope_name) {

      dataset <- scopes[[scope_name]]

      bind_rows(

        lapply(
          ecg_variables$variable,
          function(variable) {

            x <- dataset[[variable]]

            tibble(

              scope = scope_name,

              variable = variable,

              n_total = length(x),

              n_available =
                sum(is.finite(x)),

              n_missing =
                sum(is.na(x)),

              n_nonfinite =
                sum(!is.na(x) & !is.finite(x)),

              n_unique =
                n_distinct(finite_values(x)),

              mean = safe_mean(x),

              sd = safe_sd(x),

              median = safe_median(x),

              q1 = safe_quantile(x, 0.25),

              q3 = safe_quantile(x, 0.75),

              minimum = safe_min(x),

              maximum = safe_max(x)
            )
          }
        )
      )
    }
  )
) |>
  left_join(
    ecg_variables,
    by = "variable"
  )

# ------------------------------------------------------------
# 9. Prepare correction comparison data
# ------------------------------------------------------------

correction_variables <- c(

  Bazett = "qtc_bazett_ms",

  Fridericia = "qtc_fridericia_ms",

  Framingham = "qtc_framingham_ms",

  Hodges = "qtc_hodges_ms"
)

comparison_data <- bind_rows(

  lapply(
    names(correction_variables),
    function(method_name) {

      variable <- correction_variables[[method_name]]

      ecg_data |>
        transmute(

          record_id,
          group,
          sex,

          method = method_name,

          heart_rate_bpm,

          recorded_qtc_ms =
            qtc_recorded_ms,

          calculated_qtc_ms =
            .data[[variable]],

          comparison_eligible
        ) |>
        filter(
          comparison_eligible,
          is.finite(recorded_qtc_ms),
          is.finite(calculated_qtc_ms)
        ) |>
        mutate(

          signed_difference_ms =
            recorded_qtc_ms -
            calculated_qtc_ms,

          absolute_difference_ms =
            abs(signed_difference_ms),

          mean_qtc_ms =
            (recorded_qtc_ms +
               calculated_qtc_ms) / 2,

          difference_above_5 =
            absolute_difference_ms > 5,

          difference_above_10 =
            absolute_difference_ms > 10,

          difference_above_20 =
            absolute_difference_ms > 20,

          difference_above_30 =
            absolute_difference_ms > 30
        )
    }
  )
)

# ------------------------------------------------------------
# 10. Agreement and discrepancy assessment
# ------------------------------------------------------------

# Signed differences are defined as:
#
# Recorded QTc minus calculated QTc.
#
# Bland-Altman limits are descriptive screening estimates.
# Confidence intervals and formal inference are deferred
# until participant independence has been verified.

comparison_scopes <- list(

  Overall = comparison_data,

  CAD = comparison_data |>
    filter(group == "CAD"),

  Control = comparison_data |>
    filter(group == "Control")
)

agreement_summary <- bind_rows(

  lapply(
    names(comparison_scopes),
    function(scope_name) {

      x <- comparison_scopes[[scope_name]]

      bind_rows(

        lapply(
          names(correction_variables),
          function(method_name) {

            z <- x |>
              filter(method == method_name)

            differences <-
              z$signed_difference_ms

            bias <- safe_mean(differences)

            difference_sd <- safe_sd(differences)

            n_comparable <- nrow(z)

            tibble(

              scope = scope_name,

              method = method_name,

              n_comparable = n_comparable,

              mean_bias_ms = bias,

              sd_difference_ms =
                difference_sd,

              lower_loa_ms =
                bias - 1.96 * difference_sd,

              upper_loa_ms =
                bias + 1.96 * difference_sd,

              mean_absolute_difference_ms =
                safe_mean(
                  z$absolute_difference_ms
                ),

              median_absolute_difference_ms =
                safe_median(
                  z$absolute_difference_ms
                ),

              maximum_absolute_difference_ms =
                safe_max(
                  z$absolute_difference_ms
                ),

              rmse_ms =
                sqrt(
                  safe_mean(differences^2)
                ),

              n_difference_above_5 =
                sum(z$difference_above_5),

              n_difference_above_10 =
                sum(z$difference_above_10),

              n_difference_above_20 =
                sum(z$difference_above_20),

              n_difference_above_30 =
                sum(z$difference_above_30),

              percent_difference_above_10 =
                safe_percent(
                  sum(z$difference_above_10),
                  n_comparable
                ),

              percent_difference_above_20 =
                safe_percent(
                  sum(z$difference_above_20),
                  n_comparable
                ),

              pearson_r =
                safe_cor(
                  z$recorded_qtc_ms,
                  z$calculated_qtc_ms,
                  "pearson"
                ),

              spearman_rho =
                safe_cor(
                  z$recorded_qtc_ms,
                  z$calculated_qtc_ms,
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
# 11. Residual heart rate dependency
# ------------------------------------------------------------

# All correction methods are evaluated using the same
# complete and numerically valid ECG records.
#
# Correlation coefficients are descriptive at this stage.
# No inferential significance tests are performed.

dependency_variables <- c(

  "Uncorrected QT" = "qt_ms",

  "Recorded QTc" = "qtc_recorded_ms",

  "Bazett" = "qtc_bazett_ms",

  "Fridericia" = "qtc_fridericia_ms",

  "Framingham" = "qtc_framingham_ms",

  "Hodges" = "qtc_hodges_ms"
)

dependency_summary <- bind_rows(

  lapply(
    names(scopes),
    function(scope_name) {

      x <- scopes[[scope_name]] |>
        filter(comparison_eligible)

      bind_rows(

        lapply(
          names(dependency_variables),
          function(method_name) {

            variable <-
              dependency_variables[[method_name]]

            y <- x[[variable]]
            hr <- x$heart_rate_bpm

            keep <- (
              is.finite(y) &
              is.finite(hr)
            )

            tibble(

              scope = scope_name,

              method = method_name,

              n_comparable = sum(keep),

              pearson_r =
                safe_cor(
                  y,
                  hr,
                  "pearson"
                ),

              spearman_rho =
                safe_cor(
                  y,
                  hr,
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
# 12. Bazett-implied heart rate assessment
# ------------------------------------------------------------

implied_hr_summary <- bind_rows(

  lapply(
    names(scopes),
    function(scope_name) {

      x <- scopes[[scope_name]] |>
        filter(
          comparison_eligible,
          is.finite(hr_implied_bazett_bpm)
        )

      difference <- x$hr_signed_difference_bpm

      tibble(

        scope = scope_name,

        n_comparable = nrow(x),

        mean_recorded_hr =
          safe_mean(x$heart_rate_bpm),

        mean_implied_hr =
          safe_mean(x$hr_implied_bazett_bpm),

        mean_signed_difference_bpm =
          safe_mean(difference),

        median_absolute_difference_bpm =
          safe_median(abs(difference)),

        maximum_absolute_difference_bpm =
          safe_max(abs(difference)),

        n_difference_above_5_bpm =
          sum(abs(difference) > 5),

        n_difference_above_10_bpm =
          sum(abs(difference) > 10),

        n_difference_above_20_bpm =
          sum(abs(difference) > 20)
      )
    }
  )
)

# ------------------------------------------------------------
# 13. Numerical screening summary
# ------------------------------------------------------------

flag_variables <- c(

  "qt_nonpositive",

  "qtc_nonpositive",

  "hr_nonpositive",

  "qt_outside_audit_range",

  "qtc_outside_audit_range",

  "hr_outside_audit_range",

  "hr_below_60",

  "hr_above_100"
)

flag_summary <- bind_rows(

  lapply(
    names(scopes),
    function(scope_name) {

      x <- scopes[[scope_name]]

      tibble(

        scope = scope_name,

        qc_rule = flag_variables,

        n_flagged = vapply(
          x[flag_variables],
          function(z) {
            sum(z, na.rm = TRUE)
          },
          integer(1)
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 14. ECG availability within controls
# ------------------------------------------------------------

# Assess observed demographic and molecular characteristics
# according to ECG availability.
#
# This is an exploratory descriptive selection-bias audit.

control_availability <- data |>
  left_join(

    ecg_data |>
      select(
        record_id,
        ecg_complete
      ),

    by = "record_id"
  ) |>
  filter(group == "Control") |>
  mutate(

    ecg_status = if_else(
      ecg_complete,
      "ECG available",
      "ECG unavailable"
    )
  )

control_selection_summary <- control_availability |>
  group_by(ecg_status) |>
  summarise(

    n_records = n(),

    age_mean = safe_mean(age_years),

    age_sd = safe_sd(age_years),

    n_female =
      sum(sex == "Female", na.rm = TRUE),

    n_male =
      sum(sex == "Male", na.rm = TRUE),

    n_AA =
      sum(k897t_genotype == "AA", na.rm = TRUE),

    n_AC =
      sum(k897t_genotype == "AC", na.rm = TRUE),

    n_CC =
      sum(k897t_genotype == "CC", na.rm = TRUE),

    herg1a_median =
      safe_median(herg1a_expression),

    herg1a_q1 =
      safe_quantile(herg1a_expression, 0.25),

    herg1a_q3 =
      safe_quantile(herg1a_expression, 0.75),

    herg1b_median =
      safe_median(herg1b_expression),

    herg1b_q1 =
      safe_quantile(herg1b_expression, 0.25),

    herg1b_q3 =
      safe_quantile(herg1b_expression, 0.75),

    .groups = "drop"
  )

# ------------------------------------------------------------
# 15. Overall ECG quality control summary
# ------------------------------------------------------------

bazett_comparison <- comparison_data |>
  filter(method == "Bazett")

qc_summary <- tibble(

  metric = c(

    "Total study records",

    "Complete ECG records",

    "Records without complete ECG",

    "Records eligible for QT correction",

    "Records eligible for QTc comparison",

    "CAD records with complete ECG",

    "Control records with complete ECG",

    "Bazett discrepancies above 5 ms",

    "Bazett discrepancies above 10 ms",

    "Bazett discrepancies above 20 ms",

    "Bazett discrepancies above 30 ms",

    "Records removed",

    "Original measurements modified"
  ),

  value = c(

    nrow(ecg_data),

    sum(ecg_data$ecg_complete),

    sum(!ecg_data$ecg_complete),

    sum(ecg_data$correction_eligible),

    sum(ecg_data$comparison_eligible),

    sum(
      ecg_data$group == "CAD" &
      ecg_data$ecg_complete
    ),

    sum(
      ecg_data$group == "Control" &
      ecg_data$ecg_complete
    ),

    sum(bazett_comparison$difference_above_5),

    sum(bazett_comparison$difference_above_10),

    sum(bazett_comparison$difference_above_20),

    sum(bazett_comparison$difference_above_30),

    0L,

    0L
  )
)

# ------------------------------------------------------------
# 16. Validate calculations and source integrity
# ------------------------------------------------------------

stopifnot(

  nrow(ecg_data) == nrow(data),

  identical(
    ecg_data$qt_ms,
    data$qt_ms
  ),

  identical(
    ecg_data$qtc_recorded_ms,
    data$qtc_recorded_ms
  ),

  identical(
    ecg_data$heart_rate_bpm,
    data$heart_rate_bpm
  ),

  nrow(agreement_summary) == 12L,

  nrow(dependency_summary) == 18L,

  sum(control_selection_summary$n_records) ==
    sum(data$group == "Control"),

  all(
    agreement_summary$n_difference_above_5 >=
    agreement_summary$n_difference_above_10
  ),

  all(
    agreement_summary$n_difference_above_10 >=
    agreement_summary$n_difference_above_20
  ),

  all(
    agreement_summary$n_difference_above_20 >=
    agreement_summary$n_difference_above_30
  ),

  identical(
    readRDS(input_file),
    data
  )
)

# Synthetic unit check: all corrections equal QT at HR = 60.

test_qt <- 400
test_hr <- 60
test_rr <- 60 / test_hr

stopifnot(

  isTRUE(all.equal(
    test_qt / sqrt(test_rr),
    test_qt
  )),

  isTRUE(all.equal(
    test_qt / test_rr^(1 / 3),
    test_qt
  )),

  isTRUE(all.equal(
    test_qt + 154 * (1 - test_rr),
    test_qt
  )),

  isTRUE(all.equal(
    test_qt + 1.75 * (test_hr - 60),
    test_qt
  ))
)

# ------------------------------------------------------------
# 17. Export aggregate QC results
# ------------------------------------------------------------

output_tables <- list(

  ecg_qc_summary =
    qc_summary,

  ecg_availability =
    availability_summary,

  ecg_descriptive_statistics =
    ecg_descriptive,

  qtc_method_agreement =
    agreement_summary,

  qtc_heart_rate_dependency =
    dependency_summary,

  bazett_implied_hr_summary =
    implied_hr_summary,

  ecg_numerical_flag_summary =
    flag_summary,

  control_ecg_availability_comparison =
    control_selection_summary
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
# 18. Save confidential figure input datasets
# ------------------------------------------------------------

# These datasets contain record-level clinical information.
# They must remain local and must not be committed to GitHub.

private_files <- list(

  ecg_derived_PRIVATE.rds =
    ecg_data,

  qtc_comparison_PRIVATE.rds =
    comparison_data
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
cat("hERG-CAD: ECG QUALITY CONTROL\n")
cat("========================================\n")

cat("\nOVERALL ECG QC SUMMARY\n")

print(
  qc_summary,
  n = Inf,
  width = Inf
)

cat("\nECG AVAILABILITY\n")

print(
  availability_summary,
  n = Inf,
  width = Inf
)

cat("\nECG DESCRIPTIVE STATISTICS\n")

print(
  ecg_descriptive,
  n = Inf,
  width = Inf
)

cat("\nQT CORRECTION METHOD AGREEMENT\n")

print(

  agreement_summary |>
    select(
      scope,
      method,
      n_comparable,
      mean_bias_ms,
      lower_loa_ms,
      upper_loa_ms,
      mean_absolute_difference_ms,
      median_absolute_difference_ms,
      n_difference_above_10,
      percent_difference_above_10
    ),

  n = Inf,

  width = Inf
)

cat("\nRESIDUAL HEART RATE DEPENDENCY\n")

print(
  dependency_summary,
  n = Inf,
  width = Inf
)

cat("\nBAZETT-IMPLIED HEART RATE\n")

print(
  implied_hr_summary,
  n = Inf,
  width = Inf
)

cat("\nNUMERICAL SCREENING FLAGS\n")

print(
  flag_summary,
  n = Inf,
  width = Inf
)

cat("\nCONTROL ECG AVAILABILITY AUDIT\n")

print(
  control_selection_summary,
  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")

cat("- Recorded clinical measurements were preserved.\n")
cat("- RR was estimated from recorded heart rate.\n")
cat("- Four alternative QT corrections were calculated.\n")
cat("- Discrepancy thresholds are audit thresholds only.\n")
cat("- Bland-Altman estimates are descriptive.\n")
cat("- No missing values were imputed.\n")
cat("- No records were removed.\n")
cat("- No original measurements were modified.\n")
cat("- No formal inferential tests were performed.\n")
cat("- Participant independence remains unverified.\n")
cat("- Original ECG tracings are required for adjudication.\n")
cat("- Record-level outputs are confidential.\n")

cat("\nECG QUALITY CONTROL: PASS\n")

# ============================================================
# End of script
# ============================================================
