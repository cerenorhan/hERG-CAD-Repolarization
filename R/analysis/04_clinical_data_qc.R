
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 04_clinical_data_qc.R
# Purpose: Clinical and biochemical data quality assessment
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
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

if (!file.exists(input_file)) {
  stop("Processed dataset was not found.")
}

data <- readRDS(input_file)

stopifnot(
  anyDuplicated(data$record_id) == 0L,
  !anyNA(data$group),
  all(c("CAD", "Control") %in% as.character(data$group))
)

# ------------------------------------------------------------
# 2. Define clinical variables
# ------------------------------------------------------------

variable_metadata <- tribble(
  ~variable, ~label, ~domain, ~unit,

  "age_years",
  "Age", "Demographic", "years",

  "weight_kg",
  "Body weight", "Anthropometric", "kg",

  "height_cm",
  "Body height", "Anthropometric", "cm",

  "bmi_kg_m2",
  "Body mass index", "Anthropometric", "kg/m2",

  "total_cholesterol_mg_dl",
  "Total cholesterol", "Lipid profile", "mg/dL",

  "hdl_mg_dl",
  "HDL cholesterol", "Lipid profile", "mg/dL",

  "ldl_mg_dl",
  "LDL cholesterol", "Lipid profile", "mg/dL",

  "triglycerides_mg_dl",
  "Triglycerides", "Lipid profile", "mg/dL",

  "hba1c_percent",
  "HbA1c", "Glycemic profile", "%",

  "glucose_mg_dl",
  "Glucose", "Glycemic profile", "mg/dL",

  "alt_u_l",
  "ALT", "Liver enzymes", "U/L",

  "ast_u_l",
  "AST", "Liver enzymes", "U/L"
)

clinical_variables <- variable_metadata$variable

stopifnot(
  all(clinical_variables %in% names(data)),

  all(
    vapply(
      data[clinical_variables],
      is.numeric,
      logical(1)
    )
  )
)

# Units follow the current analytical data dictionary.
# Their source documentation has not been independently verified.

# ------------------------------------------------------------
# 3. Define analytical scopes
# ------------------------------------------------------------

analysis_scopes <- list(
  Overall = data,

  CAD = data |>
    filter(group == "CAD"),

  Control = data |>
    filter(group == "Control")
)

# ------------------------------------------------------------
# 4. Safe numerical summary functions
# ------------------------------------------------------------

finite_values <- function(x) {
  x[is.finite(x)]
}

safe_mean <- function(x) {

  x <- finite_values(x)

  if (length(x) == 0L) {
    return(NA_real_)
  }

  mean(x)
}

safe_sd <- function(x) {

  x <- finite_values(x)

  if (length(x) < 2L) {
    return(NA_real_)
  }

  sd(x)
}

safe_median <- function(x) {

  x <- finite_values(x)

  if (length(x) == 0L) {
    return(NA_real_)
  }

  median(x)
}

safe_quantile <- function(x, probability) {

  x <- finite_values(x)

  if (length(x) == 0L) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = probability,
      type = 7,
      names = FALSE
    )
  )
}

safe_min <- function(x) {

  x <- finite_values(x)

  if (length(x) == 0L) {
    return(NA_real_)
  }

  min(x)
}

safe_max <- function(x) {

  x <- finite_values(x)

  if (length(x) == 0L) {
    return(NA_real_)
  }

  max(x)
}

# ------------------------------------------------------------
# 5. Descriptive clinical statistics
# ------------------------------------------------------------

summarize_variable <- function(
  dataset,
  variable,
  scope_name
) {

  x <- dataset[[variable]]
  valid <- finite_values(x)

  q1 <- safe_quantile(x, 0.25)
  q3 <- safe_quantile(x, 0.75)

  tibble(

    scope = scope_name,
    variable = variable,

    n_total = length(x),

    n_available = sum(!is.na(x)),
    n_missing = sum(is.na(x)),
    n_finite = length(valid),

    n_nonfinite = sum(
      !is.na(x) & !is.finite(x)
    ),

    n_unique = n_distinct(valid),

    missing_percent = 100 *
      sum(is.na(x)) / length(x),

    mean = safe_mean(x),
    sd = safe_sd(x),

    median = safe_median(x),
    q1 = q1,
    q3 = q3,

    iqr = q3 - q1,

    minimum = safe_min(x),
    maximum = safe_max(x),

    n_zero = sum(valid == 0),
    n_negative = sum(valid < 0)
  )
}

clinical_summary <- bind_rows(
  lapply(
    names(analysis_scopes),
    function(scope_name) {

      bind_rows(
        lapply(
          clinical_variables,
          function(variable) {

            summarize_variable(
              dataset = analysis_scopes[[scope_name]],
              variable = variable,
              scope_name = scope_name
            )
          }
        )
      )
    }
  )
) |>
  left_join(
    variable_metadata,
    by = "variable"
  )

# ------------------------------------------------------------
# 6. Tukey outlier screening
# ------------------------------------------------------------

# Moderate outliers:
# Observations beyond the 1.5 x IQR fences.
#
# Extreme outliers:
# Observations beyond the 3 x IQR fences.
#
# These are statistical screening flags rather than clinical
# reference limits or automatic exclusion criteria.

screen_outliers <- function(x) {

  valid <- finite_values(x)

  q1 <- safe_quantile(x, 0.25)
  q3 <- safe_quantile(x, 0.75)

  iqr_value <- q3 - q1

  assessable <- (
    length(valid) >= 4L &&
    is.finite(iqr_value) &&
    iqr_value > 0
  )

  if (!assessable) {

    return(
      list(
        assessable = FALSE,
        q1 = q1,
        q3 = q3,
        iqr = iqr_value,
        lower_1_5 = NA_real_,
        upper_1_5 = NA_real_,
        lower_3 = NA_real_,
        upper_3 = NA_real_,
        outside_1_5 = rep(NA, length(x)),
        outside_3 = rep(NA, length(x))
      )
    )
  }

  lower_1_5 <- q1 - 1.5 * iqr_value
  upper_1_5 <- q3 + 1.5 * iqr_value

  lower_3 <- q1 - 3 * iqr_value
  upper_3 <- q3 + 3 * iqr_value

  outside_1_5 <- rep(NA, length(x))
  outside_3 <- rep(NA, length(x))

  finite_index <- is.finite(x)

  outside_1_5[finite_index] <- (
    x[finite_index] < lower_1_5 |
    x[finite_index] > upper_1_5
  )

  outside_3[finite_index] <- (
    x[finite_index] < lower_3 |
    x[finite_index] > upper_3
  )

  list(
    assessable = TRUE,

    q1 = q1,
    q3 = q3,
    iqr = iqr_value,

    lower_1_5 = lower_1_5,
    upper_1_5 = upper_1_5,

    lower_3 = lower_3,
    upper_3 = upper_3,

    outside_1_5 = outside_1_5,
    outside_3 = outside_3
  )
}

outlier_summary <- bind_rows(
  lapply(
    names(analysis_scopes),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(
        lapply(
          clinical_variables,
          function(variable) {

            x <- dataset[[variable]]
            screening <- screen_outliers(x)

            n_outside <- if (screening$assessable) {

              sum(
                screening$outside_1_5,
                na.rm = TRUE
              )

            } else {
              NA_integer_
            }

            n_extreme <- if (screening$assessable) {

              sum(
                screening$outside_3,
                na.rm = TRUE
              )

            } else {
              NA_integer_
            }

            tibble(

              scope = scope_name,
              variable = variable,

              n_finite = sum(is.finite(x)),

              assessable = screening$assessable,

              q1 = screening$q1,
              q3 = screening$q3,
              iqr = screening$iqr,

              lower_fence_1_5 =
                screening$lower_1_5,

              upper_fence_1_5 =
                screening$upper_1_5,

              lower_fence_3 =
                screening$lower_3,

              upper_fence_3 =
                screening$upper_3,

              n_outside_1_5_iqr = n_outside,

              n_extreme_outliers = n_extreme,

              n_moderate_only =
                n_outside - n_extreme,

              outlier_percent = if (
                screening$assessable
              ) {
                100 * n_outside /
                  sum(is.finite(x))
              } else {
                NA_real_
              }
            )
          }
        )
      )
    }
  )
) |>
  left_join(
    variable_metadata,
    by = "variable"
  )

# ------------------------------------------------------------
# 7. BMI consistency assessment
# ------------------------------------------------------------

# BMI is recalculated exclusively for quality control.
# The recorded BMI is never overwritten.
#
# A height range of 100-250 cm is used as a broad unit
# screening rule, not a clinical eligibility criterion.
#
# Absolute differences above 0.5 and 1.0 kg/m2 are reported
# as audit thresholds rather than validated clinical limits.

bmi_audit <- data |>
  transmute(

    record_id,
    group,

    weight_kg,
    height_cm,

    recorded_bmi = bmi_kg_m2,

    complete_measurements = (
      is.finite(weight_kg) &
      is.finite(height_cm) &
      is.finite(recorded_bmi)
    ),

    height_unit_screen = (
      is.finite(height_cm) &
      height_cm >= 100 &
      height_cm <= 250
    ),

    eligible = (
      complete_measurements &
      height_unit_screen &
      weight_kg > 0 &
      recorded_bmi > 0
    )
  )

bmi_audit$calculated_bmi <- NA_real_

eligible_index <- which(bmi_audit$eligible)

bmi_audit$calculated_bmi[eligible_index] <-
  bmi_audit$weight_kg[eligible_index] /
  (bmi_audit$height_cm[eligible_index] / 100)^2

bmi_audit <- bmi_audit |>
  mutate(

    signed_difference =
      recorded_bmi - calculated_bmi,

    absolute_difference =
      abs(signed_difference),

    difference_above_0_5 =
      absolute_difference > 0.5,

    difference_above_1_0 =
      absolute_difference > 1.0
  )

summarize_bmi <- function(
  dataset,
  scope_name
) {

  n_comparable <- sum(dataset$eligible)

  tibble(

    scope = scope_name,

    n_total = nrow(dataset),

    n_complete_measurements = sum(
      dataset$complete_measurements
    ),

    n_comparable = n_comparable,

    n_not_comparable =
      nrow(dataset) - n_comparable,

    n_height_outside_unit_screen = sum(
      is.finite(dataset$height_cm) &
        !dataset$height_unit_screen
    ),

    mean_recorded_bmi = safe_mean(
      dataset$recorded_bmi[dataset$eligible]
    ),

    mean_calculated_bmi = safe_mean(
      dataset$calculated_bmi
    ),

    mean_signed_difference = safe_mean(
      dataset$signed_difference
    ),

    median_absolute_difference = safe_median(
      dataset$absolute_difference
    ),

    maximum_absolute_difference = safe_max(
      dataset$absolute_difference
    ),

    n_difference_above_0_5 = sum(
      dataset$difference_above_0_5,
      na.rm = TRUE
    ),

    n_difference_above_1_0 = sum(
      dataset$difference_above_1_0,
      na.rm = TRUE
    ),

    percent_difference_above_1_0 = if (
      n_comparable > 0L
    ) {

      100 * sum(
        dataset$difference_above_1_0,
        na.rm = TRUE
      ) / n_comparable

    } else {
      NA_real_
    }
  )
}

bmi_summary <- bind_rows(

  summarize_bmi(
    bmi_audit,
    "Overall"
  ),

  summarize_bmi(
    filter(bmi_audit, group == "CAD"),
    "CAD"
  ),

  summarize_bmi(
    filter(bmi_audit, group == "Control"),
    "Control"
  )
)

# ------------------------------------------------------------
# 8. Lipid profile consistency assessment
# ------------------------------------------------------------

# These comparisons are numerical screening procedures.
# They do not assume a specific LDL measurement method.
#
# A tolerance of 1 mg/dL is applied to reduce flags caused
# solely by minor rounding differences.
#
# No Friedewald-based LDL replacement is performed.

lipid_tolerance <- 1

lipid_audit <- data |>
  transmute(

    record_id,
    group,

    tc = total_cholesterol_mg_dl,
    hdl = hdl_mg_dl,
    ldl = ldl_mg_dl,
    tg = triglycerides_mg_dl,

    valid_tc_hdl = (
      is.finite(tc) &
      is.finite(hdl) &
      tc > 0 &
      hdl > 0
    ),

    valid_tc_ldl = (
      is.finite(tc) &
      is.finite(ldl) &
      tc > 0 &
      ldl > 0
    ),

    valid_combined = (
      valid_tc_hdl &
      valid_tc_ldl
    )
  ) |>
  mutate(

    hdl_exceeds_tc = if_else(

      valid_tc_hdl,

      hdl > tc + lipid_tolerance,

      NA
    ),

    ldl_exceeds_tc = if_else(

      valid_tc_ldl,

      ldl > tc + lipid_tolerance,

      NA
    ),

    combined_exceeds_tc = if_else(

      valid_combined,

      hdl + ldl > tc + lipid_tolerance,

      NA
    )
  )

summarize_lipids <- function(
  dataset,
  scope_name
) {

  tibble(

    scope = scope_name,

    n_total = nrow(dataset),

    n_tc_hdl_comparable = sum(
      dataset$valid_tc_hdl
    ),

    n_tc_ldl_comparable = sum(
      dataset$valid_tc_ldl
    ),

    n_combined_comparable = sum(
      dataset$valid_combined
    ),

    n_hdl_exceeds_tc = sum(
      dataset$hdl_exceeds_tc,
      na.rm = TRUE
    ),

    n_ldl_exceeds_tc = sum(
      dataset$ldl_exceeds_tc,
      na.rm = TRUE
    ),

    n_hdl_plus_ldl_exceeds_tc = sum(
      dataset$combined_exceeds_tc,
      na.rm = TRUE
    )
  )
}

lipid_summary <- bind_rows(

  summarize_lipids(
    lipid_audit,
    "Overall"
  ),

  summarize_lipids(
    filter(lipid_audit, group == "CAD"),
    "CAD"
  ),

  summarize_lipids(
    filter(lipid_audit, group == "Control"),
    "Control"
  )
)

# ------------------------------------------------------------
# 9. Generate confidential record-level QC flags
# ------------------------------------------------------------

# Record-level flags are retained for local review only.
# They must not be uploaded to public repositories.

make_flags <- function(
  dataset,
  variable,
  rule,
  condition,
  observed
) {

  index <- which(
    !is.na(condition) & condition
  )

  tibble(

    record_id = dataset$record_id[index],

    group = as.character(
      dataset$group[index]
    ),

    variable = rep(
      variable,
      length(index)
    ),

    qc_rule = rep(
      rule,
      length(index)
    ),

    observed_value = as.numeric(
      observed[index]
    )
  )
}

# Numerical validity screening

numerical_flags <- bind_rows(
  lapply(
    clinical_variables,
    function(variable) {

      x <- data[[variable]]

      bind_rows(

        make_flags(
          data,
          variable,
          "Negative recorded value",
          is.finite(x) & x < 0,
          x
        ),

        make_flags(
          data,
          variable,
          "Zero recorded value",
          is.finite(x) & x == 0,
          x
        ),

        make_flags(
          data,
          variable,
          "Non-finite recorded value",
          !is.na(x) & !is.finite(x),
          x
        )
      )
    }
  )
)

# Group-specific outlier screening

outlier_flags <- bind_rows(
  lapply(
    c("CAD", "Control"),
    function(scope_name) {

      dataset <- analysis_scopes[[scope_name]]

      bind_rows(
        lapply(
          clinical_variables,
          function(variable) {

            x <- dataset[[variable]]
            screening <- screen_outliers(x)

            bind_rows(

              make_flags(

                dataset,
                variable,

                "Moderate group-specific Tukey outlier",

                screening$outside_1_5 &
                  !screening$outside_3,

                x
              ),

              make_flags(

                dataset,
                variable,

                "Extreme group-specific Tukey outlier",

                screening$outside_3,

                x
              )
            )
          }
        )
      )
    }
  )
)

# BMI consistency flags

bmi_flags <- bind_rows(

  make_flags(

    bmi_audit,
    "height_cm",

    "Height outside broad unit-screening range",

    is.finite(bmi_audit$height_cm) &
      !bmi_audit$height_unit_screen,

    bmi_audit$height_cm
  ),

  make_flags(

    bmi_audit,
    "bmi_kg_m2",

    "Recorded versus calculated BMI difference above 1.0",

    bmi_audit$difference_above_1_0,

    bmi_audit$absolute_difference
  )
)

# Lipid consistency flags

lipid_flags <- bind_rows(

  make_flags(

    lipid_audit,
    "hdl_mg_dl",

    "HDL exceeds total cholesterol",

    lipid_audit$hdl_exceeds_tc,

    lipid_audit$hdl
  ),

  make_flags(

    lipid_audit,
    "ldl_mg_dl",

    "LDL exceeds total cholesterol",

    lipid_audit$ldl_exceeds_tc,

    lipid_audit$ldl
  ),

  make_flags(

    lipid_audit,
    "hdl_ldl_combined",

    "HDL plus LDL exceeds total cholesterol",

    lipid_audit$combined_exceeds_tc,

    lipid_audit$hdl +
      lipid_audit$ldl -
      lipid_audit$tc
  )
)

clinical_flags <- bind_rows(
  numerical_flags,
  outlier_flags,
  bmi_flags,
  lipid_flags
) |>
  arrange(
    group,
    variable,
    record_id
  )

# ------------------------------------------------------------
# 10. Aggregate QC flag counts
# ------------------------------------------------------------

flag_summary <- clinical_flags |>
  count(
    group,
    variable,
    qc_rule,
    name = "n_flags"
  ) |>
  arrange(
    group,
    variable,
    qc_rule
  )

qc_summary <- tibble(

  metric = c(
    "Total records assessed",
    "Clinical variables assessed",
    "Negative value flags",
    "Zero value flags",
    "Non-finite value flags",
    "Group-specific moderate outlier flags",
    "Group-specific extreme outlier flags",
    "BMI consistency flags",
    "Lipid consistency flags",
    "Total QC flags",
    "Records with at least one QC flag",
    "Records excluded",
    "Measurements modified"
  ),

  value = c(

    nrow(data),

    length(clinical_variables),

    sum(
      numerical_flags$qc_rule ==
        "Negative recorded value"
    ),

    sum(
      numerical_flags$qc_rule ==
        "Zero recorded value"
    ),

    sum(
      numerical_flags$qc_rule ==
        "Non-finite recorded value"
    ),

    sum(
      outlier_flags$qc_rule ==
        "Moderate group-specific Tukey outlier"
    ),

    sum(
      outlier_flags$qc_rule ==
        "Extreme group-specific Tukey outlier"
    ),

    nrow(bmi_flags),
    nrow(lipid_flags),

    nrow(clinical_flags),

    n_distinct(clinical_flags$record_id),

    0L,
    0L
  )
)

# ------------------------------------------------------------
# 11. Validate analytical outputs
# ------------------------------------------------------------

stopifnot(

  nrow(clinical_summary) ==
    length(clinical_variables) *
    length(analysis_scopes),

  nrow(outlier_summary) ==
    length(clinical_variables) *
    length(analysis_scopes),

  all(
    clinical_summary$n_available +
      clinical_summary$n_missing ==
      clinical_summary$n_total
  ),

  all(
    clinical_summary$n_finite +
      clinical_summary$n_nonfinite ==
      clinical_summary$n_available
  ),

  all(
    outlier_summary$n_extreme_outliers <=
      outlier_summary$n_outside_1_5_iqr,
    na.rm = TRUE
  ),

  sum(flag_summary$n_flags) ==
    nrow(clinical_flags),

  all(
    clinical_flags$record_id %in%
      data$record_id
  ),

  identical(
    readRDS(input_file),
    data
  )
)

# ------------------------------------------------------------
# 12. Export analytical results
# ------------------------------------------------------------

output_tables <- list(

  clinical_descriptive_statistics =
    clinical_summary,

  clinical_outlier_summary =
    outlier_summary,

  bmi_consistency_summary =
    bmi_summary,

  lipid_consistency_summary =
    lipid_summary,

  clinical_qc_flag_summary =
    flag_summary,

  clinical_qc_summary =
    qc_summary,

  clinical_qc_flags_PRIVATE =
    clinical_flags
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
# 13. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: CLINICAL DATA QC\n")
cat("========================================\n")

cat("\nOVERALL QUALITY CONTROL SUMMARY\n")

print(
  qc_summary,
  n = Inf,
  width = Inf
)

cat("\nGROUP-SPECIFIC CLINICAL STATISTICS\n")

print(

  clinical_summary |>
    filter(scope != "Overall") |>
    select(
      scope,
      label,
      n_finite,
      n_missing,
      mean,
      sd,
      median,
      q1,
      q3,
      minimum,
      maximum
    ),

  n = Inf,
  width = Inf
)

cat("\nGROUP-SPECIFIC OUTLIER SCREENING\n")

print(

  outlier_summary |>
    filter(scope != "Overall") |>
    select(
      scope,
      label,
      n_finite,
      assessable,
      n_moderate_only,
      n_extreme_outliers,
      outlier_percent
    ),

  n = Inf,
  width = Inf
)

cat("\nBMI CONSISTENCY ASSESSMENT\n")

print(
  bmi_summary,
  n = Inf,
  width = Inf
)

cat("\nLIPID PROFILE CONSISTENCY\n")

print(
  lipid_summary,
  n = Inf,
  width = Inf
)

cat("\nAGGREGATE QC FLAGS\n")

print(
  flag_summary,
  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")

cat("- All original clinical measurements preserved.\n")
cat("- No missing values imputed.\n")
cat("- No outliers automatically removed.\n")
cat("- No records excluded.\n")
cat("- BMI recalculated for quality control only.\n")
cat("- Lipid checks are numerical screening procedures.\n")
cat("- QC flags do not establish measurement errors.\n")
cat("- No inferential statistical tests performed.\n")
cat("- Participant independence remains unverified.\n")
cat("- Record-level QC flags are confidential.\n")

cat("\nCLINICAL DATA QC: PASS\n")

# ============================================================
# End of script
# ============================================================
