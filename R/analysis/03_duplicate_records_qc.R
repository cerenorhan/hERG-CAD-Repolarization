
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 03_duplicate_records_qc.R
# Purpose: Assess repeated records and measurement profiles
# ============================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tibble)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Input and output configuration
# ------------------------------------------------------------

raw_file <- "data/raw/HERGs_NADA_amine.sav"
processed_file <- "data/processed/herg_cad_clean.rds"
output_dir <- "results/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(raw_file),
  file.exists(processed_file)
)

# ------------------------------------------------------------
# 2. Import source and analytical datasets
# ------------------------------------------------------------

raw_data <- haven::read_sav(
  raw_file,
  user_na = FALSE,
  .name_repair = "check_unique"
)

data <- readRDS(processed_file)

stopifnot(
  nrow(raw_data) == nrow(data),
  anyDuplicated(data$record_id) == 0L,
  all(c("number", "name") %in% names(raw_data)),
  !anyNA(data$group)
)

# ------------------------------------------------------------
# 3. Verify alignment between datasets
# ------------------------------------------------------------

numeric_mapping <- c(
  age_years = "age",
  weight_kg = "Weight",
  height_cm = "Height",
  bmi_kg_m2 = "BMI",
  herg1a_expression = "herg1a",
  herg1b_expression = "herg1b",
  qt_ms = "QT",
  qtc_recorded_ms = "QTC",
  heart_rate_bpm = "Heart_rate",
  total_cholesterol_mg_dl = "TC",
  hdl_mg_dl = "HDL",
  ldl_mg_dl = "LDL",
  triglycerides_mg_dl = "TG",
  hba1c_percent = "HbA1c",
  glucose_mg_dl = "Glucose",
  alt_u_l = "ALT",
  ast_u_l = "AST"
)

for (variable in names(numeric_mapping)) {

  source_variable <- numeric_mapping[[variable]]

  source_values <- as.numeric(
    haven::zap_labels(
      raw_data[[source_variable]]
    )
  )

  processed_values <- as.numeric(
    data[[variable]]
  )

  if (!identical(source_values, processed_values)) {
    stop(
      "Source alignment mismatch: ",
      variable
    )
  }
}

expected_group <- c("CAD", "Control")[
  as.integer(raw_data$pat_cont)
]

expected_sex <- c("Female", "Male")[
  as.integer(raw_data$sex)
]

expected_genotype <- c("AA", "AC", "CC")[
  as.integer(raw_data$K897T)
]

stopifnot(
  identical(expected_group, as.character(data$group)),
  identical(expected_sex, as.character(data$sex)),
  identical(
    expected_genotype,
    as.character(data$k897t_genotype)
  ),
  identical(
    data$record_id,
    sprintf("HERG_%04d", seq_len(nrow(raw_data)))
  )
)

# ------------------------------------------------------------
# 4. Normalize potential source identifiers
# ------------------------------------------------------------

# Source identifiers are used only for local auditing.
# They are never written to output files.

normalize_identifier <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("[[:space:]]+", " ", x)
  x <- toupper(x)

  x[!is.na(x) & x == ""] <- NA_character_

  x
}

audit_data <- data |>
  mutate(
    source_number = normalize_identifier(
      raw_data$number
    ),

    source_name = normalize_identifier(
      raw_data$name
    )
  )

# ------------------------------------------------------------
# 5. Define analytical profiles
# ------------------------------------------------------------

anthropometric_variables <- c(
  "weight_kg",
  "height_cm",
  "bmi_kg_m2"
)

ecg_variables <- c(
  "qt_ms",
  "qtc_recorded_ms",
  "heart_rate_bpm"
)

lipid_variables <- c(
  "total_cholesterol_mg_dl",
  "hdl_mg_dl",
  "ldl_mg_dl",
  "triglycerides_mg_dl"
)

liver_variables <- c(
  "alt_u_l",
  "ast_u_l"
)

biochemical_variables <- c(
  lipid_variables,
  "hba1c_percent",
  "glucose_mg_dl",
  liver_variables
)

molecular_variables <- c(
  "k897t_genotype",
  "herg1a_expression",
  "herg1b_expression"
)

clinical_variables <- c(
  "age_years",
  "sex",
  anthropometric_variables,
  ecg_variables,
  biochemical_variables
)

analytical_variables <- c(
  clinical_variables,
  molecular_variables
)

stopifnot(
  all(analytical_variables %in% names(audit_data))
)

# ------------------------------------------------------------
# 6. Repeated-profile assessment function
# ------------------------------------------------------------

audit_profile <- function(
  dataset,
  keys,
  profile_name,
  scope_name,
  require_complete = TRUE
) {

  stopifnot(
    all(keys %in% names(dataset))
  )

  # Missing-only or partially observed measurement profiles
  # are excluded from complete-profile assessments.

  eligible <- if (require_complete) {

    complete.cases(dataset[, keys, drop = FALSE])

  } else {

    rep(TRUE, nrow(dataset))
  }

  eligible_data <- dataset[
    eligible,
    ,
    drop = FALSE
  ]

  # Group records by exact equality of selected variables.

  clustered_data <- eligible_data |>
    group_by(
      across(all_of(keys))
    ) |>
    mutate(
      .cluster = cur_group_id()
    ) |>
    ungroup()

  cluster_statistics <- clustered_data |>
    group_by(.cluster) |>
    summarise(

      n_records = n(),

      n_study_groups = n_distinct(
        group,
        na.rm = TRUE
      ),

      n_genotypes = n_distinct(
        k897t_genotype,
        na.rm = TRUE
      ),

      record_ids = paste(
        record_id,
        collapse = "; "
      ),

      .groups = "drop"
    )

  repeated_clusters <- cluster_statistics |>
    filter(n_records > 1L)

  # Repeated records include all members of repeated clusters.
  # Excess records are counts beyond one record per cluster.
  # Neither measure establishes confirmed duplicate individuals.

  summary <- tibble(

    profile = profile_name,

    scope = scope_name,

    n_total = nrow(dataset),

    n_eligible = nrow(eligible_data),

    n_ineligible =
      nrow(dataset) - nrow(eligible_data),

    n_unique_profiles = nrow(
      cluster_statistics
    ),

    n_repeated_profiles = nrow(
      repeated_clusters
    ),

    n_records_in_repeated_profiles = sum(
      repeated_clusters$n_records
    ),

    n_excess_records = sum(
      repeated_clusters$n_records - 1L
    ),

    largest_profile_size = max(
      c(0L, cluster_statistics$n_records)
    ),

    n_cross_group_profiles = sum(
      repeated_clusters$n_study_groups > 1L
    ),

    n_genotype_discordant_profiles = sum(
      repeated_clusters$n_genotypes > 1L
    )
  ) |>
    mutate(

      repeated_record_percent = if_else(

        n_eligible > 0L,

        round(
          100 *
            n_records_in_repeated_profiles /
            pmax(n_eligible, 1L),
          2
        ),

        NA_real_
      )
    )

  # Export analytical record codes only.
  # The original grouping values are excluded.

  details <- repeated_clusters |>
    arrange(
      desc(n_records),
      .cluster
    ) |>
    transmute(

      profile = profile_name,

      scope = scope_name,

      cluster_id = sprintf(
        "CL_%04d",
        row_number()
      ),

      n_records,
      n_study_groups,
      n_genotypes,
      record_ids
    )

  list(
    summary = summary,
    details = details
  )
}

# ------------------------------------------------------------
# 7. Define individual quality control assessments
# ------------------------------------------------------------

profile_definitions <- list(

  source_number = list(
    keys = "source_number",
    require_complete = TRUE
  ),

  source_name = list(
    keys = "source_name",
    require_complete = TRUE
  ),

  combined_source_identifiers = list(
    keys = c("source_number", "source_name"),
    require_complete = TRUE
  ),

  exact_analytical_profile = list(
    keys = c("group", analytical_variables),
    require_complete = FALSE
  ),

  exact_analytical_profile_without_group = list(
    keys = analytical_variables,
    require_complete = FALSE
  ),

  complete_clinical_profile = list(
    keys = clinical_variables,
    require_complete = TRUE
  ),

  clinical_profile_including_missingness = list(
    keys = clinical_variables,
    require_complete = FALSE
  ),

  demographic_ecg_profile = list(
    keys = c(
      "age_years",
      "sex",
      ecg_variables
    ),
    require_complete = TRUE
  ),

  ecg_profile = list(
    keys = ecg_variables,
    require_complete = TRUE
  ),

  anthropometric_profile = list(
    keys = anthropometric_variables,
    require_complete = TRUE
  ),

  lipid_profile = list(
    keys = lipid_variables,
    require_complete = TRUE
  ),

  liver_enzyme_profile = list(
    keys = liver_variables,
    require_complete = TRUE
  ),

  biochemical_profile = list(
    keys = biochemical_variables,
    require_complete = TRUE
  ),

  expression_profile = list(
    keys = c(
      "herg1a_expression",
      "herg1b_expression"
    ),
    require_complete = TRUE
  ),

  molecular_profile = list(
    keys = molecular_variables,
    require_complete = TRUE
  )
)

# ------------------------------------------------------------
# 8. Overall and group-specific assessments
# ------------------------------------------------------------

analysis_scopes <- list(

  Overall = audit_data,

  CAD = audit_data |>
    filter(group == "CAD"),

  Control = audit_data |>
    filter(group == "Control")
)

audit_results <- list()

for (scope_name in names(analysis_scopes)) {

  for (profile_name in names(profile_definitions)) {

    definition <- profile_definitions[[profile_name]]

    result_name <- paste(
      scope_name,
      profile_name,
      sep = "__"
    )

    audit_results[[result_name]] <- audit_profile(

      dataset = analysis_scopes[[scope_name]],

      keys = definition$keys,

      profile_name = profile_name,

      scope_name = scope_name,

      require_complete =
        definition$require_complete
    )
  }
}

duplicate_summary <- bind_rows(
  lapply(
    audit_results,
    function(x) x$summary
  )
)

duplicate_details <- bind_rows(
  lapply(
    audit_results,
    function(x) x$details
  )
)

# ------------------------------------------------------------
# 9. Source identifier summary
# ------------------------------------------------------------

identifier_profiles <- c(
  "source_number",
  "source_name",
  "combined_source_identifiers"
)

identifier_summary <- duplicate_summary |>
  filter(
    profile %in% identifier_profiles
  )

# ------------------------------------------------------------
# 10. Measurement repetition summary
# ------------------------------------------------------------

measurement_summary <- duplicate_summary |>
  filter(
    !profile %in% identifier_profiles
  )

ecg_summary <- duplicate_summary |>
  filter(
    profile %in% c(
      "ecg_profile",
      "demographic_ecg_profile"
    )
  )

# ------------------------------------------------------------
# 11. Validate analytical outputs
# ------------------------------------------------------------

stopifnot(

  all(
    duplicate_summary$n_eligible +
      duplicate_summary$n_ineligible ==
      duplicate_summary$n_total
  ),

  all(
    duplicate_summary$n_unique_profiles +
      duplicate_summary$n_excess_records ==
      duplicate_summary$n_eligible
  ),

  all(
    duplicate_summary$n_records_in_repeated_profiles <=
      duplicate_summary$n_eligible
  ),

  all(
    duplicate_summary$n_cross_group_profiles <=
      duplicate_summary$n_repeated_profiles
  ),

  nrow(audit_data) == nrow(data)
)

# ------------------------------------------------------------
# 12. Export quality control results
# ------------------------------------------------------------

output_tables <- list(

  duplicate_records_summary =
    duplicate_summary,

  identifier_repetition_summary =
    identifier_summary,

  measurement_repetition_summary =
    measurement_summary,

  ecg_repetition_summary =
    ecg_summary,

  repeated_profile_details_PRIVATE =
    duplicate_details
)

for (table_name in names(output_tables)) {

  output_file <- file.path(
    output_dir,
    paste0(table_name, ".csv")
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
cat("hERG-CAD: DUPLICATE RECORDS QC\n")
cat("========================================\n")

cat("\nSOURCE ALIGNMENT: PASS\n")

cat("\nSOURCE IDENTIFIER REPETITION\n")

print(

  identifier_summary |>
    select(
      profile,
      scope,
      n_eligible,
      n_unique_profiles,
      n_repeated_profiles,
      n_records_in_repeated_profiles,
      largest_profile_size,
      n_cross_group_profiles,
      n_genotype_discordant_profiles
    ),

  n = Inf,
  width = Inf
)

cat("\nEXACT ANALYTICAL PROFILE REPETITION\n")

print(

  duplicate_summary |>
    filter(
      grepl(
        "^exact_analytical_profile",
        profile
      )
    ) |>
    select(
      profile,
      scope,
      n_eligible,
      n_unique_profiles,
      n_repeated_profiles,
      n_excess_records,
      n_cross_group_profiles
    ),

  n = Inf,
  width = Inf
)

cat("\nECG PROFILE REPETITION\n")

print(

  ecg_summary |>
    select(
      profile,
      scope,
      n_eligible,
      n_unique_profiles,
      n_repeated_profiles,
      n_records_in_repeated_profiles,
      largest_profile_size
    ),

  n = Inf,
  width = Inf
)

cat("\nMEASUREMENT REPETITION: GROUP-SPECIFIC\n")

print(

  measurement_summary |>
    filter(
      scope != "Overall"
    ) |>
    select(
      profile,
      scope,
      n_eligible,
      n_unique_profiles,
      n_repeated_profiles,
      n_records_in_repeated_profiles,
      repeated_record_percent
    ),

  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")

cat("- Original source identifiers were not exported.\n")
cat("- Source and analytical data alignment verified.\n")
cat("- Repeated profiles do not establish duplicate individuals.\n")
cat("- Genotype discordance is a screening flag only.\n")
cat("- Missing-only ECG profiles were not counted.\n")
cat("- No records were automatically excluded.\n")
cat("- No measurements were modified.\n")
cat("- Analytical record-level audit details are confidential.\n")

cat("\nDUPLICATE RECORDS QC: PASS\n")

# ============================================================
# End of script
# ============================================================
