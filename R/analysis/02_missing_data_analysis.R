
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 02_missing_data_analysis.R
# Purpose: Quantify missing data and assess missingness patterns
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

if (!file.exists(input_file)) {
  stop("Processed dataset was not found.")
}

data <- readRDS(input_file)

# ------------------------------------------------------------
# 2. Define original analytical variables
# ------------------------------------------------------------

# Identifiers and derived genetic variables are excluded
# to avoid counting redundant information.

variable_metadata <- tribble(
  ~variable, ~label, ~domain,

  "age_years", "Age", "Demographic",
  "sex", "Sex", "Demographic",

  "weight_kg", "Weight", "Anthropometric",
  "height_cm", "Height", "Anthropometric",
  "bmi_kg_m2", "Body mass index", "Anthropometric",

  "qt_ms", "QT interval", "Electrocardiographic",
  "qtc_recorded_ms", "Recorded QTc", "Electrocardiographic",
  "heart_rate_bpm", "Heart rate", "Electrocardiographic",

  "k897t_genotype", "K897T genotype", "Genetic",

  "herg1a_expression", "hERG1a expression", "Molecular",
  "herg1b_expression", "hERG1b expression", "Molecular",

  "total_cholesterol_mg_dl", "Total cholesterol", "Biochemical",
  "hdl_mg_dl", "HDL cholesterol", "Biochemical",
  "ldl_mg_dl", "LDL cholesterol", "Biochemical",
  "triglycerides_mg_dl", "Triglycerides", "Biochemical",
  "hba1c_percent", "HbA1c", "Biochemical",
  "glucose_mg_dl", "Glucose", "Biochemical",
  "alt_u_l", "ALT", "Biochemical",
  "ast_u_l", "AST", "Biochemical"
)

analysis_variables <- variable_metadata$variable

stopifnot(
  all(analysis_variables %in% names(data)),
  !anyNA(data$group),
  all(as.character(data$group) %in% c("CAD", "Control")),
  all(c("CAD", "Control") %in% as.character(data$group))
)

# ------------------------------------------------------------
# 3. Overall missingness
# ------------------------------------------------------------

overall_missingness <- tibble(
  variable = analysis_variables,

  n_total = nrow(data),

  n_available = vapply(
    data[analysis_variables],
    function(x) sum(!is.na(x)),
    integer(1)
  ),

  n_missing = vapply(
    data[analysis_variables],
    function(x) sum(is.na(x)),
    integer(1)
  )
) |>
  mutate(
    missing_percent = round(
      100 * n_missing / n_total,
      2
    ),

    completeness_percent = round(
      100 * n_available / n_total,
      2
    )
  ) |>
  left_join(
    variable_metadata,
    by = "variable"
  )

# ------------------------------------------------------------
# 4. Group-specific missingness
# ------------------------------------------------------------

calculate_group_missingness <- function(group_name) {

  subset_data <- data |>
    filter(group == group_name)

  tibble(
    group = group_name,
    variable = analysis_variables,
    n_total = nrow(subset_data),

    n_available = vapply(
      subset_data[analysis_variables],
      function(x) sum(!is.na(x)),
      integer(1)
    ),

    n_missing = vapply(
      subset_data[analysis_variables],
      function(x) sum(is.na(x)),
      integer(1)
    )
  ) |>
    mutate(
      missing_percent = round(
        100 * n_missing / n_total,
        2
      ),

      completeness_percent = round(
        100 * n_available / n_total,
        2
      )
    )
}

group_missingness <- bind_rows(
  calculate_group_missingness("CAD"),
  calculate_group_missingness("Control")
) |>
  left_join(
    variable_metadata,
    by = "variable"
  )

# ------------------------------------------------------------
# 5. Compare missingness between study groups
# ------------------------------------------------------------

compare_missingness <- function(variable) {

  missing_indicator <- is.na(data[[variable]])

  contingency_table <- table(
    factor(
      data$group,
      levels = c("CAD", "Control")
    ),

    factor(
      missing_indicator,
      levels = c(FALSE, TRUE)
    )
  )

  cad_available <- contingency_table[1, 1]
  cad_missing <- contingency_table[1, 2]

  control_available <- contingency_table[2, 1]
  control_missing <- contingency_table[2, 2]

  cad_missing_percent <- 100 * cad_missing /
    sum(contingency_table[1, ])

  control_missing_percent <- 100 * control_missing /
    sum(contingency_table[2, ])

  # Fisher's exact test remains applicable when one cell is zero.
  # Variables without variation in missingness are not tested.

  p_value <- if (
    any(colSums(contingency_table) == 0L)
  ) {
    NA_real_
  } else {
    fisher.test(contingency_table)$p.value
  }

  tibble(
    variable = variable,

    cad_available = cad_available,
    cad_missing = cad_missing,
    cad_missing_percent = cad_missing_percent,

    control_available = control_available,
    control_missing = control_missing,
    control_missing_percent = control_missing_percent,

    missingness_difference_pp =
      cad_missing_percent - control_missing_percent,

    p_value = p_value
  )
}

missingness_comparison <- bind_rows(
  lapply(
    analysis_variables,
    compare_missingness
  )
) |>
  mutate(

    # Exploratory adjustment across non-degenerate tests.

    p_fdr = p.adjust(
      p_value,
      method = "BH"
    )
  ) |>
  left_join(
    variable_metadata,
    by = "variable"
  )

# ------------------------------------------------------------
# 6. Aggregate missingness patterns
# ------------------------------------------------------------

missing_matrix <- is.na(
  data[analysis_variables]
)

missing_pattern <- apply(
  missing_matrix,
  1,
  function(x) {

    missing_variables <- analysis_variables[x]

    if (length(missing_variables) == 0L) {
      return("Complete record")
    }

    paste(
      missing_variables,
      collapse = "; "
    )
  }
)

missingness_patterns <- tibble(
  group = data$group,
  missing_pattern = missing_pattern,
  n_missing_variables = rowSums(missing_matrix)
) |>
  group_by(
    group,
    missing_pattern,
    n_missing_variables
  ) |>
  summarise(
    n_records = n(),
    .groups = "drop"
  ) |>
  group_by(group) |>
  mutate(
    group_percent = round(
      100 * n_records / sum(n_records),
      2
    )
  ) |>
  ungroup() |>
  arrange(
    group,
    desc(n_records)
  )

# ------------------------------------------------------------
# 7. Domain-level completeness
# ------------------------------------------------------------

domain_completeness <- bind_rows(
  lapply(
    unique(variable_metadata$domain),
    function(domain_name) {

      domain_variables <- variable_metadata |>
        filter(domain == domain_name) |>
        pull(variable)

      complete_domain <- complete.cases(
        data[domain_variables]
      )

      tibble(
        group = data$group,
        complete_domain = complete_domain
      ) |>
        group_by(group) |>
        summarise(
          domain = domain_name,
          n_total = n(),
          n_complete = sum(complete_domain),
          n_incomplete = sum(!complete_domain),

          completeness_percent = round(
            100 * mean(complete_domain),
            2
          ),

          .groups = "drop"
        )
    }
  )
)

# ------------------------------------------------------------
# 8. Analysis-specific sample availability
# ------------------------------------------------------------

analysis_sets <- list(

  "Genotype association" = c(
    "group",
    "k897t_genotype"
  ),

  "Isoform expression comparison" = c(
    "group",
    "herg1a_expression",
    "herg1b_expression"
  ),

  "Electrocardiographic analysis" = c(
    "group",
    "qt_ms",
    "qtc_recorded_ms",
    "heart_rate_bpm"
  ),

  "Core QT regression" = c(
    "group",
    "qt_ms",
    "heart_rate_bpm",
    "age_years",
    "sex",
    "k897t_genotype",
    "herg1a_expression",
    "herg1b_expression"
  ),

  "BMI-adjusted QT regression" = c(
    "group",
    "qt_ms",
    "heart_rate_bpm",
    "age_years",
    "sex",
    "k897t_genotype",
    "herg1a_expression",
    "herg1b_expression",
    "bmi_kg_m2"
  ),

  "All original analytical variables" = c(
    "group",
    analysis_variables
  )
)

analysis_availability <- bind_rows(
  lapply(
    names(analysis_sets),
    function(analysis_name) {

      variables <- analysis_sets[[analysis_name]]

      complete_record <- complete.cases(
        data[variables]
      )

      tibble(
        group = data$group,
        complete_record = complete_record
      ) |>
        group_by(group) |>
        summarise(
          analysis = analysis_name,

          n_total = n(),

          n_available = sum(complete_record),

          n_unavailable = sum(!complete_record),

          availability_percent = round(
            100 * mean(complete_record),
            2
          ),

          .groups = "drop"
        )
    }
  )
)

# ------------------------------------------------------------
# 9. Overall quality control summary
# ------------------------------------------------------------

qc_summary <- tibble(
  metric = c(
    "Total records",
    "Original analytical variables assessed",
    "Variables without missing values",
    "Variables with missing values",
    "Records complete across all assessed variables",
    "Records with at least one missing value",
    "Total missing data cells"
  ),

  value = c(
    nrow(data),
    length(analysis_variables),
    sum(overall_missingness$n_missing == 0),
    sum(overall_missingness$n_missing > 0),
    sum(rowSums(missing_matrix) == 0),
    sum(rowSums(missing_matrix) > 0),
    sum(missing_matrix)
  )
)

# ------------------------------------------------------------
# 10. Validate analytical outputs
# ------------------------------------------------------------

stopifnot(
  all(
    overall_missingness$n_available +
      overall_missingness$n_missing ==
      overall_missingness$n_total
  ),

  all(
    group_missingness$n_available +
      group_missingness$n_missing ==
      group_missingness$n_total
  ),

  sum(overall_missingness$n_missing) ==
    sum(group_missingness$n_missing),

  sum(missingness_patterns$n_records) ==
    nrow(data)
)

# ------------------------------------------------------------
# 11. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(
  missingness_overall = overall_missingness,
  missingness_by_group = group_missingness,
  missingness_group_comparison = missingness_comparison,
  missingness_patterns = missingness_patterns,
  missingness_by_domain = domain_completeness,
  analysis_sample_availability = analysis_availability,
  missingness_summary = qc_summary
)

for (table_name in names(output_tables)) {

  write.csv(
    output_tables[[table_name]],

    file.path(
      output_dir,
      paste0(table_name, ".csv")
    ),

    row.names = FALSE,
    na = ""
  )
}

# ------------------------------------------------------------
# 12. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: MISSING DATA ANALYSIS\n")
cat("========================================\n")

print(
  qc_summary,
  n = Inf,
  width = Inf
)

cat("\nOVERALL MISSINGNESS\n")

print(
  overall_missingness |>
    select(
      variable,
      n_available,
      n_missing,
      missing_percent
    ) |>
    arrange(desc(missing_percent)),
  n = Inf,
  width = Inf
)

cat("\nMISSINGNESS COMPARISON BETWEEN GROUPS\n")

print(
  missingness_comparison |>
    select(
      variable,
      cad_missing,
      control_missing,
      missingness_difference_pp,
      p_value,
      p_fdr
    ),
  n = Inf,
  width = Inf
)

cat("\nDOMAIN-LEVEL COMPLETENESS\n")

print(
  domain_completeness,
  n = Inf,
  width = Inf
)

cat("\nANALYSIS-SPECIFIC SAMPLE AVAILABILITY\n")

print(
  analysis_availability,
  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")
cat("- No records excluded.\n")
cat("- No missing values imputed.\n")
cat("- No patient-level data exported.\n")
cat("- Missingness tests are exploratory.\n")
cat("- Missingness mechanisms remain undetermined.\n")
cat("- Original analytical dataset remains unchanged.\n")

cat("\nMISSING DATA ANALYSIS: PASS\n")

# ============================================================
# End of script
# ============================================================
