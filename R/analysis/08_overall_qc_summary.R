
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 08_overall_qc_summary.R
# Purpose: Consolidate quality control results,
#          document analytical decisions, and assess
#          availability for subsequent statistical models
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

Sys.umask("0077")

qc_dir <- "results/qc"
figure_dir <- "results/figures/qc"

# ------------------------------------------------------------
# 1. Import existing QC outputs
# ------------------------------------------------------------

read_qc <- function(filename) {

  path <- file.path(qc_dir, filename)

  if (!file.exists(path)) {
    stop("Missing QC file: ", path)
  }

  as_tibble(
    read.csv(path, stringsAsFactors = FALSE)
  )
}

clean <- as_tibble(
  readRDS("data/processed/herg_cad_clean.rds")
)

expression_data <- as_tibble(
  readRDS(
    file.path(
      qc_dir,
      "expression_derived_PRIVATE.rds"
    )
  )
)

genotype_qc <- read_qc(
  "genotype_qc_summary.csv"
)

genotype_source <- read_qc(
  "genotype_source_coding_summary.csv"
)

expression_qc <- read_qc(
  "expression_qc_summary.csv"
)

expression_source <- read_qc(
  "expression_source_verification.csv"
)

identifier_pairs <- read_qc(
  "expression_identifier_pair_summary.csv"
)

hwe <- read_qc(
  "hardy_weinberg_summary.csv"
)

expression_repetition <- read_qc(
  "expression_repetition_summary.csv"
)

qtc_agreement <- read_qc(
  "qtc_method_agreement.csv"
)

# ------------------------------------------------------------
# 2. Cross-dataset consistency
# ------------------------------------------------------------

stopifnot(
  nrow(clean) == nrow(expression_data),

  anyDuplicated(clean$record_id) == 0L,

  identical(
    clean$record_id,
    expression_data$record_id
  ),

  identical(
    as.character(clean$group),
    as.character(expression_data$group)
  ),

  identical(
    clean$herg1a_expression,
    expression_data$herg1a_expression
  ),

  identical(
    clean$herg1b_expression,
    expression_data$herg1b_expression
  ),

  identical(
    as.character(clean$k897t_genotype),
    as.character(expression_data$k897t_genotype)
  ),

  nrow(clean) == 130L,

  sum(clean$group == "CAD") == 58L,

  sum(clean$group == "Control") == 72L
)

get_metric <- function(table, key) {

  value <- table$value[
    table$metric == key
  ]

  stopifnot(length(value) == 1L)

  as.character(value)
}

get_hwe_p <- function(selected_group) {

  value <- hwe$hwe_exact_p[
    hwe$scope == selected_group
  ]

  stopifnot(length(value) == 1L)

  sprintf("%.6f", value)
}

# ------------------------------------------------------------
# 3. Verify source alignment
# ------------------------------------------------------------

expected_source <- c(
  "Source hERG1a vs processed hERG1a",
  "Source hERG1b vs processed hERG1b",
  "Source hERG1a vs processed hERG1b",
  "Source hERG1b vs processed hERG1a",
  "Source study group vs processed group"
)

source_index <- match(
  expected_source,
  expression_source$comparison
)

stopifnot(
  !anyNA(source_index)
)

source_values <- as.logical(
  expression_source$identical_values[
    source_index
  ]
)

stopifnot(
  identical(
    source_values,
    c(TRUE, TRUE, FALSE, FALSE, TRUE)
  ),

  get_metric(
    genotype_source,
    "Source genotype alignment"
  ) == "PASS",

  get_metric(
    genotype_source,
    "Source study group alignment"
  ) == "PASS"
)

# ------------------------------------------------------------
# 4. Overall QC summary
# ------------------------------------------------------------

overall_qc <- tribble(
  ~domain, ~metric, ~value, ~status,

  "Dataset",
  "Total study records",
  as.character(nrow(clean)),
  "PASS",

  "Dataset",
  "CAD records",
  as.character(sum(clean$group == "CAD")),
  "PASS",

  "Dataset",
  "Control records",
  as.character(sum(clean$group == "Control")),
  "PASS",

  "Dataset",
  "Independent participants",
  "Reported by study investigator",
  "Assumption documented",

  "Dataset",
  "Repeated identifier pairs",
  get_metric(
    identifier_pairs,
    "Repeated identifier pairs"
  ),
  "Flag retained",

  "Dataset",
  "Pairs with identical expression values",
  get_metric(
    identifier_pairs,
    "Pairs with both expression values identical"
  ),
  "Flag retained",

  "Dataset",
  "Pairs with identical demographics, genotype and expression",
  get_metric(
    identifier_pairs,
    paste(
      "Pairs with identical group, age,",
      "sex, genotype and expression"
    )
  ),
  "Flag retained",

  "Genotype",
  "Available genotype records",
  get_metric(
    genotype_qc,
    "Available genotype records"
  ),
  "PASS",

  "Genotype",
  "Source carrier coding discrepancies",
  get_metric(
    genotype_qc,
    "Source carrier coding discrepancies"
  ),
  "PASS",

  "Genotype",
  "HWE exact p - CAD",
  get_hwe_p("CAD"),
  "HWE deviation",

  "Genotype",
  "HWE exact p - Control",
  get_hwe_p("Control"),
  "HWE deviation",

  "Expression",
  "hERG1a source alignment",
  "TRUE",
  "PASS",

  "Expression",
  "hERG1b source alignment",
  "TRUE",
  "PASS",

  "Expression",
  "Isoform column interchange",
  "Not detected",
  "PASS",

  "Expression",
  "Valid positive expression pairs",
  get_metric(
    expression_qc,
    "Valid positive expression pairs"
  ),
  "PASS",

  "Expression",
  "Valid log2 balance values",
  get_metric(
    expression_qc,
    "Valid log2 expression balance values"
  ),
  "PASS",

  "Expression",
  "Pseudocounts added",
  get_metric(
    expression_qc,
    "Pseudocounts added"
  ),
  "PASS",

  "ECG",
  "Available recorded QTc values",
  as.character(
    sum(expression_data$valid_recorded_qtc)
  ),
  "Incomplete coverage",

  "ECG",
  "Recorded QTc correction method",
  "Not independently verified",
  "Flag retained",

  "Clinical",
  "Source measurement inconsistencies",
  "HbA1c and lipid profile flags retained",
  "Flag retained",

  "Processing",
  "Records excluded during QC",
  "0",
  "PASS",

  "Processing",
  "Original measurements modified",
  "0",
  "PASS"
)

# ------------------------------------------------------------
# 5. QTc correction agreement summary
# ------------------------------------------------------------

qtc_best_agreement <- qtc_agreement |>
  filter(scope %in% c("CAD", "Control")) |>
  group_by(scope) |>
  slice_min(
    order_by = mean_absolute_difference_ms,
    n = 1,
    with_ties = FALSE
  ) |>
  ungroup()

overall_qc <- bind_rows(

  overall_qc,

  qtc_best_agreement |>
    transmute(
      domain = "ECG",

      metric = paste(
        "Lowest QTc mean absolute difference -",
        scope
      ),

      value = sprintf(
        "%s: %.3f ms",
        method,
        mean_absolute_difference_ms
      ),

      status = "Descriptive agreement only"
    )
)

# ------------------------------------------------------------
# 6. Document analytical decisions
# ------------------------------------------------------------

decision_log <- tribble(

  ~domain, ~decision, ~rationale, ~status,

  "Sample independence",
  "Retain all 130 records as independent participants",
  "Independence was reported by the study investigator; repeated profiles remain documented",
  "Investigator-reported assumption",

  "Repeated profiles",
  "Do not merge or remove repeated identifier or expression profiles",
  "Repeated values alone do not establish participant identity",
  "Retained QC flag",

  "Repeated profiles",
  "Use all available independent participant records; no identifier-based subset or clustering models",
  "Participant independence was reported by the study investigator; repeated profiles remain QC flags only",
  "Implemented",

  "Missing data",
  "No imputation during quality control",
  "Preserve original missingness and assess model-specific availability",
  "Implemented",

  "Outliers",
  "No automatic outlier exclusion",
  "Statistical outlier status does not establish measurement error",
  "Implemented",

  "Genotype",
  "Use C as the designated effect allele",
  "Maintain consistent coding-strand orientation",
  "Implemented",

  "Genotype",
  "Evaluate additive, dominant, recessive, overdominant and codominant models",
  "Distinct genetic models represent different association hypotheses",
  "Planned",

  "Genotype",
  "Retain HWE deviations in reporting",
  "Both groups show nominal HWE deviations",
  "Unresolved validation issue",

  "Genotype",
  "Avoid selecting genetic models solely by minimum p-value",
  "Reduce data-driven model selection bias",
  "Planned",

  "Expression",
  "Preserve original relative expression",
  "Maintain source-data integrity",
  "Implemented",

  "Expression",
  "Use log2-transformed relative expression",
  "Consistent with the reported relative qPCR expression scale",
  "Implemented",

  "Expression",
  "Do not add pseudocounts",
  "All original expression measurements are positive",
  "Implemented",

  "Expression",
  "Use log2(hERG1b) minus log2(hERG1a) as an exploratory contrast",
  "Reduces extreme right-skewness of the original-scale ratio",
  "Implemented",

  "Expression",
  "Do not interpret relative isoform balance as absolute transcript stoichiometry",
  "Cross-isoform calibration and assay comparability require verification",
  "Interpretation constraint",

  "Expression",
  "Do not include both isoforms and their log2 contrast in the same regression",
  "The three variables are linearly dependent",
  "Model specification constraint",

  "Expression",
  "Assess residual distributions rather than requiring normal predictors",
  "Predictor normality is not a general linear regression assumption",
  "Planned",

  "ECG",
  "Preserve recorded QTc values",
  "Original measurements must remain unchanged",
  "Implemented",

  "ECG",
  "Compare recorded QTc with alternative correction methods",
  "Substantial group-specific numerical discrepancies were observed",
  "Implemented",

  "ECG",
  "Finalize the primary QTc definition before association modeling",
  "Recorded correction method and control ECG profiles require consideration",
  "Pending",

  "ECG",
  "Use alternative QT correction formulas in sensitivity analyses",
  "Assess dependence on correction method",
  "Planned",

  "Clinical",
  "Retain HbA1c and lipid profile inconsistencies as QC flags",
  "Source measurement verification remains necessary",
  "Unresolved validation issue",

  "Statistical inference",
  "Account for multiple testing and report effect sizes",
  "Avoid interpretation based solely on nominal p-values",
  "Planned",

  "Clinical interpretation",
  "Treat QT and QTc as repolarization-related phenotypes",
  "Direct arrhythmic outcomes are not available",
  "Interpretation constraint",

  "Clinical interpretation",
  "Do not claim prediction of sudden cardiac death or diagnosis of LQTS",
  "No corresponding validated clinical endpoints are available",
  "Interpretation constraint",

  "Molecular interpretation",
  "Do not equate leukocyte expression with myocardial expression",
  "Tissue-specific expression requires external supporting evidence",
  "Interpretation constraint",

  "Machine learning",
  "Assess repeated-profile leakage in resampling",
  "Identical predictor profiles may inflate apparent validation performance",
  "Planned",

  "Data governance",
  "Keep patient-level datasets and results outside public GitHub repositories",
  "Protect confidential clinical and molecular information",
  "Required"
)

# ------------------------------------------------------------
# 7. Model-specific availability
# ------------------------------------------------------------

model_data <- expression_data |>
  mutate(

    age_sex_available = (
      is.finite(age_years) &
      !is.na(sex)
    ),

    genotype_available =
      !is.na(k897t_genotype),

    expression_1a_available =
      is.finite(herg1a_log2),

    expression_1b_available =
      is.finite(herg1b_log2),

    balance_available =
      is.finite(herg_isoform_balance_log2),

    all_molecular_available = (
      genotype_available &
      expression_1a_available &
      expression_1b_available &
      balance_available &
      age_sex_available
    )
  )

availability_summary <- function(
  data,
  selected_group
) {

  tibble(
    scope = selected_group,

    analysis = c(
      "Genotype distribution",
      "hERG1a group comparison",
      "hERG1b group comparison",
      "Relative isoform balance comparison",
      "Adjusted genotype-expression models",
      "Recorded QTc clinical baseline model",
      "Recorded QTc integrated molecular model",
      "QT and heart rate integrated model",
      "Recalculated QTc integrated molecular model"
    ),

    n_total = nrow(data),

    n_available = c(

      sum(data$genotype_available),

      sum(data$expression_1a_available),

      sum(data$expression_1b_available),

      sum(data$balance_available),

      sum(data$all_molecular_available),

      sum(
        data$valid_recorded_qtc &
        data$age_sex_available
      ),

      sum(
        data$valid_recorded_qtc &
        data$all_molecular_available
      ),

      sum(
        data$valid_qt &
        data$valid_hr &
        data$all_molecular_available
      ),

      sum(
        data$valid_qt &
        data$valid_hr &
        data$all_molecular_available
      )
    ),

    n_unavailable =
      n_total - n_available,

    availability_percent =
      100 * n_available / n_total,

    assessment =
      "Data availability only; not model validation"
  )
}

model_readiness <- bind_rows(

  availability_summary(
    model_data,
    "Overall"
  ),

  availability_summary(
    filter(model_data, group == "CAD"),
    "CAD"
  ),

  availability_summary(
    filter(model_data, group == "Control"),
    "Control"
  )
)

# ------------------------------------------------------------
# 8. Figure inventory
# ------------------------------------------------------------

figure_inventory <- tribble(

  ~domain, ~figure,

  "Clinical QC",
  "missingness_heatmap",

  "Clinical QC",
  "clinical_outlier_burden",

  "Clinical QC",
  "hba1c_distribution",

  "Clinical QC",
  "lipid_profile_consistency",

  "ECG QC",
  "qt_distribution",

  "ECG QC",
  "qtc_distribution",

  "ECG QC",
  "heart_rate_distribution",

  "ECG QC",
  "qt_heart_rate_relationship",

  "ECG QC",
  "bland_altman_bazett",

  "ECG QC",
  "bland_altman_fridericia",

  "ECG QC",
  "bland_altman_framingham",

  "ECG QC",
  "bland_altman_hodges",

  "ECG QC",
  "qtc_agreement_summary",

  "ECG QC",
  "qtc_agreement_cad",

  "ECG QC",
  "qtc_heart_rate_dependency",

  "ECG QC",
  "qtc_discrepancy_profile",

  "Genotype QC",
  "genotype_composition",

  "Genotype QC",
  "allele_composition",

  "Genotype QC",
  "hwe_observed_expected_cad",

  "Genotype QC",
  "hwe_observed_expected_control",

  "Genotype QC",
  "hwe_ternary_plot",

  "Genotype QC",
  "genotype_heterozygosity",

  "Expression QC",
  "herg1a_expression_distribution",

  "Expression QC",
  "herg1b_expression_distribution",

  "Expression QC",
  "herg_isoform_balance",

  "Expression QC",
  "expression_skewness_comparison",

  "Expression QC",
  "herg1a_qq_plot",

  "Expression QC",
  "herg1b_qq_plot",

  "Expression QC",
  "isoform_expression_correlation",

  "Expression QC",
  "herg1a_genotype_expression",

  "Expression QC",
  "herg1b_genotype_expression",

  "Expression QC",
  "isoform_balance_by_genotype",

  "Expression QC",
  "expression_outlier_burden"
)

file_available <- function(
  filenames,
  extension
) {

  paths <- file.path(
    figure_dir,
    paste0(
      filenames,
      ".",
      extension
    )
  )

  file.exists(paths) &
    !is.na(file.info(paths)$size) &
    file.info(paths)$size > 0
}

figure_inventory <- figure_inventory |>
  mutate(

    pdf_available =
      file_available(figure, "pdf"),

    svg_available =
      file_available(figure, "svg"),

    png_available =
      file_available(figure, "png"),

    tiff_available =
      file_available(figure, "tiff"),

    all_formats_available = (
      pdf_available &
      svg_available &
      png_available &
      tiff_available
    ),

    export_status = if_else(
      all_formats_available,
      "Complete",
      "Incomplete"
    )
  )

figure_summary <- figure_inventory |>
  group_by(domain) |>
  summarise(

    planned_figures = n(),

    complete_figures =
      sum(all_formats_available),

    incomplete_figures =
      sum(!all_formats_available),

    .groups = "drop"
  )

# ------------------------------------------------------------
# 9. Validate consolidated results
# ------------------------------------------------------------

stopifnot(

  nrow(figure_inventory) == 33L,

  anyDuplicated(
    figure_inventory$figure
  ) == 0L,

  all(model_readiness$n_available >= 0),

  all(
    model_readiness$n_available <=
      model_readiness$n_total
  ),

  all(
    model_readiness$n_available +
      model_readiness$n_unavailable ==
      model_readiness$n_total
  ),

  identical(
    as_tibble(
      readRDS(
        "data/processed/herg_cad_clean.rds"
      )
    ),
    clean
  )
)

# ------------------------------------------------------------
# 10. Export aggregate QC outputs
# ------------------------------------------------------------

output_tables <- list(

  overall_qc_summary =
    overall_qc,

  overall_qc_decision_log =
    decision_log,

  overall_model_readiness =
    model_readiness,

  overall_figure_inventory =
    figure_inventory
)

for (table_name in names(output_tables)) {

  output_file <- file.path(
    qc_dir,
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
# 11. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("hERG-CAD: OVERALL QUALITY CONTROL\n")
cat("========================================\n")

cat("\nOVERALL QC SUMMARY\n")

print(
  overall_qc,
  n = Inf,
  width = Inf
)

cat("\nEXPRESSION PROFILE REPETITION\n")

print(
  expression_repetition,
  n = Inf,
  width = Inf
)

cat("\nMODEL-SPECIFIC DATA AVAILABILITY\n")

print(
  model_readiness,
  n = Inf,
  width = Inf
)

cat("\nFIGURE INVENTORY\n")

print(
  figure_summary,
  n = Inf,
  width = Inf
)

cat(
  "\nComplete figure exports:",
  sum(figure_inventory$all_formats_available),
  "/",
  nrow(figure_inventory),
  "\n"
)

if (any(!figure_inventory$all_formats_available)) {

  cat("\nINCOMPLETE FIGURE EXPORTS\n")

  print(
    figure_inventory |>
      filter(!all_formats_available),
    n = Inf,
    width = Inf
  )
}

cat("\nUNRESOLVED QC ISSUES\n")

print(
  overall_qc |>
    filter(status != "PASS"),
  n = Inf,
  width = Inf
)

cat("\nANALYTICAL DECISION LOG\n")

print(
  decision_log,
  n = Inf,
  width = Inf
)

cat("\nFINAL NOTES\n")

cat("- All original study records were retained.\n")
cat("- No original measurements were modified.\n")
cat("- Participant independence was investigator-reported.\n")
cat("- Repeated profiles remain documented.\n")
cat("- Outstanding QC issues remain explicitly recorded.\n")
cat("- Figure file availability does not establish visual quality.\n")
cat("- Model availability does not establish model validity.\n")
cat("- No association tests were performed in this script.\n")
cat("- QC consolidation is not biological validation.\n")

cat("\nOVERALL QC CONSOLIDATION: PASS\n")

# ============================================================
# End of script
# ============================================================
