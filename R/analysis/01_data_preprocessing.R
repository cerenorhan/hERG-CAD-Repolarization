
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 01_data_preprocessing.R
# Purpose: Data standardization and de-identification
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

input_file <- "data/raw/HERGs_NADA_amine.sav"
processed_dir <- "data/processed"
qc_dir <- "results/qc"

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  qc_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop("Input SPSS file was not found.")
}

# ------------------------------------------------------------
# 2. Import original SPSS dataset
# ------------------------------------------------------------

raw_data <- haven::read_sav(
  input_file,
  user_na = FALSE,
  .name_repair = "check_unique"
)

if (nrow(raw_data) == 0L) {
  stop("The input dataset contains no records.")
}

# ------------------------------------------------------------
# 3. Validate expected source variables
# ------------------------------------------------------------

required_variables <- c(
  "pat_cont",
  "age",
  "sex",
  "Weight",
  "Height",
  "BMI",
  "herg1a",
  "herg1b",
  "QT",
  "QTC",
  "Heart_rate",
  "K897T",
  "K897T_healthy_mut",
  "TC",
  "HDL",
  "LDL",
  "TG",
  "HbA1c",
  "Glucose",
  "ALT",
  "AST"
)

missing_variables <- setdiff(
  required_variables,
  names(raw_data)
)

if (length(missing_variables) > 0L) {
  stop(
    "Required variables are missing: ",
    paste(missing_variables, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 4. Numeric conversion and categorical validation
# ------------------------------------------------------------

get_numeric <- function(variable) {

  x <- raw_data[[variable]]

  if (!is.numeric(x)) {
    stop("Non-numeric source variable: ", variable)
  }

  as.numeric(haven::zap_labels(x))
}

validate_codes <- function(x, allowed, variable) {

  unexpected <- setdiff(
    unique(x[!is.na(x)]),
    allowed
  )

  if (length(unexpected) > 0L) {
    stop(
      "Unexpected codes detected in ",
      variable,
      ": ",
      paste(unexpected, collapse = ", ")
    )
  }

  invisible(TRUE)
}

group_code <- get_numeric("pat_cont")
sex_code <- get_numeric("sex")
genotype_code <- get_numeric("K897T")

carrier_original <- get_numeric(
  "K897T_healthy_mut"
)

validate_codes(group_code, c(1, 2), "pat_cont")
validate_codes(sex_code, c(1, 2), "sex")
validate_codes(genotype_code, c(1, 2, 3), "K897T")

validate_codes(
  carrier_original,
  c(1, 2),
  "K897T_healthy_mut"
)

# ------------------------------------------------------------
# 5. Construct de-identified analytical dataset
# ------------------------------------------------------------

# Record IDs preserve the original SPSS row order.
# They identify records, not independently verified individuals.
# Original name and number fields are deliberately excluded.

data_clean <- tibble(

  record_id = sprintf(
    "HERG_%04d",
    seq_len(nrow(raw_data))
  ),

  group = factor(
    group_code,
    levels = c(2, 1),
    labels = c("Control", "CAD")
  ),

  age_years = get_numeric("age"),

  sex = factor(
    sex_code,
    levels = c(1, 2),
    labels = c("Female", "Male")
  ),

  weight_kg = get_numeric("Weight"),
  height_cm = get_numeric("Height"),
  bmi_kg_m2 = get_numeric("BMI"),

  herg1a_expression = get_numeric("herg1a"),
  herg1b_expression = get_numeric("herg1b"),

  qt_ms = get_numeric("QT"),
  qtc_recorded_ms = get_numeric("QTC"),
  heart_rate_bpm = get_numeric("Heart_rate"),

  k897t_genotype = factor(
    genotype_code,
    levels = c(1, 2, 3),
    labels = c("AA", "AC", "CC")
  ),

  total_cholesterol_mg_dl = get_numeric("TC"),
  hdl_mg_dl = get_numeric("HDL"),
  ldl_mg_dl = get_numeric("LDL"),
  triglycerides_mg_dl = get_numeric("TG"),

  hba1c_percent = get_numeric("HbA1c"),
  glucose_mg_dl = get_numeric("Glucose"),

  alt_u_l = get_numeric("ALT"),
  ast_u_l = get_numeric("AST")
)

# ------------------------------------------------------------
# 6. Derive genetic inheritance models
# ------------------------------------------------------------

data_clean <- data_clean |>
  mutate(

    cad_status = as.integer(group == "CAD"),

    k897t_additive = match(
      k897t_genotype,
      c("AA", "AC", "CC")
    ) - 1L,

    k897t_dominant = as.integer(
      k897t_genotype %in% c("AC", "CC")
    ),

    k897t_recessive = as.integer(
      k897t_genotype == "CC"
    ),

    k897t_overdominant = as.integer(
      k897t_genotype == "AC"
    ),

    k897t_dominant = if_else(
      is.na(k897t_genotype),
      NA_integer_,
      k897t_dominant
    )
  )

# The categorical genotype variable is retained for the
# codominant model, with AA as the reference category.

# ------------------------------------------------------------
# 7. Validate original carrier coding
# ------------------------------------------------------------

expected_carrier_code <- ifelse(
  is.na(data_clean$k897t_dominant),
  NA_real_,
  data_clean$k897t_dominant + 1
)

comparable_carrier_records <- (
  !is.na(carrier_original) &
  !is.na(expected_carrier_code)
)

carrier_mismatch <- (
  comparable_carrier_records &
  carrier_original != expected_carrier_code
)

n_carrier_mismatches <- sum(
  carrier_mismatch,
  na.rm = TRUE
)

if (n_carrier_mismatches > 0L) {
  warning(
    n_carrier_mismatches,
    " inconsistencies detected in original carrier coding. ",
    "Review during genotype quality control."
  )
}

# ------------------------------------------------------------
# 8. Dataset integrity checks
# ------------------------------------------------------------

stopifnot(
  nrow(data_clean) == nrow(raw_data),
  anyDuplicated(data_clean$record_id) == 0L,
  !any(c(
    "name",
    "number",
    "filter_$"
  ) %in% names(data_clean)),
  identical(levels(data_clean$group), c("Control", "CAD")),
  identical(levels(data_clean$k897t_genotype), c("AA", "AC", "CC"))
)

# ------------------------------------------------------------
# 9. Construct data dictionary
# ------------------------------------------------------------

data_dictionary <- tribble(

  ~variable, ~source_variable, ~description, ~unit_or_coding,

  "record_id", "Derived",
  "Unique analytical record identifier", "Character",

  "group", "pat_cont",
  "Study group", "Control; CAD",

  "age_years", "age",
  "Age", "Years",

  "sex", "sex",
  "Recorded sex", "Female; Male",

  "weight_kg", "Weight",
  "Body weight", "kg",

  "height_cm", "Height",
  "Body height", "cm",

  "bmi_kg_m2", "BMI",
  "Recorded body mass index", "kg/m2",

  "herg1a_expression", "herg1a",
  "Relative hERG1a mRNA expression", "Relative expression",

  "herg1b_expression", "herg1b",
  "Relative hERG1b mRNA expression", "Relative expression",

  "qt_ms", "QT",
  "Uncorrected QT interval", "ms",

  "qtc_recorded_ms", "QTC",
  "Original recorded corrected QT interval", "ms",

  "heart_rate_bpm", "Heart_rate",
  "Recorded heart rate", "bpm",

  "k897t_genotype", "K897T",
  "KCNH2 rs1805123 genotype", "AA; AC; CC",

  "total_cholesterol_mg_dl", "TC",
  "Total cholesterol", "mg/dL",

  "hdl_mg_dl", "HDL",
  "High-density lipoprotein cholesterol", "mg/dL",

  "ldl_mg_dl", "LDL",
  "Low-density lipoprotein cholesterol", "mg/dL",

  "triglycerides_mg_dl", "TG",
  "Triglycerides", "mg/dL",

  "hba1c_percent", "HbA1c",
  "Glycated hemoglobin", "%",

  "glucose_mg_dl", "Glucose",
  "Recorded glucose concentration", "mg/dL",

  "alt_u_l", "ALT",
  "Alanine aminotransferase", "U/L",

  "ast_u_l", "AST",
  "Aspartate aminotransferase", "U/L",

  "cad_status", "Derived from pat_cont",
  "Binary CAD status", "0=Control; 1=CAD",

  "k897t_additive", "Derived from K897T",
  "C allele dosage", "0=AA; 1=AC; 2=CC",

  "k897t_dominant", "Derived from K897T",
  "Dominant genetic model", "0=AA; 1=AC/CC",

  "k897t_recessive", "Derived from K897T",
  "Recessive genetic model", "0=AA/AC; 1=CC",

  "k897t_overdominant", "Derived from K897T",
  "Overdominant genetic model", "0=AA/CC; 1=AC"
)

stopifnot(
  identical(
    data_dictionary$variable,
    names(data_clean)
  )
)

data_dictionary <- data_dictionary |>
  mutate(
    data_type = vapply(
      data_clean,
      function(x) paste(class(x), collapse = "; "),
      character(1)
    )
  )

# ------------------------------------------------------------
# 10. Create preprocessing summary
# ------------------------------------------------------------

preprocessing_summary <- tibble(

  metric = c(
    "Original records",
    "Processed records",
    "Original variables",
    "Processed variables",
    "Records excluded",
    "Unique record identifiers",
    "CAD records",
    "Control records",
    "Records with genotype information",
    "Records with hERG1a expression",
    "Records with hERG1b expression",
    "Records with QT information",
    "Records with recorded QTc information",
    "Carrier coding records compared",
    "Original carrier coding inconsistencies"
  ),

  value = c(
    nrow(raw_data),
    nrow(data_clean),
    ncol(raw_data),
    ncol(data_clean),
    nrow(raw_data) - nrow(data_clean),
    dplyr::n_distinct(data_clean$record_id),
    sum(data_clean$group == "CAD", na.rm = TRUE),
    sum(data_clean$group == "Control", na.rm = TRUE),
    sum(!is.na(data_clean$k897t_genotype)),
    sum(!is.na(data_clean$herg1a_expression)),
    sum(!is.na(data_clean$herg1b_expression)),
    sum(!is.na(data_clean$qt_ms)),
    sum(!is.na(data_clean$qtc_recorded_ms)),
    sum(comparable_carrier_records),
    n_carrier_mismatches
  )
)

# ------------------------------------------------------------
# 11. Save analytical dataset and metadata
# ------------------------------------------------------------

processed_file <- file.path(
  processed_dir,
  "herg_cad_clean.rds"
)

saveRDS(
  data_clean,
  processed_file,
  compress = "xz"
)

Sys.chmod(processed_file, mode = "0600")

write.csv(
  data_dictionary,
  file.path(qc_dir, "data_dictionary.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  preprocessing_summary,
  file.path(qc_dir, "preprocessing_summary.csv"),
  row.names = FALSE
)

# Confirm that the serialized dataset is readable.

stopifnot(
  identical(
    readRDS(processed_file),
    data_clean
  )
)

# ------------------------------------------------------------
# 12. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: DATA PREPROCESSING\n")
cat("========================================\n")

print(
  preprocessing_summary,
  n = Inf,
  width = Inf
)

cat("\nSTUDY GROUP DISTRIBUTION\n")

print(
  table(data_clean$group, useNA = "ifany")
)

cat("\nSEX DISTRIBUTION BY STUDY GROUP\n")

print(
  table(
    data_clean$group,
    data_clean$sex,
    useNA = "ifany"
  )
)

cat("\nGENOTYPE DISTRIBUTION BY STUDY GROUP\n")

print(
  table(
    data_clean$group,
    data_clean$k897t_genotype,
    useNA = "ifany"
  )
)

cat("\nDOMINANT GENETIC MODEL BY STUDY GROUP\n")

print(
  table(
    data_clean$group,
    data_clean$k897t_dominant,
    useNA = "ifany"
  )
)

cat("\nDATA PROCESSING NOTES\n")
cat("- Original direct identifiers excluded.\n")
cat("- Original SPSS filter excluded.\n")
cat("- Original row order preserved.\n")
cat("- No records removed.\n")
cat("- No missing values imputed.\n")
cat("- No outliers removed.\n")
cat("- No expression values transformed.\n")
cat("- No QTc values recalculated.\n")
cat("- Original SPSS file remains unchanged.\n")

cat("\nOUTPUT FILES\n")
cat(processed_file, "\n")
cat(file.path(qc_dir, "data_dictionary.csv"), "\n")
cat(file.path(qc_dir, "preprocessing_summary.csv"), "\n")

cat("\nDATA PREPROCESSING: PASS\n")

# ============================================================
# End of script
# ============================================================
