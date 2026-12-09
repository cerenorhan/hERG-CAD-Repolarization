
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 00_data_inventory.R
# Purpose: Inspect SPSS data structure and metadata
# ============================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tibble)
})

set.seed(897)

# ------------------------------------------------------------
# 1. Input and output configuration
# ------------------------------------------------------------

input_file <- "data/raw/HERGs_NADA_amine.sav"
output_dir <- "results/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop("Input SPSS file was not found: ", input_file)
}

# ------------------------------------------------------------
# 2. Import SPSS data
# ------------------------------------------------------------

raw_data <- haven::read_sav(
  input_file,
  user_na = TRUE,
  .name_repair = "check_unique"
)

# Convert user-defined missing values for auditing.
# Preserve the original imported dataset.

audit_data <- haven::zap_missing(raw_data)

# ------------------------------------------------------------
# 3. Metadata extraction functions
# ------------------------------------------------------------

get_label <- function(x) {
  label <- attr(x, "label", exact = TRUE)

  if (is.null(label)) {
    return(NA_character_)
  }

  as.character(label)
}

get_format <- function(x) {
  fmt <- attr(x, "format.spss", exact = TRUE)

  if (is.null(fmt)) {
    return(NA_character_)
  }

  as.character(fmt)
}

# ------------------------------------------------------------
# 4. Variable inventory
# ------------------------------------------------------------

inventory <- tibble(
  variable = names(raw_data),

  variable_label = vapply(
    raw_data,
    get_label,
    character(1)
  ),

  variable_class = vapply(
    raw_data,
    function(x) paste(class(x), collapse = "; "),
    character(1)
  ),

  storage_type = vapply(
    raw_data,
    typeof,
    character(1)
  ),

  spss_format = vapply(
    raw_data,
    get_format,
    character(1)
  ),

  n_total = nrow(raw_data),

  n_available = vapply(
    audit_data,
    function(x) sum(!is.na(x)),
    integer(1)
  ),

  n_missing = vapply(
    audit_data,
    function(x) sum(is.na(x)),
    integer(1)
  ),

  n_unique = vapply(
    audit_data,
    function(x) dplyr::n_distinct(
      x,
      na.rm = TRUE
    ),
    integer(1)
  )
) |>
  mutate(
    missing_percent = round(
      100 * n_missing / n_total,
      2
    )
  )

write.csv(
  inventory,
  file.path(output_dir, "data_inventory.csv"),
  row.names = FALSE,
  na = ""
)

# ------------------------------------------------------------
# 5. Potential identifier fields
# ------------------------------------------------------------

identifier_fields <- grep(
  "name|surname|patient.?id|number|protocol|identifier|address|phone",
  names(raw_data),
  ignore.case = TRUE,
  value = TRUE
)

# ------------------------------------------------------------
# 6. SPSS value-label definitions
# ------------------------------------------------------------

safe_variables <- setdiff(
  names(raw_data),
  identifier_fields
)

value_labels <- bind_rows(
  lapply(safe_variables, function(variable) {

    labels <- attr(
      raw_data[[variable]],
      "labels",
      exact = TRUE
    )

    if (is.null(labels)) {
      return(NULL)
    }

    tibble(
      variable = variable,
      code = as.character(unname(labels)),
      value_label = names(labels)
    )
  })
)

write.csv(
  value_labels,
  file.path(output_dir, "spss_value_labels.csv"),
  row.names = FALSE,
  na = ""
)

# ------------------------------------------------------------
# 7. Dataset-level summary
# ------------------------------------------------------------

dataset_summary <- tibble(
  metric = c(
    "Number of records",
    "Number of variables",
    "Variables with missing values",
    "Complete variables",
    "Potential identifier fields"
  ),
  value = c(
    nrow(raw_data),
    ncol(raw_data),
    sum(inventory$n_missing > 0),
    sum(inventory$n_missing == 0),
    length(identifier_fields)
  )
)

write.csv(
  dataset_summary,
  file.path(output_dir, "dataset_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: DATA INVENTORY\n")
cat("========================================\n")

print(dataset_summary, n = Inf)

cat("\nVARIABLE INVENTORY\n")

print(
  inventory |>
    select(
      variable,
      n_available,
      n_missing,
      missing_percent,
      n_unique
    ),
  n = Inf,
  width = Inf
)

cat("\nSPSS VALUE LABELS\n")

if (nrow(value_labels) > 0) {
  print(value_labels, n = Inf, width = Inf)
} else {
  cat("No SPSS value labels were detected.\n")
}

cat("\nPOTENTIAL IDENTIFIER FIELDS\n")

if (length(identifier_fields) > 0) {
  cat(
    paste(identifier_fields, collapse = ", "),
    "\n"
  )
} else {
  cat("No identifier fields detected by name-based screening.\n")
}

cat("\nOriginal SPSS file was not modified.\n")
cat("DATA INVENTORY: PASS\n")

# ============================================================
# End of script
# ============================================================
