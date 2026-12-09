
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 07a_expression_source_verification.R
# Purpose: Verify source expression values and repeated profiles
# ============================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tibble)
})

Sys.umask("0077")

raw <- read_sav(
  "data/raw/HERGs_NADA_amine.sav",
  user_na = FALSE
)

clean <- as_tibble(
  readRDS("data/processed/herg_cad_clean.rds")
)

stopifnot(
  nrow(raw) == nrow(clean),
  anyDuplicated(clean$record_id) == 0L
)

same_numeric <- function(x, y) {
  isTRUE(
    all.equal(
      as.numeric(x),
      as.numeric(y),
      tolerance = 0,
      check.attributes = FALSE
    )
  )
}

source_verification <- tibble(
  comparison = c(
    "Source hERG1a vs processed hERG1a",
    "Source hERG1b vs processed hERG1b",
    "Source hERG1a vs processed hERG1b",
    "Source hERG1b vs processed hERG1a",
    "Source study group vs processed group"
  ),

  identical_values = c(
    same_numeric(
      raw$herg1a,
      clean$herg1a_expression
    ),

    same_numeric(
      raw$herg1b,
      clean$herg1b_expression
    ),

    same_numeric(
      raw$herg1a,
      clean$herg1b_expression
    ),

    same_numeric(
      raw$herg1b,
      clean$herg1a_expression
    ),

    identical(
      c("CAD", "Control")[
        as.integer(raw$pat_cont)
      ],
      as.character(clean$group)
    )
  )
)

# ------------------------------------------------------------
# Repeated identifier combinations
# ------------------------------------------------------------

# Identifiers are used locally for QC only.
# No names or original identifiers are exported.

profile_data <- tibble(
  number = raw$number,
  name = trimws(as.character(raw$name)),
  group = as.character(clean$group),
  age = clean$age_years,
  sex = as.character(clean$sex),
  genotype = as.character(clean$k897t_genotype),
  herg1a = clean$herg1a_expression,
  herg1b = clean$herg1b_expression
)

identifier_pairs <- profile_data |>
  filter(
    !is.na(number),
    !is.na(name),
    nzchar(name)
  ) |>
  group_by(number, name) |>
  filter(n() == 2L) |>
  summarise(
    same_group = n_distinct(group) == 1L,
    same_age = n_distinct(age) == 1L,
    same_sex = n_distinct(sex) == 1L,
    same_genotype = n_distinct(genotype) == 1L,
    same_herg1a = n_distinct(herg1a) == 1L,
    same_herg1b = n_distinct(herg1b) == 1L,
    same_expression_pair =
      same_herg1a & same_herg1b,
    .groups = "drop"
  )

pair_summary <- tibble(
  metric = c(
    "Repeated identifier pairs",
    "Pairs with identical study group",
    "Pairs with identical age",
    "Pairs with identical sex",
    "Pairs with identical genotype",
    "Pairs with identical hERG1a",
    "Pairs with identical hERG1b",
    "Pairs with both expression values identical",
    "Pairs with identical group, age, sex, genotype and expression"
  ),

  value = c(
    nrow(identifier_pairs),

    sum(identifier_pairs$same_group),

    sum(identifier_pairs$same_age),

    sum(identifier_pairs$same_sex),

    sum(identifier_pairs$same_genotype),

    sum(identifier_pairs$same_herg1a),

    sum(identifier_pairs$same_herg1b),

    sum(identifier_pairs$same_expression_pair),

    sum(
      identifier_pairs$same_group &
      identifier_pairs$same_age &
      identifier_pairs$same_sex &
      identifier_pairs$same_genotype &
      identifier_pairs$same_expression_pair
    )
  )
)

write.csv(
  source_verification,
  "results/qc/expression_source_verification.csv",
  row.names = FALSE
)

write.csv(
  pair_summary,
  "results/qc/expression_identifier_pair_summary.csv",
  row.names = FALSE
)

cat("\nSOURCE EXPRESSION VERIFICATION\n")
print(source_verification, n = Inf, width = Inf)

cat("\nIDENTIFIER PAIR SUMMARY\n")
print(pair_summary, n = Inf, width = Inf)

stopifnot(
  source_verification$identical_values[1],
  source_verification$identical_values[2],
  !source_verification$identical_values[3],
  !source_verification$identical_values[4],
  source_verification$identical_values[5]
)

cat("\nNo records were removed or modified.\n")
cat("Participant independence requires external verification.\n")
cat("\nEXPRESSION SOURCE VERIFICATION: PASS\n")
