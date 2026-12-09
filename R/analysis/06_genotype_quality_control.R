
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: 06_genotype_quality_control.R
# Purpose: KCNH2 rs1805123 genotype quality control,
#          allele frequencies, Hardy-Weinberg equilibrium
#          and genetic model encoding
# ============================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(HardyWeinberg)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Input and output configuration
# ------------------------------------------------------------

raw_file <- "data/raw/HERGs_NADA_amine.sav"
input_file <- "data/processed/herg_cad_clean.rds"
output_dir <- "results/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(raw_file),
  file.exists(input_file)
)

raw_data <- haven::read_sav(
  raw_file,
  user_na = FALSE
)

data <- as_tibble(readRDS(input_file))

required_variables <- c(
  "record_id",
  "group",
  "sex",
  "k897t_genotype"
)

stopifnot(
  all(required_variables %in% names(data)),
  nrow(raw_data) == nrow(data),
  anyDuplicated(data$record_id) == 0L,
  !anyNA(data$group),
  all(data$group %in% c("CAD", "Control"))
)

# ------------------------------------------------------------
# 2. Variant annotation
# ------------------------------------------------------------

variant_metadata <- tibble(
  gene = "KCNH2",
  dbsnp_id = "rs1805123",
  transcript = "NM_000238.4",
  hgvs_c = "c.2690A>C",
  hgvs_p = "p.Lys897Thr",
  variant_type = "Missense",
  allele_orientation = "Coding strand",
  reference_allele = "A",
  alternative_allele = "C",
  effect_allele = "C",
  reference_amino_acid = "Lysine",
  alternative_amino_acid = "Threonine"
)

genotype_levels <- c("AA", "AC", "CC")

# ------------------------------------------------------------
# 3. Verify original SPSS coding
# ------------------------------------------------------------

source_genotype_code <- as.numeric(
  haven::zap_labels(raw_data$K897T)
)

source_group_code <- as.numeric(
  haven::zap_labels(raw_data$pat_cont)
)

source_carrier_code <- as.numeric(
  haven::zap_labels(raw_data$K897T_healthy_mut)
)

stopifnot(
  all(
    is.na(source_genotype_code) |
      source_genotype_code %in% c(1, 2, 3)
  ),

  all(source_group_code %in% c(1, 2)),

  all(
    is.na(source_carrier_code) |
      source_carrier_code %in% c(1, 2)
  )
)

source_genotype <- c("AA", "AC", "CC")[
  as.integer(source_genotype_code)
]

source_group <- c("CAD", "Control")[
  as.integer(source_group_code)
]

expected_carrier_code <- case_when(
  source_genotype == "AA" ~ 1,
  source_genotype %in% c("AC", "CC") ~ 2,
  TRUE ~ NA_real_
)

stopifnot(
  identical(
    source_genotype,
    as.character(data$k897t_genotype)
  ),

  identical(
    source_group,
    as.character(data$group)
  ),

  identical(
    as.character(data$record_id),
    sprintf("HERG_%04d", seq_len(nrow(data)))
  )
)

carrier_comparable <- (
  !is.na(source_carrier_code) &
  !is.na(expected_carrier_code)
)

carrier_discordant <- (
  carrier_comparable &
  source_carrier_code != expected_carrier_code
)

coding_summary <- tibble(
  metric = c(
    "Original records",
    "Processed records",
    "Source genotype records available",
    "Source carrier records comparable",
    "Source carrier coding discrepancies",
    "Source genotype alignment",
    "Source study group alignment"
  ),

  value = as.character(c(
    nrow(raw_data),
    nrow(data),
    sum(!is.na(source_genotype)),
    sum(carrier_comparable),
    sum(carrier_discordant, na.rm = TRUE),
    "PASS",
    "PASS"
  ))
)

# ------------------------------------------------------------
# 4. Prepare genotype dataset
# ------------------------------------------------------------

genotype_data <- data |>
  transmute(
    record_id,

    group = factor(
      group,
      levels = c("CAD", "Control")
    ),

    sex,

    genotype = factor(
      k897t_genotype,
      levels = genotype_levels
    )
  )

stopifnot(
  identical(
    is.na(genotype_data$genotype),
    is.na(data$k897t_genotype)
  )
)

analysis_scopes <- list(

  Overall = genotype_data,

  CAD = genotype_data |>
    filter(group == "CAD"),

  Control = genotype_data |>
    filter(group == "Control")
)

safe_frequency <- function(numerator, denominator) {

  result <- numerator / denominator

  result[!is.finite(result)] <- NA_real_

  result
}

# ------------------------------------------------------------
# 5. Genotype frequency analysis
# ------------------------------------------------------------

genotype_frequency <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      x <- analysis_scopes[[scope_name]]

      genotype_counts <- as.integer(
        table(
          factor(
            x$genotype,
            levels = genotype_levels
          )
        )
      )

      n_genotyped <- sum(genotype_counts)

      tibble(
        scope = scope_name,
        genotype = genotype_levels,

        n_total = nrow(x),

        n_genotyped = n_genotyped,

        n_missing = nrow(x) - n_genotyped,

        count = genotype_counts,

        frequency = safe_frequency(
          genotype_counts,
          n_genotyped
        ),

        percentage = 100 * frequency
      )
    }
  )
)

# ------------------------------------------------------------
# 6. Allele frequency analysis
# ------------------------------------------------------------

allele_frequency <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      x <- genotype_frequency |>
        filter(scope == scope_name)

      counts <- setNames(
        x$count,
        x$genotype
      )

      n_A <- 2 * counts[["AA"]] +
        counts[["AC"]]

      n_C <- 2 * counts[["CC"]] +
        counts[["AC"]]

      n_alleles <- n_A + n_C

      tibble(
        scope = scope_name,

        allele = c("A", "C"),

        allele_count = c(n_A, n_C),

        total_alleles = n_alleles,

        frequency = safe_frequency(
          allele_count,
          total_alleles
        ),

        percentage = 100 * frequency
      )
    }
  )
)

# ------------------------------------------------------------
# 7. Genotype completeness and heterozygosity
# ------------------------------------------------------------

heterozygosity_summary <- bind_rows(

  lapply(
    names(analysis_scopes),
    function(scope_name) {

      x <- genotype_frequency |>
        filter(scope == scope_name)

      a <- allele_frequency |>
        filter(scope == scope_name)

      counts <- setNames(
        x$count,
        x$genotype
      )

      frequencies <- setNames(
        a$frequency,
        a$allele
      )

      n_genotyped <- sum(counts)

      p_A <- frequencies[["A"]]
      p_C <- frequencies[["C"]]

      h_observed <- safe_frequency(
        counts[["AC"]],
        n_genotyped
      )

      h_expected <- 2 * p_A * p_C

      f_deviation <- if (
        is.finite(h_expected) &&
        h_expected > 0
      ) {

        1 - h_observed / h_expected

      } else {

        NA_real_
      }

      minor_allele <- if (
        !is.finite(p_A) ||
        !is.finite(p_C)
      ) {

        NA_character_

      } else if (
        abs(p_A - p_C) < 1e-12
      ) {

        "Tie"

      } else if (
        p_A < p_C
      ) {

        "A"

      } else {

        "C"
      }

      tibble(
        scope = scope_name,

        n_total = nrow(
          analysis_scopes[[scope_name]]
        ),

        n_genotyped = n_genotyped,

        n_missing =
          n_total - n_genotyped,

        genotype_completeness_percent =
          100 * safe_frequency(
            n_genotyped,
            n_total
          ),

        a_allele_frequency = p_A,

        c_allele_frequency = p_C,

        minor_allele = minor_allele,

        minor_allele_frequency =
          min(p_A, p_C),

        observed_heterozygosity =
          h_observed,

        expected_heterozygosity =
          h_expected,

        observed_homozygosity =
          1 - h_observed,

        expected_homozygosity =
          1 - h_expected,

        heterozygosity_difference =
          h_observed - h_expected,

        heterozygosity_deviation_F =
          f_deviation
      )
    }
  )
)

# ------------------------------------------------------------
# 8. Observed versus expected genotype counts
# ------------------------------------------------------------

# HWE expected genotype frequencies:
# AA = p^2
# AC = 2pq
# CC = q^2
#
# Pooled case-control HWE assessment is intentionally omitted.

hwe_scopes <- c("CAD", "Control")

hwe_expected_counts <- bind_rows(

  lapply(
    hwe_scopes,
    function(scope_name) {

      x <- genotype_frequency |>
        filter(scope == scope_name)

      a <- allele_frequency |>
        filter(scope == scope_name)

      p_A <- a$frequency[a$allele == "A"]
      p_C <- a$frequency[a$allele == "C"]

      n_genotyped <- sum(x$count)

      expected_frequencies <- c(
        p_A^2,
        2 * p_A * p_C,
        p_C^2
      )

      expected_counts <-
        n_genotyped * expected_frequencies

      tibble(
        scope = scope_name,

        genotype = genotype_levels,

        n_genotyped = n_genotyped,

        observed_count = x$count[
          match(
            genotype_levels,
            x$genotype
          )
        ],

        expected_count = expected_counts,

        observed_frequency =
          observed_count / n_genotyped,

        expected_frequency =
          expected_frequencies,

        observed_percent =
          100 * observed_frequency,

        expected_percent =
          100 * expected_frequency,

        count_difference =
          observed_count - expected_count,

        percentage_point_difference =
          observed_percent - expected_percent
      )
    }
  )
)

# ------------------------------------------------------------
# 9. Hardy-Weinberg exact tests
# ------------------------------------------------------------

# Primary HWE test: two-sided exact probability test.
# Sensitivity analysis: mid-p exact test.
#
# Control-group HWE is the primary QC assessment.
# CAD-group HWE is an exploratory assessment.
#
# All inferential results remain provisional until
# participant independence is verified.

hwe_results <- bind_rows(

  lapply(
    hwe_scopes,
    function(scope_name) {

      x <- hwe_expected_counts |>
        filter(scope == scope_name)

      observed_counts <- as.integer(
        x$observed_count[
          match(
            genotype_levels,
            x$genotype
          )
        ]
      )

      names(observed_counts) <- c(
        "AA", "AB", "BB"
      )

      n_genotyped <- sum(observed_counts)

      n_A <- 2 * observed_counts[["AA"]] +
        observed_counts[["AB"]]

      n_C <- 2 * observed_counts[["BB"]] +
        observed_counts[["AB"]]

      assessable <- (
        n_genotyped > 0 &&
        n_A > 0 &&
        n_C > 0
      )

      p_exact <- NA_real_
      p_mid <- NA_real_

      if (assessable) {

        exact_test <- HardyWeinberg::HWExact(
          X = observed_counts,
          alternative = "two.sided",
          pvaluetype = "selome",
          x.linked = FALSE,
          verbose = FALSE
        )

        midp_test <- HardyWeinberg::HWExact(
          X = observed_counts,
          alternative = "two.sided",
          pvaluetype = "midp",
          x.linked = FALSE,
          verbose = FALSE
        )

        p_exact <- as.numeric(
          exact_test$pval
        )

        p_mid <- as.numeric(
          midp_test$pval
        )

        stopifnot(
          length(p_exact) == 1L,
          length(p_mid) == 1L,
          is.finite(p_exact),
          is.finite(p_mid),
          p_exact >= 0,
          p_exact <= 1,
          p_mid >= 0,
          p_mid <= 1
        )
      }

      observed_AC <- x$observed_count[
        x$genotype == "AC"
      ]

      expected_AC <- x$expected_count[
        x$genotype == "AC"
      ]

      direction <- if (!assessable) {

        "Not assessable"

      } else if (
        abs(observed_AC - expected_AC) < 1e-12
      ) {

        "No heterozygosity difference"

      } else if (
        observed_AC > expected_AC
      ) {

        "Heterozygote excess"

      } else {

        "Heterozygote deficit"
      }

      tibble(
        scope = scope_name,

        assessment_role = if_else(
          scope_name == "Control",
          "Primary QC",
          "Exploratory"
        ),

        n_genotyped = n_genotyped,

        observed_AA =
          observed_counts[["AA"]],

        observed_AC =
          observed_counts[["AB"]],

        observed_CC =
          observed_counts[["BB"]],

        expected_AA =
          x$expected_count[x$genotype == "AA"],

        expected_AC = expected_AC,

        expected_CC =
          x$expected_count[x$genotype == "CC"],

        heterozygosity_direction = direction,

        hwe_exact_p = p_exact,

        hwe_mid_p = p_mid,

        nominal_alpha = 0.05,

        hwe_screening_result = case_when(
          !assessable ~ "Not assessable",
          p_exact < 0.05 ~
            "Evidence of HWE deviation",
          TRUE ~
            "No significant HWE deviation detected"
        ),

        inference_status = paste(
          "Provisional;",
          "participant independence unverified"
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 10. Genetic model encoding
# ------------------------------------------------------------

# The C allele is the designated effect allele.
# This designation does not imply a risk-increasing effect.

genetic_models <- genotype_data |>
  transmute(

    record_id,
    group,

    k897t_genotype = genotype,

    k897t_additive = case_when(
      genotype == "AA" ~ 0L,
      genotype == "AC" ~ 1L,
      genotype == "CC" ~ 2L,
      TRUE ~ NA_integer_
    ),

    k897t_dominant = case_when(
      genotype == "AA" ~ 0L,
      genotype %in% c("AC", "CC") ~ 1L,
      TRUE ~ NA_integer_
    ),

    k897t_recessive = case_when(
      genotype %in% c("AA", "AC") ~ 0L,
      genotype == "CC" ~ 1L,
      TRUE ~ NA_integer_
    ),

    k897t_overdominant = case_when(
      genotype %in% c("AA", "CC") ~ 0L,
      genotype == "AC" ~ 1L,
      TRUE ~ NA_integer_
    ),

    k897t_codominant = factor(
      genotype,
      levels = c("AA", "AC", "CC")
    ),

    k897t_C_allele_carrier = k897t_dominant
  )

stopifnot(
  identical(
    genetic_models$k897t_additive,
    as.integer(genotype_data$genotype) - 1L
  ),

  all(
    genetic_models$k897t_dominant ==
      as.integer(
        genetic_models$k897t_additive >= 1
      ),
    na.rm = TRUE
  ),

  all(
    genetic_models$k897t_recessive ==
      as.integer(
        genetic_models$k897t_additive == 2
      ),
    na.rm = TRUE
  ),

  all(
    genetic_models$k897t_overdominant ==
      as.integer(
        genetic_models$k897t_additive == 1
      ),
    na.rm = TRUE
  )
)

# ------------------------------------------------------------
# 11. Genetic model frequency summary
# ------------------------------------------------------------

model_variables <- c(
  "k897t_additive",
  "k897t_dominant",
  "k897t_recessive",
  "k897t_overdominant",
  "k897t_codominant"
)

model_frequency <- bind_rows(

  lapply(
    model_variables,
    function(variable) {

      model_data <- genetic_models |>
        transmute(
          group,
          model = variable,
          code = as.character(.data[[variable]])
        ) |>
        filter(!is.na(code))

      model_data |>
        count(
          group,
          model,
          code,
          name = "n_records"
        ) |>
        group_by(group, model) |>
        mutate(
          n_genotyped = sum(n_records),

          frequency =
            n_records / n_genotyped,

          percentage =
            100 * frequency
        ) |>
        ungroup()
    }
  )
)

# ------------------------------------------------------------
# 12. Genotype distribution by sex
# ------------------------------------------------------------

# Descriptive assessment only.
# No sex-stratified association tests are performed.

sex_distribution <- genotype_data |>
  filter(
    !is.na(genotype),
    !is.na(sex)
  ) |>
  mutate(
    sex = factor(
      sex,
      levels = c("Female", "Male")
    )
  ) |>
  count(
    group,
    sex,
    genotype,
    .drop = FALSE,
    name = "n_records"
  ) |>
  group_by(group, sex) |>
  mutate(
    n_genotyped = sum(n_records),

    percentage = if_else(
      n_genotyped > 0,
      100 * n_records / pmax(n_genotyped, 1),
      NA_real_
    )
  ) |>
  ungroup()

# ------------------------------------------------------------
# 13. Overall genotype QC summary
# ------------------------------------------------------------

qc_summary <- tibble(

  metric = c(
    "Total records assessed",
    "CAD records",
    "Control records",
    "Available genotype records",
    "Missing genotype records",
    "AA genotype records",
    "AC genotype records",
    "CC genotype records",
    "A allele count",
    "C allele count",
    "C allele carrier records",
    "Source carrier coding discrepancies",
    "Genetic models encoded",
    "Records excluded",
    "Original genotype values modified"
  ),

  value = c(
    nrow(genotype_data),

    sum(genotype_data$group == "CAD"),

    sum(genotype_data$group == "Control"),

    sum(!is.na(genotype_data$genotype)),

    sum(is.na(genotype_data$genotype)),

    sum(
      genotype_data$genotype == "AA",
      na.rm = TRUE
    ),

    sum(
      genotype_data$genotype == "AC",
      na.rm = TRUE
    ),

    sum(
      genotype_data$genotype == "CC",
      na.rm = TRUE
    ),

    allele_frequency$allele_count[
      allele_frequency$scope == "Overall" &
      allele_frequency$allele == "A"
    ],

    allele_frequency$allele_count[
      allele_frequency$scope == "Overall" &
      allele_frequency$allele == "C"
    ],

    sum(
      genetic_models$k897t_dominant == 1L,
      na.rm = TRUE
    ),

    sum(
      carrier_discordant,
      na.rm = TRUE
    ),

    length(model_variables),

    0L,

    0L
  )
)

# ------------------------------------------------------------
# 14. Validate all analytical outputs
# ------------------------------------------------------------

genotype_validation <- genotype_frequency |>
  group_by(scope) |>
  summarise(
    count_sum = sum(count),
    n_genotyped = first(n_genotyped),
    frequency_sum = sum(frequency),
    .groups = "drop"
  )

allele_validation <- allele_frequency |>
  group_by(scope) |>
  summarise(
    count_sum = sum(allele_count),
    total_alleles = first(total_alleles),
    frequency_sum = sum(frequency),
    .groups = "drop"
  )

hwe_validation <- hwe_expected_counts |>
  group_by(scope) |>
  summarise(
    expected_sum = sum(expected_count),
    observed_sum = sum(observed_count),
    .groups = "drop"
  )

stopifnot(

  all(
    genotype_validation$count_sum ==
      genotype_validation$n_genotyped
  ),

  all(
    abs(
      genotype_validation$frequency_sum - 1
    ) < 1e-10
  ),

  all(
    allele_validation$count_sum ==
      allele_validation$total_alleles
  ),

  all(
    abs(
      allele_validation$frequency_sum - 1
    ) < 1e-10
  ),

  all(
    abs(
      hwe_validation$expected_sum -
        hwe_validation$observed_sum
    ) < 1e-10
  ),

  nrow(hwe_results) == 2L,

  nrow(genetic_models) == nrow(data),

  anyDuplicated(genetic_models$record_id) == 0L,

  identical(
    genetic_models$record_id,
    data$record_id
  ),

  identical(
    as.character(genetic_models$k897t_genotype),
    as.character(data$k897t_genotype)
  ),

  identical(
    as_tibble(readRDS(input_file)),
    data
  )
)

# ------------------------------------------------------------
# 15. Export aggregate analytical results
# ------------------------------------------------------------

output_tables <- list(

  k897t_variant_metadata =
    variant_metadata,

  genotype_source_coding_summary =
    coding_summary,

  genotype_qc_summary =
    qc_summary,

  genotype_frequency =
    genotype_frequency,

  allele_frequency =
    allele_frequency,

  genotype_heterozygosity_summary =
    heterozygosity_summary,

  hwe_observed_expected =
    hwe_expected_counts,

  hardy_weinberg_summary =
    hwe_results,

  genetic_model_frequency =
    model_frequency,

  genotype_sex_distribution =
    sex_distribution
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
# 16. Export confidential genetic model dataset
# ------------------------------------------------------------

# This file contains record-level genotype information.
# It must not be uploaded to public repositories.
#
# The original processed dataset remains unchanged.

private_file <- file.path(
  output_dir,
  "genetic_models_PRIVATE.rds"
)

saveRDS(
  genetic_models,
  private_file,
  compress = "xz"
)

Sys.chmod(
  private_file,
  mode = "0600"
)

# ------------------------------------------------------------
# 17. Console reporting
# ------------------------------------------------------------

cat("\n")
cat("========================================\n")
cat("hERG-CAD: GENOTYPE QUALITY CONTROL\n")
cat("========================================\n")

cat(
  "\nHardyWeinberg package version:",
  as.character(packageVersion("HardyWeinberg")),
  "\n"
)

cat("\nVARIANT ANNOTATION\n")

print(
  variant_metadata,
  n = Inf,
  width = Inf
)

cat("\nSOURCE CODING VERIFICATION\n")

print(
  coding_summary,
  n = Inf,
  width = Inf
)

cat("\nOVERALL GENOTYPE QC SUMMARY\n")

print(
  qc_summary,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE FREQUENCIES\n")

print(
  genotype_frequency,
  n = Inf,
  width = Inf
)

cat("\nALLELE FREQUENCIES\n")

print(
  allele_frequency,
  n = Inf,
  width = Inf
)

cat("\nHETEROZYGOSITY SUMMARY\n")

print(
  heterozygosity_summary,
  n = Inf,
  width = Inf
)

cat("\nOBSERVED AND EXPECTED GENOTYPE COUNTS\n")

print(
  hwe_expected_counts,
  n = Inf,
  width = Inf
)

cat("\nHARDY-WEINBERG EQUILIBRIUM\n")

print(
  hwe_results,
  n = Inf,
  width = Inf
)

cat("\nGENETIC MODEL FREQUENCIES\n")

print(
  model_frequency,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE DISTRIBUTION BY SEX\n")

print(
  sex_distribution,
  n = Inf,
  width = Inf
)

cat("\nDATA PROCESSING NOTES\n")

cat("- Original genotype values preserved.\n")
cat("- Original SPSS genotype coding verified.\n")
cat("- Genotype completeness is a dataset-level metric.\n")
cat("- Laboratory assay call rate was not independently assessed.\n")
cat("- Allele frequencies use coding-strand notation.\n")
cat("- C is the effect allele, not an established risk allele.\n")
cat("- Standard exact and mid-p HWE tests were performed.\n")
cat("- Control-group HWE is the primary QC assessment.\n")
cat("- CAD-group HWE is exploratory.\n")
cat("- No pooled case-control HWE test was performed.\n")
cat("- HWE deviation is a screening finding, not proof of genotyping error.\n")
cat("- No genotype association models were fitted.\n")
cat("- No records were excluded.\n")
cat("- No missing genotypes were imputed.\n")
cat("- Participant independence remains unverified.\n")
cat("- Record-level genetic model data are confidential.\n")

cat("\nGENOTYPE QUALITY CONTROL: PASS\n")

# ============================================================
# End of script
# ============================================================
