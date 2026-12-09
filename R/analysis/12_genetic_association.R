
# ============================================================
# Project: hERG-CAD-Repolarization
# Work package: WP3.4
# Script: 12_genetic_association.R
#
# Purpose:
# - K897T genotype association
# - Five inheritance models
# - Firth logistic regression
# - Conventional logistic regression
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(haven)
  library(logistf)
})

set.seed(897)
Sys.umask("0077")

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

input_file <- "data/processed/herg_cad_clean.rds"
raw_file <- "data/raw/HERGs_NADA_amine.sav"
hwe_file <- "results/qc/hardy_weinberg_summary.csv"

output_dir <- "results/statistics/genetics"

ALPHA <- 0.05

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(input_file),
  file.exists(raw_file),
  file.exists(hwe_file)
)

make_table <- function(...) {
  as_tibble(
    data.frame(
      ...,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
}

source_data <- as_tibble(
  readRDS(input_file)
)

required_variables <- c(
  "record_id",
  "group",
  "sex",
  "age_years",
  "k897t_genotype"
)

stopifnot(
  all(required_variables %in% names(source_data)),
  nrow(source_data) == 130L,
  anyDuplicated(source_data$record_id) == 0L
)

dat <- source_data

dat$group <- factor(
  dat$group,
  levels = c("Control", "CAD")
)

dat$sex <- factor(
  dat$sex,
  levels = c("Male", "Female")
)

dat$genotype <- factor(
  dat$k897t_genotype,
  levels = c("AA", "AC", "CC")
)

dat$cad_outcome <- as.integer(
  dat$group == "CAD"
)

# Age coefficient expressed per 10-year difference.

dat$age_10y <- (
  dat$age_years - mean(dat$age_years)
) / 10

stopifnot(
  !anyNA(dat$group),
  !anyNA(dat$sex),
  !anyNA(dat$genotype),
  all(is.finite(dat$age_10y)),

  sum(dat$cad_outcome == 1L) == 58L,
  sum(dat$cad_outcome == 0L) == 72L
)

observed_counts <- table(
  dat$group,
  dat$genotype
)

expected_counts <- matrix(
  c(
    48L, 16L, 8L,
    10L, 38L, 10L
  ),
  nrow = 2L,
  byrow = TRUE
)

stopifnot(
  all(observed_counts == expected_counts)
)

cat("\nDATA VALIDATION: PASS\n")
print(observed_counts)

# ------------------------------------------------------------
# 2. Source genotype and group verification
# ------------------------------------------------------------

raw <- read_sav(
  raw_file,
  user_na = FALSE
)

stopifnot(
  nrow(raw) == nrow(dat),

  all(
    c(
      "pat_cont",
      "K897T"
    ) %in% names(raw)
  ),

  !anyNA(raw$K897T)
)

raw_genotype_codes <- as.integer(
  raw$K897T
)

stopifnot(
  all(raw_genotype_codes %in% 1:3)
)

raw_genotypes <- c(
  "AA", "AC", "CC"
)[raw_genotype_codes]

raw_groups <- c(
  "CAD", "Control"
)[as.integer(raw$pat_cont)]

stopifnot(
  identical(
    raw_genotypes,
    as.character(dat$genotype)
  ),

  identical(
    raw_groups,
    as.character(dat$group)
  )
)

rm(raw, raw_genotypes, raw_groups)
rm(raw_genotype_codes)

cat("\nSOURCE VERIFICATION: PASS\n")

# ------------------------------------------------------------
# 3. Hardy-Weinberg equilibrium context
# ------------------------------------------------------------

hwe_context <- as_tibble(
  read.csv(
    hwe_file,
    stringsAsFactors = FALSE
  )
) |>
  select(
    scope,
    n_genotyped,
    hwe_exact_p,
    hwe_mid_p,
    heterozygosity_direction
  ) |>
  mutate(
    interpretation = if_else(
      hwe_exact_p < ALPHA,
      "Evidence of HWE deviation",
      "No significant HWE deviation detected"
    )
  )

stopifnot(
  nrow(hwe_context) == 2L,
  all(hwe_context$hwe_exact_p < ALPHA)
)

cat("\nHWE CONTEXT: PASS\n")
print(hwe_context, n = Inf, width = Inf)

# ------------------------------------------------------------
# 4. Descriptive genotype and allele frequencies
# ------------------------------------------------------------

genotype_frequencies <- bind_rows(
  lapply(
    c("CAD", "Control"),
    function(group_name) {

      genotype_values <- dat$genotype[
        dat$group == group_name
      ]

      counts <- as.integer(
        table(genotype_values)
      )

      total <- length(genotype_values)

      make_table(
        group = group_name,
        genotype = c("AA", "AC", "CC"),
        count = counts,
        n_genotyped = total,
        frequency = counts / total,
        percentage = 100 * counts / total
      )
    }
  )
)

allele_frequencies <- bind_rows(
  lapply(
    c("CAD", "Control"),
    function(group_name) {

      g <- dat$genotype[
        dat$group == group_name
      ]

      count_a <- 2 * sum(g == "AA") +
        sum(g == "AC")

      count_c <- 2 * sum(g == "CC") +
        sum(g == "AC")

      total <- 2L * length(g)

      make_table(
        group = group_name,
        allele = c("A", "C"),
        allele_count = c(count_a, count_c),
        total_alleles = total,
        frequency = c(count_a, count_c) / total,
        percentage = 100 *
          c(count_a, count_c) / total,
        analysis_role = "Descriptive only"
      )
    }
  )
)

cat("\nGENOTYPE AND ALLELE FREQUENCIES: PASS\n")

# ------------------------------------------------------------
# 5. Overall genotype distribution
# ------------------------------------------------------------

overall_test <- fisher.test(
  observed_counts,
  workspace = 2e7
)

pearson_test <- suppressWarnings(
  chisq.test(
    observed_counts,
    correct = FALSE
  )
)

cramers_v <- sqrt(
  as.numeric(pearson_test$statistic) /
    (
      sum(observed_counts) *
      min(
        nrow(observed_counts) - 1,
        ncol(observed_counts) - 1
      )
    )
)

overall_genotype_test <- make_table(
  test = "Fisher-Freeman-Halton exact test",
  n = sum(observed_counts),
  n_cad = 58L,
  n_control = 72L,
  p_value = overall_test$p.value,
  cramers_v = cramers_v,
  analysis_role = "Exploratory omnibus comparison"
)

cat("\nOVERALL GENOTYPE TEST: PASS\n")

# ------------------------------------------------------------
# 6. Inheritance model specifications
# ------------------------------------------------------------

model_spec <- list(

  Codominant = list(
    variables = c("gAC", "gCC"),
    contrasts = c(
      "gAC" = "AC vs AA",
      "gCC" = "CC vs AA"
    )
  ),

  Dominant = list(
    variables = "gDominant",
    contrasts = c(
      "gDominant" = "AC + CC vs AA"
    )
  ),

  Recessive = list(
    variables = "gRecessive",
    contrasts = c(
      "gRecessive" = "CC vs AA + AC"
    )
  ),

  Additive = list(
    variables = "gAdditive",
    contrasts = c(
      "gAdditive" = "Per additional C allele"
    )
  ),

  Overdominant = list(
    variables = "gOverdominant",
    contrasts = c(
      "gOverdominant" = "AC vs AA + CC"
    )
  )
)

dat$gAC <- as.integer(
  dat$genotype == "AC"
)

dat$gCC <- as.integer(
  dat$genotype == "CC"
)

dat$gDominant <- as.integer(
  dat$genotype != "AA"
)

dat$gRecessive <- as.integer(
  dat$genotype == "CC"
)

dat$gAdditive <- as.integer(
  dat$genotype
) - 1L

dat$gOverdominant <- as.integer(
  dat$genotype == "AC"
)

stopifnot(
  identical(
    dat$gAdditive,
    dat$gAC + 2L * dat$gCC
  ),

  all(
    dat$gDominant ==
      dat$gAC + dat$gCC
  )
)

build_formula <- function(
  inheritance_model,
  adjustment
) {

  terms <- model_spec[[
    inheritance_model
  ]]$variables

  if (adjustment == "M1") {

    terms <- c(
      terms,
      "age_10y",
      "sex"
    )
  }

  reformulate(
    termlabels = terms,
    response = "cad_outcome"
  )
}

cat("\nGENETIC MODEL CODING: PASS\n")

# ------------------------------------------------------------
# 7. Firth logistic regression
# ------------------------------------------------------------

fit_firth <- function(
  dataset,
  inheritance_model,
  adjustment,
  analysis_name = "All records"
) {

  specification <- model_spec[[
    inheritance_model
  ]]

  f <- build_formula(
    inheritance_model,
    adjustment
  )

  d <- as.data.frame(dataset)

  X <- model.matrix(f, data = d)

  stopifnot(
    qr(X)$rank == ncol(X),
    !anyNA(X)
  )

  captured_warnings <- character()

  fit <- withCallingHandlers(

    logistf::logistf(
      formula = f,
      data = d,
      firth = TRUE,
      pl = TRUE,
      alpha = ALPHA,

      control = logistf.control(
        maxit = 1000
      ),

      plcontrol = logistpl.control(
        maxit = 1000
      )
    ),

    warning = function(w) {

      captured_warnings <<- c(
        captured_warnings,
        conditionMessage(w)
      )

      invokeRestart("muffleWarning")
    }
  )

  if (length(captured_warnings) > 0L) {

    stop(
      paste(
        inheritance_model,
        adjustment,
        analysis_name,
        paste(
          unique(captured_warnings),
          collapse = "; "
        ),
        sep = " | "
      )
    )
  }

  term_names <- names(coef(fit))

  term_index <- match(
    specification$variables,
    term_names
  )

  stopifnot(
    !anyNA(term_index)
  )

  beta <- unname(
    coef(fit)[term_index]
  )

  se <- sqrt(
    diag(fit$var)
  )[term_index]

  lower <- unname(
    fit$ci.lower[term_index]
  )

  upper <- unname(
    fit$ci.upper[term_index]
  )

  p_values <- unname(
    fit$prob[term_index]
  )

  stopifnot(
    all(is.finite(beta)),
    all(is.finite(se)),
    all(se > 0),
    all(is.finite(lower)),
    all(is.finite(upper)),
    all(lower <= beta),
    all(upper >= beta),
    all(is.finite(p_values)),
    all(p_values >= 0 & p_values <= 1)
  )

  # Joint penalized likelihood ratio test
  # for the genetic term(s) only.

  joint_test <- logistf::logistftest(
    object = fit,
    test = term_index,
    values = rep(
      0,
      length(term_index)
    ),
    firth = TRUE
  )

  global_p <- as.numeric(
    joint_test$prob
  )

  stopifnot(
    length(global_p) == 1L,
    is.finite(global_p),
    global_p >= 0,
    global_p <= 1
  )

  genetic_df <- length(term_index)

  plr_statistic <- max(
    0,
    2 * (
      joint_test$loglik[["full"]] -
        joint_test$loglik[["null"]]
    )
  )

  coefficient_results <- make_table(

    inheritance_model = inheritance_model,
    adjustment = adjustment,
    analysis = analysis_name,

    estimator = "Firth",

    n = nrow(d),

    n_cad = sum(
      d$cad_outcome == 1L
    ),

    n_control = sum(
      d$cad_outcome == 0L
    ),

    term = specification$variables,

    contrast = unname(
      specification$contrasts
    ),

    log_or = beta,

    standard_error = unname(se),

    log_ci_lower = lower,
    log_ci_upper = upper,

    odds_ratio = exp(beta),

    ci_lower = exp(lower),
    ci_upper = exp(upper),

    p_value = p_values,

    ci_method = "Penalized profile likelihood"
  )

  omnibus_results <- make_table(

    inheritance_model = inheritance_model,

    adjustment = adjustment,
    analysis = analysis_name,

    estimator = "Firth",

    n = nrow(d),

    statistic = plr_statistic,

    df = genetic_df,

    p_value = global_p,

    test = "Penalized likelihood ratio test"
  )

  list(
    coefficients = coefficient_results,
    omnibus = omnibus_results
  )
}

# ------------------------------------------------------------
# 8. Conventional logistic regression
# ------------------------------------------------------------

fit_standard_logistic <- function(
  dataset,
  inheritance_model,
  adjustment
) {

  specification <- model_spec[[
    inheritance_model
  ]]

  f <- build_formula(
    inheritance_model,
    adjustment
  )

  fit <- glm(
    formula = f,
    data = dataset,
    family = binomial(link = "logit"),
    na.action = na.fail
  )

  stopifnot(
    isTRUE(fit$converged),
    !isTRUE(fit$boundary),
    fit$rank == length(coef(fit)),
    all(is.finite(coef(fit)))
  )

  model_n <- nobs(fit)

  stopifnot(
    model_n == nrow(dataset)
  )

  covariance <- vcov(fit)
  critical <- qnorm(1 - ALPHA / 2)
  estimator_name <- "Logistic MLE"
  analysis_name <- "All records"
  ci_name <- "Wald normal interval"

  terms <- specification$variables

  beta <- unname(
    coef(fit)[terms]
  )

  se <- sqrt(
    diag(covariance)[terms]
  )

  stopifnot(
    all(is.finite(beta)),
    all(is.finite(se)),
    all(se > 0)
  )

  statistic <- beta / se

  p_values <- 2 * pnorm(abs(statistic), lower.tail = FALSE)

  lower <- beta - critical * se
  upper <- beta + critical * se

  make_table(

    inheritance_model = inheritance_model,

    adjustment = adjustment,

    analysis = analysis_name,

    estimator = estimator_name,

    n = model_n,

    n_cad = sum(
      dataset$cad_outcome == 1L
    ),

    n_control = sum(
      dataset$cad_outcome == 0L
    ),

    term = terms,

    contrast = unname(
      specification$contrasts
    ),

    log_or = beta,

    standard_error = unname(se),

    log_ci_lower = lower,
    log_ci_upper = upper,

    odds_ratio = exp(beta),

    ci_lower = exp(lower),
    ci_upper = exp(upper),

    p_value = unname(p_values),

    ci_method = ci_name
  )
}

# ------------------------------------------------------------
# 9. Fit all inheritance models
# ------------------------------------------------------------

firth_list <- list()
omnibus_list <- list()
standard_list <- list()

for (inheritance_model in names(model_spec)) {

  for (adjustment in c("M0", "M1")) {

    model_id <- paste(
      inheritance_model,
      adjustment,
      sep = "_"
    )

    firth_result <- fit_firth(
      dataset = dat,
      inheritance_model = inheritance_model,
      adjustment = adjustment
    )

    firth_list[[model_id]] <-
      firth_result$coefficients

    omnibus_list[[model_id]] <-
      firth_result$omnibus

    standard_list[[model_id]] <-
      fit_standard_logistic(
        dataset = dat,
        inheritance_model = inheritance_model,
        adjustment = adjustment
      )

    cat(
      model_id,
      ": FIRTH AND MLE PASS\n"
    )
  }

}

firth_results <- bind_rows(
  firth_list
)

omnibus_results <- bind_rows(
  omnibus_list
)

standard_results <- bind_rows(
  standard_list
)

# ------------------------------------------------------------
# 10. Multiple testing correction
# ------------------------------------------------------------

# Five model-level tests per adjustment family.
# Codominant model contributes one two-df omnibus test.
# Single coefficient contrasts receive a separate BH adjustment.
# These are exploratory reanalysis hypotheses.

omnibus_results <- omnibus_results |>
  group_by(adjustment) |>
  mutate(
    p_fdr = p.adjust(
      p_value,
      method = "BH"
    )
  ) |>
  ungroup()

firth_results <- firth_results |>
  group_by(adjustment) |>
  mutate(
    contrast_p_fdr = p.adjust(
      p_value,
      method = "BH"
    )
  ) |>
  ungroup() |>
  left_join(

    omnibus_results |>
      select(
        inheritance_model,
        adjustment,
        model_p = p_value,
        model_p_fdr = p_fdr
      ),

    by = c(
      "inheritance_model",
      "adjustment"
    )
  ) |>
  mutate(
    analysis_role = if_else(
      adjustment == "M1",
      "Primary exploratory genetic model",
      "Supportive unadjusted model"
    )
  )

# 12. Sensitivity comparison
# ------------------------------------------------------------

primary_reference <- firth_results |>
  filter(adjustment == "M1") |>
  select(
    inheritance_model,
    adjustment,
    analysis,
    estimator,
    n,
    n_cad,
    n_control,
    term,
    contrast,
    log_or,
    standard_error,
    log_ci_lower,
    log_ci_upper,
    odds_ratio,
    ci_lower,
    ci_upper,
    p_value,
    ci_method
  )

standard_reference <- standard_results |>
  filter(adjustment == "M1")

sensitivity_results <- bind_rows(

  primary_reference,
  standard_reference

) |>
  mutate(

    analysis_role = case_when(

      estimator == "Firth" &
        analysis == "All records" ~
        "Primary reference",

      TRUE ~
        "Exploratory sensitivity"
    )
  )

# ------------------------------------------------------------
# 13. Genetic model descriptive diagnostics
# ------------------------------------------------------------

model_diagnostics <- bind_rows(

  lapply(
    names(model_spec),
    function(inheritance_model) {

      bind_rows(

        lapply(
          c("M0", "M1"),
          function(adjustment) {

            f <- build_formula(
              inheritance_model,
              adjustment
            )

            fit <- glm(
              formula = f,
              data = dat,
              family = binomial(),
              na.action = na.fail
            )

            N <- nobs(fit)

            P <- length(coef(fit))

            fitted_prob <- fitted(fit)

            cook <- cooks.distance(fit)

            leverage <- hatvalues(fit)

            make_table(

              inheritance_model =
                inheritance_model,

              adjustment = adjustment,

              n = N,

              n_parameters = P,

              converged = fit$converged,

              residual_deviance =
                deviance(fit),

              null_deviance =
                fit$null.deviance,

              AIC = AIC(fit),

              mcfadden_r_squared =
                1 - deviance(fit) /
                fit$null.deviance,

              minimum_fitted_probability =
                min(fitted_prob),

              maximum_fitted_probability =
                max(fitted_prob),

              maximum_cooks_distance =
                max(cook),

              n_cooks_flagged =
                sum(cook > 4 / N),

              maximum_leverage =
                max(leverage),

              n_high_leverage =
                sum(leverage > 2 * P / N),

              diagnostic_model =
                "Conventional logistic regression"
            )
          }
        )
      )
    }
  )
)

# ------------------------------------------------------------
# 14. Verify crude odds ratios against genotype counts
# ------------------------------------------------------------

# Conventional MLE odds ratios must reproduce
# the corresponding crude 2 x 2 table odds ratios.

crude_reference <- make_table(

  inheritance_model = c(
    "Codominant",
    "Codominant",
    "Dominant",
    "Recessive",
    "Overdominant"
  ),

  term = c(
    "gAC",
    "gCC",
    "gDominant",
    "gRecessive",
    "gOverdominant"
  ),

  expected_or = c(

    (38 * 48) / (10 * 16),

    (10 * 48) / (10 * 8),

    (48 * 48) / (10 * 24),

    (10 * 64) / (48 * 8),

    (38 * 56) / (20 * 16)
  )
)

crude_validation <- standard_results |>
  filter(adjustment == "M0") |>
  inner_join(
    crude_reference,
    by = c(
      "inheritance_model",
      "term"
    )
  ) |>
  transmute(
    inheritance_model,
    term,
    observed_or = odds_ratio,
    expected_or,
    numerical_difference =
      odds_ratio - expected_or
  )

stopifnot(
  nrow(crude_validation) == 5L,

  all(
    abs(
      crude_validation$numerical_difference
    ) < 1e-5
  )
)

cat("\nCRUDE ODDS RATIO VALIDATION: PASS\n")

# ------------------------------------------------------------
# 15. Manuscript summary
# ------------------------------------------------------------

manuscript_summary <- firth_results |>
  select(

    inheritance_model,
    contrast,
    adjustment,

    n_cad,
    n_control,

    odds_ratio,
    ci_lower,
    ci_upper,

    p_value,
    contrast_p_fdr,

    model_p,
    model_p_fdr,

    analysis_role
  ) |>
  mutate(
    interpretation = paste(
      "Exploratory association;",
      "control HWE deviation retained"
    )
  )

primary_summary <- manuscript_summary |>
  filter(adjustment == "M1")

# ------------------------------------------------------------
# 16. Final validation
# ------------------------------------------------------------

stopifnot(

  nrow(genotype_frequencies) == 6L,

  nrow(allele_frequencies) == 4L,

  nrow(overall_genotype_test) == 1L,

  nrow(firth_results) == 12L,

  nrow(omnibus_results) == 10L,

  nrow(standard_results) == 12L,

  nrow(sensitivity_results) == 12L,
  all(sensitivity_results$n == 130L),

  nrow(model_diagnostics) == 10L,

  nrow(primary_summary) == 6L,

  all(firth_results$n == 130L),

  all(firth_results$odds_ratio > 0),

  all(is.finite(firth_results$odds_ratio)),

  all(firth_results$ci_lower > 0),

  all(is.finite(firth_results$ci_upper)),

  all(
    firth_results$ci_lower <=
      firth_results$odds_ratio
  ),

  all(
    firth_results$ci_upper >=
      firth_results$odds_ratio
  ),

  all(
    omnibus_results$p_fdr >= 0 &
      omnibus_results$p_fdr <= 1
  ),

  identical(
    as_tibble(readRDS(input_file)),
    source_data
  )
)

cat("\nNUMERICAL VALIDATION: PASS\n")

# ------------------------------------------------------------
# 17. Export aggregate results
# ------------------------------------------------------------

output_tables <- list(

  genetic_association_hwe_context =
    hwe_context,

  genetic_association_genotype_frequency =
    genotype_frequencies,

  genetic_association_allele_frequency =
    allele_frequencies,

  genetic_association_overall_test =
    overall_genotype_test,

  genetic_association_firth =
    firth_results,

  genetic_association_omnibus =
    omnibus_results,

  genetic_association_logistic =
    standard_results,

  genetic_association_sensitivity =
    sensitivity_results,

  genetic_association_diagnostics =
    model_diagnostics,

  genetic_association_crude_validation =
    crude_validation,

  genetic_association_summary =
    manuscript_summary
)

output_paths <- character(
  length(output_tables)
)

names(output_paths) <- names(output_tables)

for (table_name in names(output_tables)) {

  output_path <- file.path(
    output_dir,
    paste0(table_name, ".csv")
  )

  write.csv(
    output_tables[[table_name]],
    output_path,
    row.names = FALSE,
    na = ""
  )

  Sys.chmod(
    output_path,
    mode = "0600"
  )

  output_paths[table_name] <-
    output_path
}

stopifnot(
  all(file.exists(output_paths)),
  all(file.info(output_paths)$size > 0)
)

cat("\nRESULT EXPORT: PASS\n")

# ------------------------------------------------------------
# 18. Console reporting
# ------------------------------------------------------------

cat("\n========================================\n")
cat("WP3.4: K897T GENETIC ASSOCIATION\n")
cat("========================================\n")

cat("\nOVERALL GENOTYPE DISTRIBUTION\n")
print(overall_genotype_test, n = Inf, width = Inf)

cat("\nFIRTH REGRESSION RESULTS\n")

print(
  firth_results |>
    select(
      inheritance_model,
      adjustment,
      contrast,
      odds_ratio,
      ci_lower,
      ci_upper,
      p_value,
      contrast_p_fdr,
      model_p_fdr
    ),
  n = Inf,
  width = Inf
)

cat("\nMODEL-LEVEL OMNIBUS TESTS\n")

print(
  omnibus_results,
  n = Inf,
  width = Inf
)

cat("\nADJUSTED PRIMARY SUMMARY\n")

print(
  primary_summary,
  n = Inf,
  width = Inf
)

cat("\nSENSITIVITY RESULTS\n")

print(
  sensitivity_results |>
    select(
      inheritance_model,
      contrast,
      estimator,
      analysis,
      n,
      odds_ratio,
      ci_lower,
      ci_upper,
      p_value
    ),
  n = Inf,
  width = Inf
)

cat("\nMODEL DIAGNOSTICS\n")

print(
  model_diagnostics,
  n = Inf,
  width = Inf
)

cat("\nANALYTICAL NOTES\n")

cat("- All 130 records retained in main analyses.\n")
cat("- Participant independence was investigator-reported.\n")
cat("- No original genotype values modified.\n")
cat("- CAD coded as 1; Control coded as 0.\n")
cat("- AA is the codominant reference genotype.\n")
cat("- Additive model estimates odds ratio per C allele.\n")
cat("- M0: unadjusted model.\n")
cat("- M1: adjusted for age and sex.\n")
cat("- Firth models use penalized profile likelihood CIs.\n")
cat("- BH correction applied across five model-level tests.\n")
cat("- Separate BH correction applied across six contrasts.\n")
cat("- Sensitivity p-values and CIs are nominal.\n")
cat("- Allele frequencies are descriptive only.\n")
cat("- HWE deviation in both groups remains a limitation.\n")
cat("- Firth regression does not correct genotype errors.\n")
cat("- No correction for population stratification was possible.\n")
cat("- Odds ratios do not establish causal susceptibility.\n")
cat("- Genetic associations with QTc are assessed separately.\n")
cat("- No patient identifiers were exported.\n")

cat("\nEXPORTED FILES\n")

cat(
  paste(
    output_paths,
    collapse = "\n"
  )
)

cat("\n")

cat("\nGENETIC ASSOCIATION ANALYSIS: PASS\n")

# ============================================================
# End of script
# ============================================================
