
# ============================================================
# Script: isoform_balance_by_genotype.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

plot_genotype_expression(
  variable = "herg_isoform_balance_log2",

  y_label = expression(
    log[2] * "(hERG1b / hERG1a)"
  ),

  filename = "isoform_balance_by_genotype",

  reference = 0
)

