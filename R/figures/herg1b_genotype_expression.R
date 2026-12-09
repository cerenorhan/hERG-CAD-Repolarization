
# ============================================================
# Script: herg1b_genotype_expression.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

plot_genotype_expression(
  variable = "herg1b_log2",

  y_label = expression(
    "hERG1b relative expression (" * log[2] * ")"
  ),

  filename = "herg1b_genotype_expression",

  reference = 0
)
