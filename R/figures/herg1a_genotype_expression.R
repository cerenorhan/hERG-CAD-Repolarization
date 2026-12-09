
# ============================================================
# Script: herg1a_genotype_expression.R
# ============================================================

source("R/shared/expression_diagnostic_functions.R")

plot_genotype_expression(
  variable = "herg1a_log2",

  y_label = expression(
    "hERG1a relative expression (" * log[2] * ")"
  ),

  filename = "herg1a_genotype_expression",

  reference = 0
)
