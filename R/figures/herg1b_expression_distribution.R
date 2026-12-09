
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: herg1b_expression_distribution.R
# Purpose: Visualize original and log2 hERG1b expression
# ============================================================

source("R/shared/expression_figure_functions.R")

plot_isoform_distribution(
  isoform = "herg1b",
  filename = "herg1b_expression_distribution"
)
