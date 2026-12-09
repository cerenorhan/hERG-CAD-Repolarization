
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_agreement_summary.R
# Purpose: Compare QTc agreement across both study groups
# ============================================================

source("R/shared/qtc_agreement_plot_functions.R")

plot_qtc_agreement(
  selected_groups = c("CAD", "Control"),
  filename = "qtc_agreement_summary",
  width_mm = 150,
  height_mm = 100
)
