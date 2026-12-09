
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_agreement_cad.R
# Purpose: Visualize QTc agreement within the CAD group
# ============================================================

source("R/shared/qtc_agreement_plot_functions.R")

plot_qtc_agreement(
  selected_groups = "CAD",
  filename = "qtc_agreement_cad",
  width_mm = 110,
  height_mm = 85
)
