
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qtc_distribution.R
# Purpose: Visualize recorded QTc distribution
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_ecg_distribution(
  variable = "qtc_recorded_ms",
  y_label = "Recorded QTc (ms)",
  filename = "qtc_distribution"
)
