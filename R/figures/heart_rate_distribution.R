
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: heart_rate_distribution.R
# Purpose: Visualize recorded heart rate distribution
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_ecg_distribution(
  variable = "heart_rate_bpm",
  y_label = "Heart rate (bpm)",
  filename = "heart_rate_distribution"
)
