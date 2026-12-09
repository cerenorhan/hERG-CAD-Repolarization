
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: qt_distribution.R
# Purpose: Visualize recorded QT interval distribution
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_ecg_distribution(
  variable = "qt_ms",
  y_label = "QT interval (ms)",
  filename = "qt_distribution"
)
