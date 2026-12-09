
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: bland_altman_framingham.R
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_bland_altman(
  method_name = "Framingham",
  filename = "bland_altman_framingham"
)
