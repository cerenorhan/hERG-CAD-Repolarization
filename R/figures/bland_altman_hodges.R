
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: bland_altman_hodges.R
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_bland_altman(
  method_name = "Hodges",
  filename = "bland_altman_hodges"
)
