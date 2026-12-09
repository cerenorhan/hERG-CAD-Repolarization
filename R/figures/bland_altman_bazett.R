
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: bland_altman_bazett.R
# ============================================================

source("R/shared/ecg_figure_functions.R")

plot_bland_altman(
  method_name = "Bazett",
  filename = "bland_altman_bazett"
)
