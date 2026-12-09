
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(scales)
})

source("R/shared/qc_figure_export.R")

ROB_DIR <- "results/statistics/model_robustness"
BOOT_DIR <- "results/statistics/bootstrap_validation"

FIG_DIR <- "results/figures/model_robustness"

dir.create(
  FIG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

PAL <- c(
  Gray   = "#94A3B8",
  Purple = "#7851A9",
  Blue   = "#0072B2",
  Green  = "#009E73",
  Orange = "#D55E00",
  Red    = "#A61B46",
  Dark   = "#243447"
)

MODEL_LABELS <- c(
  A0 = "A0: Clinical",
  A1 = "A1: Genetic",
  A2a = "A2a: hERG1a",
  A2b = "A2b: hERG1b",
  A2c = "A2c: Balance",
  A3 = "A3: Molecular",
  A4 = "A4: Integrated",
  A0H = "A0H: Clinical + HR",
  A1H = "A1H: Genetic + HR",
  A3H = "A3H: Molecular + HR",
  A5 = "A5: Integrated + HR",
  I3_hERG1a = "I3: hERG1a",
  I3_hERG1b = "I3: hERG1b",
  I3_Balance = "I3: Balance",
  I5_hERG1a = "I5: hERG1a",
  I5_hERG1b = "I5: hERG1b",
  I5_Balance = "I5: Balance"
)

MODEL_ORDER <- names(MODEL_LABELS)

model_factor <- function(x) {
  stopifnot(all(x %in% MODEL_ORDER))

  factor(
    x,
    levels = rev(MODEL_ORDER),
    labels = unname(
      rev(MODEL_LABELS)
    )
  )
}

read_result <- function(filename, directory) {

  path <- file.path(directory, filename)

  stopifnot(file.exists(path))

  d <- as_tibble(
    read.csv(path, check.names = FALSE)
  )

  stopifnot(nrow(d) > 0L)

  d
}

robust_theme <- function(base_size = 9) {

  theme_qc(base_size = base_size) +

    theme(
      plot.caption = element_blank(),

      strip.background = element_rect(
        fill = "#EAF0F5",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        colour = PAL[["Dark"]]
      ),

      axis.text.y = element_text(
        face = "bold"
      ),

      legend.position = "bottom",

      panel.spacing = grid::unit(
        3, "mm"
      ),

      plot.margin = margin(
        6, 10, 6, 6
      )
    )
}

save_robust_figure <- function(
  plot,
  filename,
  width_mm,
  height_mm
) {

  devices <- list(
    pdf = grDevices::cairo_pdf,
    svg = svglite::svglite,
    png = ragg::agg_png,
    tiff = ragg::agg_tiff
  )

  paths <- character()

  for (ext in names(devices)) {

    path <- file.path(
      FIG_DIR,
      paste0(filename, ".", ext)
    )

    args <- list(
      filename = path,
      plot = plot,
      device = devices[[ext]],
      width = width_mm,
      height = height_mm,
      units = "mm",
      bg = "white",
      limitsize = FALSE
    )

    if (ext == "png") {
      args$dpi <- 300
    }

    if (ext == "tiff") {
      args$dpi <- 600
      args$compression <- "lzw"
    }

    do.call(ggsave, args)

    paths <- c(paths, path)
  }

  stopifnot(
    all(file.exists(paths)),
    all(file.info(paths)$size > 0)
  )

  cat("\nFIGURE EXPORT: PASS\n")

  cat(
    paste(paths, collapse = "\n"),
    "\n"
  )
}

# Shared labels for coefficient figures

prepare_contrasts <- function(d) {

  d <- d |>
    mutate(
      section = case_when(
        model_id %in% c("A4", "A5") ~
          "Integrated regression",

        molecule == "hERG1a" ~
          "hERG1a interaction",

        molecule == "hERG1b" ~
          "hERG1b interaction",

        TRUE ~
          "Isoform balance interaction"
      ),

      section = factor(
        section,
        levels = c(
          "Integrated regression",
          "hERG1a interaction",
          "hERG1b interaction",
          "Isoform balance interaction"
        )
      ),

      contrast_short = recode(
        contrast,

        "Control molecular slope" =
          "Control slope",

        "CAD molecular slope" =
          "CAD slope",

        "CAD minus Control molecular slope" =
          "CAD - Control slope"
      ),

      row_label = paste0(
        model, ": ", contrast_short
      ),

      row_key = paste(
        section,
        row_label,
        sep = " | "
      )
    )

  stopifnot(
    anyDuplicated(d$row_key) == 0L
  )

  d$row_key <- factor(
    d$row_key,
    levels = rev(d$row_key)
  )

  d
}

short_contrast_label <- function(x) {
  sub("^.* \\| ", "", x)
}

# Performance labels

METRIC_LABELS <- c(
  R_squared = "R-squared",
  RMSE_ms = "RMSE (ms)",
  MAE_ms = "MAE (ms)"
)

