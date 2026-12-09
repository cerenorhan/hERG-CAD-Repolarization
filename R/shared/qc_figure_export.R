
# ============================================================
# Project: hERG-CAD-Repolarization
# Purpose: Shared QC visualization and export utilities
# ============================================================

GROUP_COLORS <- c(
  "CAD" = "#D55E00",
  "Control" = "#0072B2"
)

OUTLIER_COLORS <- c(
  "Moderate" = "#E69F00",
  "Extreme" = "#A61B46"
)

theme_qc <- function(base_size = 9) {

  ggplot2::theme_minimal(
    base_size = base_size,
    base_family = "Liberation Sans"
  ) +

    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),

      panel.grid.major = ggplot2::element_line(
        colour = "#E5EAF0",
        linewidth = 0.3
      ),

      axis.text = ggplot2::element_text(
        colour = "#243447"
      ),

      axis.title = ggplot2::element_text(
        colour = "#182433",
        face = "bold"
      ),

      axis.line = ggplot2::element_line(
        colour = "#526577",
        linewidth = 0.4
      ),

      legend.position = "bottom",

      legend.title = ggplot2::element_text(
        face = "bold",
        size = 8
      ),

      legend.text = ggplot2::element_text(
        size = 8
      ),

      plot.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),

      panel.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),

      plot.margin = ggplot2::margin(
        7, 7, 7, 7
      )
    )
}

save_qc_figure <- function(
  plot,
  filename,
  width_mm = 85,
  height_mm = 85
) {

  output_dir <- "results/figures/qc"

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  file_base <- file.path(
    output_dir,
    filename
  )

  ggplot2::ggsave(
    paste0(file_base, ".pdf"),
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggplot2::ggsave(
    paste0(file_base, ".svg"),
    plot = plot,
    device = svglite::svglite,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )

  ggplot2::ggsave(
    paste0(file_base, ".png"),
    plot = plot,
    device = ragg::agg_png,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )

  ggplot2::ggsave(
    paste0(file_base, ".tiff"),
    plot = plot,
    device = ragg::agg_tiff,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  expected_files <- paste0(
    file_base,
    c(".pdf", ".svg", ".png", ".tiff")
  )

  stopifnot(
    all(file.exists(expected_files)),
    all(file.info(expected_files)$size > 0)
  )

  cat("\nFIGURE EXPORT: PASS\n")
  cat(paste(expected_files, collapse = "\n"))
  cat("\n")
}

# Resolve grob text metrics on a Cairo device rather than the implicit
# default PDF device (which may not know Liberation Sans).
herg_ggplot_grob <- function(plot) {
  path <- tempfile("herg-grob-", fileext = ".pdf")
  grDevices::cairo_pdf(path, width = 8, height = 8,
                      family = "Liberation Sans")
  device <- grDevices::dev.cur()
  on.exit({
    if (device %in% grDevices::dev.list()) grDevices::dev.off(device)
    unlink(path)
  }, add = TRUE)
  ggplot2::ggplotGrob(plot)
}
