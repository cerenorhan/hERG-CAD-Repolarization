# Shared publication graphics utilities. Run from the repository root.
# Keep semantic colors stable across all analyses; use shapes as a second cue.
herg_colors <- list(
  group = c(CAD = "#D55E00", Control = "#0072B2"),
  genotype = c(AA = "#009E73", AC = "#CC79A7", CC = "#6A51A3"),
  isoform = c(hERG1a = "#0072B2", hERG1b = "#E69F00"),
  ink = "#253047", neutral = "#7B8494"
)

theme_herg <- function(base_size = 9, base_family = "Liberation Sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = herg_colors$ink),
      axis.title = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(colour = herg_colors$ink),
      axis.line = ggplot2::element_line(linewidth = 0.35),
      axis.ticks = ggplot2::element_line(linewidth = 0.35),
      panel.grid.major.y = ggplot2::element_line(colour = "#E9EDF2", linewidth = 0.25),
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.1)),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(6, 8, 6, 6)
    )
}

# Export one panel only; no composition, no panel letters. Dimensions are physical.
save_herg_panel <- function(plot, stem, width_mm = 85, height_mm = 75,
                            out_dir = "results/figures") {
  stopifnot(inherits(plot, "ggplot"), length(stem) == 1L,
            grepl("^[A-Za-z0-9_-]+$", stem), width_mm > 0, height_mm > 0)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  file <- function(ext) file.path(out_dir, paste0(stem, ".", ext))
  common <- list(plot = plot, width = width_mm, height = height_mm,
                 units = "mm", bg = "white", limitsize = TRUE)
  save <- function(filename, device, ...) {
    do.call(ggplot2::ggsave, c(list(filename = filename, device = device), common, list(...)))
  }
  save(file("pdf"), grDevices::cairo_pdf)
  save(file("svg"), svglite::svglite)
  save(file("png"), ragg::agg_png, dpi = 300)
  save(file("tiff"), ragg::agg_tiff, dpi = 600, compression = "lzw")
  invisible(vapply(c("pdf", "svg", "png", "tiff"), file, character(1)))
}
