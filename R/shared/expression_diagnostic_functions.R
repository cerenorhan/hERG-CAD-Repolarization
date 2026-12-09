
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: expression_diagnostic_functions.R
# Purpose: Expression diagnostics and genotype-stratified plots
# ============================================================

source("R/shared/expression_figure_functions.R")

GENOTYPE_COLORS <- c(
  "AA" = "#009E73",
  "AC" = "#E69F00",
  "CC" = "#7851A9"
)

# ------------------------------------------------------------
# 1. Normal Q-Q plot function
# ------------------------------------------------------------

plot_expression_qq <- function(isoform, filename) {

  stopifnot(isoform %in% c("herg1a", "herg1b"))

  data <- read_expression_data()

  isoform_label <- if (
    isoform == "herg1a"
  ) "hERG1a" else "hERG1b"

  plot_data <- bind_rows(

    data |>
      transmute(
        group,
        scale = "Original expression",
        value = .data[[paste0(isoform, "_expression")]]
      ),

    data |>
      transmute(
        group,
        scale = "Log2 expression",
        value = .data[[paste0(isoform, "_log2")]]
      )

  ) |>
    filter(is.finite(value)) |>
    mutate(
      scale = factor(
        scale,
        levels = c(
          "Original expression",
          "Log2 expression"
        )
      )
    )

  p <- ggplot(
    plot_data,
    aes(
      sample = value,
      colour = group
    )
  ) +

    stat_qq_line(
      colour = "#64748B",
      linewidth = 0.65,
      linetype = "dashed"
    ) +

    stat_qq(
      size = 1.7,
      alpha = 0.75
    ) +

    facet_grid(
      scale ~ group,
      scales = "free_y"
    ) +

    scale_colour_manual(
      values = GROUP_COLORS,
      guide = "none"
    ) +

    labs(
      title = isoform_label,
      x = "Theoretical normal quantiles",
      y = "Observed expression quantiles"
    ) +

    theme_qc(base_size = 10) +

    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 13,
        colour = ISOFORM_COLORS[[isoform_label]]
      ),

      strip.background = element_rect(
        fill = "#F1F5F9",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        size = 9
      ),

      panel.spacing = grid::unit(5, "mm"),
      legend.position = "none"
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 150,
    height_mm = 140
  )

  cat("\nEXPRESSION Q-Q FIGURE: PASS\n")
}

# ------------------------------------------------------------
# 2. Genotype-stratified expression distribution
# ------------------------------------------------------------

plot_genotype_expression <- function(
  variable,
  y_label,
  filename,
  reference = 0
) {

  data <- read_expression_data()

  stopifnot(variable %in% names(data))

  plot_data <- data |>
    transmute(
      group,
      genotype = k897t_genotype,
      value = .data[[variable]]
    ) |>
    filter(
      !is.na(genotype),
      is.finite(value)
    ) |>
    mutate(
      genotype = factor(
        genotype,
        levels = c("AA", "AC", "CC")
      ),

      x_key = factor(
        paste(group, genotype, sep = "_"),
        levels = c(
          "CAD_AA",
          "CAD_AC",
          "CAD_CC",
          "Control_AA",
          "Control_AC",
          "Control_CC"
        )
      )
    )

  cell_sizes <- plot_data |>
    count(
      group,
      genotype,
      x_key,
      name = "n"
    )

  axis_labels <- setNames(
    sprintf(
      "%s\n(n = %d)",
      cell_sizes$genotype,
      cell_sizes$n
    ),
    as.character(cell_sizes$x_key)
  )

  p <- ggplot(
    plot_data,
    aes(
      x = x_key,
      y = value,
      fill = genotype,
      colour = genotype
    )
  ) +

    geom_hline(
      yintercept = reference,
      colour = "#94A3B8",
      linewidth = 0.55,
      linetype = "dashed"
    ) +

    geom_boxplot(
      width = 0.45,
      alpha = 0.18,
      linewidth = 0.75,
      outlier.shape = NA
    ) +

    ggbeeswarm::geom_quasirandom(
      width = 0.19,
      size = 1.85,
      alpha = 0.72,
      shape = 21,
      stroke = 0.35
    ) +

    stat_summary(
      fun = median,
      geom = "point",
      shape = 23,
      fill = "white",
      size = 2.8,
      stroke = 0.9
    ) +

    facet_wrap(
      vars(group),
      nrow = 1,
      scales = "free_x"
    ) +

    scale_x_discrete(
      labels = axis_labels
    ) +

    scale_fill_manual(
      values = GENOTYPE_COLORS,
      guide = "none"
    ) +

    scale_colour_manual(
      values = GENOTYPE_COLORS,
      guide = "none"
    ) +

    scale_y_continuous(
      expand = expansion(
        mult = c(0.06, 0.09)
      )
    ) +

    labs(
      x = "K897T genotype",
      y = y_label
    ) +

    theme_qc(base_size = 10) +

    theme(

      strip.background = element_rect(
        fill = "#F1F5F9",
        colour = NA
      ),

      strip.text = element_text(
        face = "bold",
        size = 11,
        margin = margin(5, 3, 5, 3)
      ),

      panel.grid.major.x = element_blank(),

      panel.spacing = grid::unit(
        7, "mm"
      ),

      axis.text.x = element_text(
        face = "bold",
        size = 9,
        lineheight = 1.1
      ),

      legend.position = "none"
    )

  save_qc_figure(
    plot = p,
    filename = filename,
    width_mm = 165,
    height_mm = 110
  )

  cat("\nGENOTYPE-STRATIFIED EXPRESSION SUMMARY\n")

  print(
    plot_data |>
      group_by(group, genotype) |>
      summarise(
        n = n(),
        median = median(value),
        q1 = quantile(value, 0.25),
        q3 = quantile(value, 0.75),
        minimum = min(value),
        maximum = max(value),
        .groups = "drop"
      ),
    n = Inf,
    width = Inf
  )

  cat("\nGENOTYPE EXPRESSION FIGURE: PASS\n")
}
