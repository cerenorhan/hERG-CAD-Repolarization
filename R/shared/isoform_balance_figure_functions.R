
# ============================================================
# WP3.3: Shared isoform balance figure utilities
# ============================================================

source(
  "R/shared/expression_statistics_figure_functions.R"
)

suppressPackageStartupMessages({
  library(ggbeeswarm)
})

set.seed(897)
Sys.umask("0077")

BALANCE_STATS_DIR <- "results/statistics/isoform_balance"

BALANCE_FIGURE_DIR <- "results/figures/isoform_balance"

# Reuse the established four-format exporter.
# Redirect its output for this analysis.

EXPRESSION_FIGURE_DIR <- BALANCE_FIGURE_DIR

dir.create(
  BALANCE_FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

read_balance_stats <- function(filename) {

  path <- file.path(
    BALANCE_STATS_DIR,
    filename
  )

  stopifnot(file.exists(path))

  as_tibble(
    read.csv(
      path,
      stringsAsFactors = FALSE
    )
  )
}

read_balance_data <- function() {

  dat <- read_expression_model_data()

  dat$balance <-
    dat$herg1b_log2 -
    dat$herg1a_log2

  dat$group <- factor(
    dat$group,
    levels = c("CAD", "Control")
  )

  stopifnot(
    nrow(dat) == 130L,
    all(is.finite(dat$balance)),
    sum(dat$group == "CAD") == 58L,
    sum(dat$group == "Control") == 72L
  )

  # Validate against WP3.3 descriptive results.

  reference <- read_balance_stats(
    "isoform_balance_descriptive.csv"
  ) |>
    filter(scale == "Log2 balance")

  observed <- dat |>
    group_by(group) |>
    summarise(
      observed_mean = mean(balance),
      observed_sd = sd(balance),
      observed_median = median(balance),
      .groups = "drop"
    ) |>
    left_join(
      reference,
      by = "group"
    )

  stopifnot(
    nrow(observed) == 2L,

    all(
      abs(observed$observed_mean -
            observed$mean) < 1e-8
    ),

    all(
      abs(observed$observed_sd -
            observed$sd) < 1e-8
    ),

    all(
      abs(observed$observed_median -
            observed$median) < 1e-8
    )
  )

  dat
}

balance_axis_label <- expression(
  log[2] * "(hERG1b / hERG1a)"
)

balance_theme <- function(base_size = 10) {

  theme_qc(base_size = base_size) +

    theme(
      axis.text = element_text(
        colour = "#243447"
      ),

      axis.title = element_text(
        face = "bold"
      ),

      legend.position = "bottom",

      plot.caption = ggplot2::element_blank(),

      plot.subtitle = element_text(
        size = 10,
        colour = "#475569"
      ),

      plot.margin = margin(
        8, 10, 8, 8
      )
    )
}

save_balance_figure <- function(
  plot,
  filename,
  width_mm = 150,
  height_mm = 110
) {

  save_expression_statistics_figure(
    plot = plot,
    filename = filename,
    width_mm = width_mm,
    height_mm = height_mm
  )
}

format_balance_p <- function(p) {

  vapply(
    p,
    function(value) {

      if (!is.finite(value)) {
        return("NA")
      }

      if (value < 0.001) {
        return(
          formatC(
            value,
            format = "e",
            digits = 2
          )
        )
      }

      sprintf("%.3f", value)
    },
    character(1)
  )
}
