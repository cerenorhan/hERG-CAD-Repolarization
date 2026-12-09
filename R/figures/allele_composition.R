
# ============================================================
# Project: hERG-CAD-Repolarization
# Script: allele_composition.R
# Purpose: Visualize coding-strand allele composition
# ============================================================

source("R/shared/genotype_figure_functions.R")

data <- read_genotype_qc(
  "allele_frequency.csv"
) |>
  filter(scope %in% STUDY_GROUPS) |>
  mutate(
    group = factor(
      scope,
      levels = STUDY_GROUPS
    ),

    allele = factor(
      allele,
      levels = c("A", "C")
    )
  )

stopifnot(
  nrow(data) == 4L,
  !anyNA(data$allele)
)

centre_data <- data |>
  filter(allele == "C") |>
  mutate(
    centre_label = sprintf(
      "%.1f%%\nC allele",
      percentage
    )
  )

group_sizes <- data |>
  distinct(group, total_alleles)

facet_labels <- setNames(
  sprintf(
    "%s\n(%d alleles)",
    group_sizes$group,
    group_sizes$total_alleles
  ),
  as.character(group_sizes$group)
)

p <- ggplot(
  data,
  aes(
    x = 2,
    y = percentage,
    fill = allele
  )
) +

  geom_col(
    width = 0.85,
    colour = "white",
    linewidth = 0.7
  ) +

  geom_text(
    data = centre_data,
    aes(
      x = 0,
      y = 0,
      label = centre_label
    ),
    inherit.aes = FALSE,
    size = 3.7,
    lineheight = 1,
    colour = "#243447",
    fontface = "bold",
    family = "Liberation Sans"
  ) +

  scale_fill_manual(
    values = ALLELE_COLORS,
    breaks = c("A", "C"),
    labels = c("A allele", "C allele"),
    name = NULL
  ) +

  scale_x_continuous(
    limits = c(0, 2.6),
    expand = expansion(mult = 0)
  ) +

  scale_y_continuous(
    limits = c(0, 100),
    expand = expansion(mult = 0)
  ) +

  coord_polar(
    theta = "y",
    start = 0,
    direction = 1
  ) +

  facet_wrap(
    vars(group),
    nrow = 1,
    labeller = as_labeller(facet_labels)
  ) +

  theme_void(
    base_size = 10,
    base_family = "Liberation Sans"
  ) +

  theme(
    strip.text = element_text(
      face = "bold",
      colour = "#243447",
      size = 11,
      lineheight = 1.1
    ),

    panel.spacing = grid::unit(5, "mm"),

    legend.position = "bottom",

    legend.key.size = grid::unit(4, "mm"),

    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),

    plot.margin = margin(7, 7, 7, 7)
  )

save_qc_figure(
  plot = p,
  filename = "allele_composition",
  width_mm = 135,
  height_mm = 85
)

print(data, n = Inf, width = Inf)

cat("\nALLELE COMPOSITION: PASS\n")
