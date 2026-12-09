
# ============================================================
# K897T genotype-specific adjusted odds ratios
# ============================================================

source(
  "R/shared/genetic_association_figure_functions.R"
)

estimates <- read_genetic_stats(
  "genetic_association_firth.csv"
) |>
  filter(
    adjustment == "M1",
    inheritance_model == "Codominant"
  ) |>
  transmute(
    genotype = if_else(
      term == "gAC",
      "AC",
      "CC"
    ),
    odds_ratio,
    ci_lower,
    ci_upper
  )

stopifnot(nrow(estimates) == 2L)

validate_or(estimates)

reference <- tibble(
  genotype = "AA",
  odds_ratio = 1,
  ci_lower = NA_real_,
  ci_upper = NA_real_
)

counts <- read_genetic_stats(
  "genetic_association_genotype_frequency.csv"
) |>
  group_by(genotype) |>
  summarise(
    n = sum(count),
    .groups = "drop"
  )

dat <- bind_rows(
  reference,
  estimates
) |>
  left_join(
    counts,
    by = "genotype"
  ) |>
  mutate(

    genotype = factor(
      genotype,
      levels = c("AA", "AC", "CC")
    ),

    label = if_else(
      genotype == "AA",
      "1.00 (Ref.)",
      sprintf("%.2f", odds_ratio)
    ),

    label_y = if_else(
      genotype == "AA",
      1.22,
      ci_upper * 1.15
    )
  )

stopifnot(
  nrow(dat) == 3L,
  sum(dat$n) == 130L,
  !anyNA(dat$genotype),
  !anyNA(dat$n)
)

genotype_labels <- setNames(
  paste0(
    dat$genotype,
    "\n(n = ",
    dat$n,
    ")"
  ),
  as.character(dat$genotype)
)

p <- ggplot(
  dat,
  aes(
    x = genotype,
    y = odds_ratio,
    colour = genotype
  )
) +

  geom_hline(
    yintercept = 1,
    colour = "#64748B",
    linetype = "dashed",
    linewidth = 0.65
  ) +

  geom_errorbar(
    data = dat |>
      filter(genotype != "AA"),

    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),

    width = 0.14,
    linewidth = 1.0
  ) +

  geom_point(
    aes(
      shape = genotype
    ),
    size = 4.5,
    stroke = 1.2
  ) +

  geom_text(
    aes(
      y = label_y,
      label = label
    ),
    size = 4,
    fontface = "bold",
    show.legend = FALSE
  ) +

  scale_colour_manual(
    values = GENOTYPE_COLORS,
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      AA = 1,
      AC = 19,
      CC = 19
    ),
    guide = "none"
  ) +

  scale_x_discrete(
    limits = c("AA", "AC", "CC"),
    labels = genotype_labels,
    expand = expansion(
      add = c(0.45, 0.45)
    )
  ) +

  scale_y_log10(
    breaks = c(
      0.5, 1, 2, 4, 8, 16, 32
    ),
    labels = label_number(
      accuracy = 0.1
    ),
    limits = c(
      0.5,
      max(dat$label_y) * 1.25
    )
  ) +

  labs(
    x = "K897T genotype",
    y = "Adjusted CAD case-status odds ratio (95% CI)"
  ) +

  genetic_theme() +

  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),

    axis.text.x = element_text(
      face = "bold",
      size = 11
    )
  )

save_genetic_figure(
  p,
  "genotype_adjusted_odds",
  width_mm = 115,
  height_mm = 125
)

print(
  dat,
  n = Inf,
  width = Inf
)

cat("\nGENOTYPE ADJUSTED ODDS: PASS\n")
