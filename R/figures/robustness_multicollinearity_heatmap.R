
source(
  "R/shared/bootstrap_robustness_figure_functions.R"
)

d <- read_result(
  "model_robustness_vif.csv",
  ROB_DIR
)

column_order <- c(
  "groupCAD",
  "age_centered",
  "sexFemale",
  "genotypeAC",
  "genotypeCC",
  "a",
  "b",
  "balance",
  "x",
  "hr_centered",
  "groupCAD:x",
  "groupCAD:hr_centered"
)

column_labels <- c(
  "CAD",
  "Age",
  "Sex",
  "AC",
  "CC",
  "hERG1a",
  "hERG1b",
  "Balance",
  "Molecular\npredictor",
  "HR",
  "CAD x\nMolecular",
  "CAD x HR"
)

stopifnot(
  all(d$column %in% column_order),
  all(is.finite(d$VIF)),
  all(d$VIF >= 1 - 1e-8)
)

d <- d |>
  select(model_id, column, VIF) |>

  complete(
    model_id = MODEL_ORDER,
    column = column_order
  ) |>

  mutate(
    model_label = model_factor(model_id),

    predictor = factor(
      column,
      levels = column_order,
      labels = column_labels
    ),

    label = ifelse(
      is.na(VIF),
      "",
      sprintf("%.1f", VIF)
    ),

    text_colour = ifelse(
      !is.na(VIF) & VIF >= 7,
      "white",
      PAL[["Dark"]]
    )
  )

p <- ggplot(
  d,
  aes(
    x = predictor,
    y = model_label,
    fill = VIF
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +

  geom_tile(
    data = filter(d, VIF >= 10),
    fill = NA,
    colour = PAL[["Dark"]],
    linewidth = 0.75
  ) +

  geom_text(
    aes(
      label = label,
      colour = text_colour
    ),
    size = 2.7,
    fontface = "bold"
  ) +

  scale_colour_identity() +

  scale_fill_gradientn(
    colours = c(
      "#EFF4F7",
      "#9CB6D5",
      "#7851A9",
      "#512B76"
    ),

    limits = c(
      1,
      max(d$VIF, na.rm = TRUE)
    ),

    na.value = "#F5F6F8",

    name = "VIF"
  ) +

  scale_x_discrete(
    position = "top"
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  robust_theme(9) +

  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 0
    ),

    panel.grid = element_blank(),

    axis.line = element_blank(),

    axis.ticks = element_blank()
  )

save_robust_figure(
  p,
  "robustness_multicollinearity_heatmap",
  180, 155
)

cat("MULTICOLLINEARITY HEATMAP: PASS\n")
