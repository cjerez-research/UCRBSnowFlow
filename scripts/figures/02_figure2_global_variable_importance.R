# FIGURE 02 ====================================================================
# GLOBAL LOYO VARIABLE IMPORTANCE FOR THE M0-M3 MODEL HIERARCHY
#
# Purpose:
#   Summarize which predictors each hierarchical model uses and how stable
#   their normalized importance is across the 77 leave-one-year-out (LOYO)
#   folds.
#
# Display:
#   * point       = median normalized importance across LOYO folds
#   * thick range = interquartile range (P25-P75)
#   * thin range  = P05-P95
#   * RF and GBM are vertically offset within each predictor row
#
# Interpretation:
#   This is a global model-stability diagnostic. It is NOT stratified by the
#   snow-flow class of the held-out year and should not be interpreted as
#   class-specific attribution.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}

source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))
source(file.path(repo_root, "R", "model_registry.R"))

# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------

rf_file <- file.path(
  metric_dir, "05_RF_LOYO",
  "05_RF_LOYO_variable_importance_by_fold.rds"
)

gbm_file <- file.path(
  metric_dir, "06_GBM_LOYO",
  "06_GBM_LOYO_variable_importance_by_fold.rds"
)

required_files <- c(rf_file, gbm_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files)) {
  stop(
    "Missing Figure 2 input(s):\n  ",
    paste(missing_files, collapse = "\n  ")
  )
}

out_dir <- file.path(figure_dir, "main")
aud_dir <- file.path(audit_dir, "figures", "Figure2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

model_ids <- c("M0", "M1", "M2", "M3")

registry <- build_model_registry()[model_id %in% model_ids]
registry[, model_order := match(model_id, model_ids)]
setorder(registry, model_order)
registry[, model_order := NULL]

rf <- as.data.table(readRDS(rf_file))
gbm <- as.data.table(readRDS(gbm_file))

rf_required <- c(
  "model_id", "held_out_wy", "predictor", "permutation_importance"
)

gbm_required <- c(
  "model_id", "held_out_wy", "predictor", "relative_influence"
)

if (length(setdiff(rf_required, names(rf)))) {
  stop("RF importance file has an unexpected schema.")
}

if (length(setdiff(gbm_required, names(gbm)))) {
  stop("GBM importance file has an unexpected schema.")
}

rf_norm <- rf[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "RF",
    raw_importance = as.numeric(permutation_importance)
  )
]

gbm_norm <- gbm[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "GBM",
    raw_importance = as.numeric(relative_influence)
  )
]

importance <- rbindlist(
  list(rf_norm, gbm_norm),
  use.names = TRUE
)

if (importance[, any(!is.finite(raw_importance))]) {
  stop("Figure 2 raw importance contains non-finite values.")
}

# Ranger permutation importance can be slightly negative for noise predictors.
# To retain the approved 0-100 contribution scale, negative RF importance is
# floored at zero before within-fold normalization. GBM relative influence is
# already non-negative.
importance[, importance_nonnegative := pmax(raw_importance, 0)]

importance[
  ,
  normalization_sum := sum(importance_nonnegative),
  by = .(algorithm, model_id, held_out_wy)
]

zero_cases <- importance[
  normalization_sum <= 0,
  unique(.SD),
  .SDcols = c("algorithm", "model_id", "held_out_wy")
]

if (nrow(zero_cases)) {
  print(zero_cases)
  stop("At least one algorithm/model/fold has zero total non-negative importance.")
}

importance[
  ,
  importance := 100 * importance_nonnegative / normalization_sum
]

importance[, c("importance_nonnegative", "normalization_sum") := NULL]

# Validate each model against the registered predictor set.
for (m in model_ids) {

  expected_predictors <- predictors_for_model(registry, m)
  observed_predictors <- sort(unique(importance[model_id == m, predictor]))

  if (!setequal(expected_predictors, observed_predictors)) {
    stop(
      "Figure 2 predictor mismatch for ", m,
      ". Expected: ", paste(expected_predictors, collapse = ", "),
      "; observed: ", paste(observed_predictors, collapse = ", ")
    )
  }
}

# -----------------------------------------------------------------------------
# LOYO summary
# -----------------------------------------------------------------------------

summary_dt <- importance[
  ,
  .(
    n_folds = .N,
    p05 = as.numeric(quantile(importance, 0.05, names = FALSE, type = 8)),
    q25 = as.numeric(quantile(importance, 0.25, names = FALSE, type = 8)),
    median = stats::median(importance),
    q75 = as.numeric(quantile(importance, 0.75, names = FALSE, type = 8)),
    p95 = as.numeric(quantile(importance, 0.95, names = FALSE, type = 8))
  ),
  by = .(algorithm, model_id, predictor)
]

predictor_labels <- c(
  "SWE_Ap1st" = "April 1 SWE",
  "PDSI_sept" = "September PDSI",
  "PCPN_spg" = "April-June PCPN",
  "Tmax_spg" = "April-June Tmax",
  "Tmin_spg" = "April-June Tmin"
)

# Fixed predictor rows across all four panels. This reproduces the approved
# Figure 2 structure: predictor labels appear once, on the left, and every
# model is aligned to the same hydroclimatic hierarchy.
predictor_order <- c(
  "SWE_Ap1st",
  "PDSI_sept",
  "PCPN_spg",
  "Tmax_spg",
  "Tmin_spg"
)

predictor_positions <- data.table(
  predictor = predictor_order,
  y_base = rev(seq_along(predictor_order))
)

plot_dt <- merge(
  copy(summary_dt),
  predictor_positions,
  by = "predictor",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(plot_dt$y_base)) {
  stop("Unexpected predictor encountered in Figure 2.")
}

plot_dt[
  ,
  y_plot := y_base + fifelse(algorithm == "RF", 0.11, -0.11)
]

plot_dt[, model_id := factor(model_id, levels = model_ids)]
plot_dt[, algorithm := factor(algorithm, levels = c("RF", "GBM"))]

algorithm_colors <- c(
  "RF" = "#009E73",
  "GBM" = "#CC79A7"
)

# Open symbols keep the interval visible through the median marker.
algorithm_shapes <- c(
  "RF" = 1,
  "GBM" = 0
)

panel_titles <- c(
  "M0" = "a) M0\nSWE only",
  "M1" = "b) M1\n+ September PDSI",
  "M2" = "c) M2\n+ April-June PCPN",
  "M3" = "d) M3\n+ April-June temperature"
)

# Interval lengths are saved and printed because LOYO importance is extremely
# stable for some predictor/model combinations. In those cases, an interval can
# genuinely be shorter than the plotting symbol.
plot_dt[, p05_p95_width := p95 - p05]
plot_dt[, iqr_width := q75 - q25]

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------

p <- ggplot(plot_dt) +

  # P05-P95: thin horizontal interval.
  geom_segment(
    aes(
      x = p05,
      xend = p95,
      y = y_plot,
      yend = y_plot,
      color = algorithm
    ),
    linewidth = 0.75,
    alpha = 0.90,
    lineend = "round"
  ) +

  # Small end caps make even short P05-P95 ranges visible.
  geom_segment(
    aes(
      x = p05,
      xend = p05,
      y = y_plot - 0.035,
      yend = y_plot + 0.035,
      color = algorithm
    ),
    linewidth = 0.60,
    alpha = 0.90
  ) +

  geom_segment(
    aes(
      x = p95,
      xend = p95,
      y = y_plot - 0.035,
      yend = y_plot + 0.035,
      color = algorithm
    ),
    linewidth = 0.60,
    alpha = 0.90
  ) +

  # P25-P75: thick central interval.
  geom_segment(
    aes(
      x = q25,
      xend = q75,
      y = y_plot,
      yend = y_plot,
      color = algorithm
    ),
    linewidth = 2.30,
    alpha = 1,
    lineend = "round"
  ) +

  # Median: small open symbol so the interval remains visible.
  geom_point(
    aes(
      x = median,
      y = y_plot,
      color = algorithm,
      shape = algorithm
    ),
    size = 2.15,
    stroke = 0.75
  ) +

  facet_grid(
    cols = vars(model_id),
    scales = "fixed",
    labeller = as_labeller(panel_titles)
  ) +

  scale_x_continuous(
    name = "Normalized variable importance (%)",
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    expand = expansion(mult = c(0.01, 0.03))
  ) +

  scale_y_continuous(
    name = NULL,
    breaks = predictor_positions$y_base,
    labels = predictor_labels[predictor_positions$predictor],
    limits = c(0.55, 5.45),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_color_manual(
    name = "Algorithm",
    values = algorithm_colors,
    breaks = c("RF", "GBM")
  ) +

  scale_shape_manual(
    name = "Algorithm",
    values = algorithm_shapes,
    breaks = c("RF", "GBM")
  ) +

  sps_theme(10.5) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 10.5,
      hjust = 0
    ),
    axis.title.x = element_text(
      size = 10.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9.5,
      color = "black"
    ),
    panel.spacing.x = unit(0.75, "lines"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(
      size = 9.5,
      face = "bold"
    ),
    legend.text = element_text(size = 9.5),
    legend.key.width = unit(0.7, "cm"),
    legend.key.height = unit(0.35, "cm"),
    plot.margin = margin(5, 6, 1, 6)
  ) +

  guides(
    color = guide_legend(
      order = 1,
      nrow = 1,
      override.aes = list(linewidth = 1.5, alpha = 1)
    ),
    shape = guide_legend(
      order = 1,
      nrow = 1
    )
  )

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure2_global_variable_importance_M0_M3_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 8.6,
  height = 3.6,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# Audits
# -----------------------------------------------------------------------------

negative_rf <- rf_norm[raw_importance < 0, .N]

fold_coverage <- importance[
  ,
  .(
    n_folds = uniqueN(held_out_wy),
    first_wy = min(held_out_wy),
    last_wy = max(held_out_wy)
  ),
  by = .(algorithm, model_id)
]

normalization_failures <- importance[
  ,
  .(fold_sum = sum(importance)),
  by = .(algorithm, model_id, held_out_wy)
][abs(fold_sum - 100) > 1e-8, .N]

expected_summary_rows <- 2L * sum(registry$n_predictors)

qc <- data.table(
  check = c(
    "expected_models",
    "expected_algorithms",
    "exact_LOYO_year_coverage",
    "normalized_importance_finite",
    "normalized_fold_sums",
    "summary_rows",
    "summary_quantiles_finite",
    "negative_RF_raw_importance_count"
  ),
  expected = c(
    4L,
    2L,
    0L,
    0L,
    0L,
    expected_summary_rows,
    0L,
    NA_integer_
  ),
  actual = c(
    uniqueN(importance$model_id),
    uniqueN(importance$algorithm),
    fold_coverage[
      n_folds != N_ANALYSIS_YEARS |
        first_wy != ANALYSIS_START |
        last_wy != ANALYSIS_END,
      .N
    ],
    importance[!is.finite(importance), .N],
    normalization_failures,
    nrow(summary_dt),
    summary_dt[
      !is.finite(p05) |
        !is.finite(q25) |
        !is.finite(median) |
        !is.finite(q75) |
        !is.finite(p95),
      .N
    ],
    negative_rf
  )
)

qc[, pass := fifelse(is.na(expected), TRUE, expected == actual)]

fwrite(
  importance,
  file.path(aud_dir, "Figure2_normalized_importance_by_fold.csv")
)

fwrite(
  summary_dt[
    ,
    .(
      algorithm,
      model_id,
      predictor,
      n_folds,
      p05,
      q25,
      median,
      q75,
      p95,
      p05_p95_width = p95 - p05,
      iqr_width = q75 - q25
    )
  ],
  file.path(aud_dir, "Figure2_global_importance_summary.csv")
)

fwrite(
  fold_coverage,
  file.path(aud_dir, "Figure2_fold_coverage.csv")
)

fwrite(
  data.table(
    setting = c(
      "importance_normalization",
      "RF_negative_importance_handling",
      "thin_interval",
      "thick_interval",
      "point",
      "algorithm_offset",
      "interpretation"
    ),
    value = c(
      "Within algorithm/model/LOYO fold; sums to 100%",
      "Floored at zero before normalization",
      "P05-P95 across LOYO folds",
      "P25-P75 across LOYO folds",
      "Median across LOYO folds",
      "RF and GBM vertically offset within predictor row; open symbols preserve intervals",
      "Global LOYO model-stability diagnostic; not class-specific attribution"
    )
  ),
  file.path(aud_dir, "Figure2_settings.csv")
)

fwrite(
  qc,
  file.path(aud_dir, "Figure2_hard_QC.csv")
)

if (any(!qc$pass)) {
  print(qc)
  stop("Figure 2 failed hard QC.")
}

cat("\nFigure 2 reproduced successfully.\n")
cat(
  "Raw negative ranger permutation-importance values floored at zero: ",
  negative_rf, "\n",
  sep = ""
)

cat(
  "Intervals: thin = P05-P95; thick = P25-P75; point = median.\n",
  "If an interval is hidden by its point, LOYO variation is narrower than ",
  "the plotted symbol.\n",
  sep = ""
)

cat("\nGlobal LOYO importance summary:\n")

print(
  summary_dt[
    order(model_id, match(predictor, names(predictor_labels)), algorithm),
    .(
      model_id,
      predictor = predictor_labels[predictor],
      algorithm,
      median,
      q25,
      q75,
      p05,
      p95,
      p05_p95_width = p95 - p05,
      iqr_width = q75 - q25
    )
  ]
)

cat("\nFigure:\n  ", figure_file, "\n", sep = "")
