# FIGURE 02 ====================================================================
# ENSEMBLE-RELATIVE VARIABLE IMPORTANCE FOR THE M0-M3 MODEL HIERARCHY
#
# Purpose:
#   Recover the approved Figure 2 visual grammar while using a defensible global
#   importance summary for the final RF + GBM hierarchy.
#
# Calculation:
#   1. Retain raw importance from every LOYO training fold.
#   2. RF permutation importance: floor negative values at zero.
#   3. Average raw importance across the 77 LOYO folds within
#      algorithm x model x predictor.
#   4. Normalize those fold-mean importances to sum to 100% within each
#      algorithm x model.
#   5. Because the final forecast gives RF and GBM equal weight, define the
#      ensemble-relative importance as the 50/50 mean of the two normalized
#      algorithm-specific values.
#
# Display:
#   * point = equal-weight RF + GBM ensemble-relative importance
#   * line  = range between RF and GBM normalized importance
#   * color = model configuration (M0-M3), matching the approved SPS figure
#
# Important:
#   The RF and GBM native importance measures are algorithm-specific and are
#   not directly commensurate before normalization. The plotted quantity is a
#   descriptive relative-importance index, not variance explained and not
#   class-specific attribution.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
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

rf_raw <- rf[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "RF",
    raw_importance = as.numeric(permutation_importance)
  )
]

gbm_raw <- gbm[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "GBM",
    raw_importance = as.numeric(relative_influence)
  )
]

importance_raw <- rbindlist(
  list(rf_raw, gbm_raw),
  use.names = TRUE
)

if (importance_raw[, any(!is.finite(raw_importance))]) {
  stop("Figure 2 raw importance contains non-finite values.")
}

# Validate model predictor sets before aggregation.
for (m in model_ids) {

  expected_predictors <- predictors_for_model(registry, m)

  for (alg in c("RF", "GBM")) {

    observed_predictors <- sort(unique(
      importance_raw[model_id == m & algorithm == alg, predictor]
    ))

    if (!setequal(expected_predictors, observed_predictors)) {
      stop(
        "Figure 2 predictor mismatch for ", m, " / ", alg,
        ". Expected: ", paste(expected_predictors, collapse = ", "),
        "; observed: ", paste(observed_predictors, collapse = ", ")
      )
    }
  }
}

# -----------------------------------------------------------------------------
# Aggregate first, normalize second
# -----------------------------------------------------------------------------

# Only RF can be negative. A positive composition is required before converting
# the fold-mean importances to a 0-100 relative scale.
importance_raw[
  ,
  importance_for_composition := fifelse(
    algorithm == "RF",
    pmax(raw_importance, 0),
    raw_importance
  )
]

negative_rf <- importance_raw[
  algorithm == "RF" & raw_importance < 0,
  .N
]

algorithm_summary <- importance_raw[
  ,
  .(
    n_folds = .N,
    mean_raw_importance = mean(raw_importance),
    median_raw_importance = stats::median(raw_importance),
    mean_composition_importance = mean(importance_for_composition)
  ),
  by = .(algorithm, model_id, predictor)
]

algorithm_summary[
  ,
  normalization_sum := sum(mean_composition_importance),
  by = .(algorithm, model_id)
]

if (algorithm_summary[, any(!is.finite(normalization_sum) | normalization_sum <= 0)]) {
  stop("Invalid Figure 2 normalization denominator.")
}

algorithm_summary[
  ,
  normalized_importance :=
    100 * mean_composition_importance / normalization_sum
]

# Equal-weight RF + GBM consensus. RF and GBM remain available as the algorithm
# endpoints shown by the horizontal range in the figure.
wide <- dcast(
  algorithm_summary,
  model_id + predictor ~ algorithm,
  value.var = "normalized_importance"
)

if (!all(c("RF", "GBM") %in% names(wide))) {
  stop("Could not construct RF/GBM Figure 2 consensus.")
}

wide[
  ,
  `:=`(
    ensemble_importance = 0.5 * RF + 0.5 * GBM,
    algorithm_min = pmin(RF, GBM),
    algorithm_max = pmax(RF, GBM),
    algorithm_difference = abs(RF - GBM)
  )
]

# -----------------------------------------------------------------------------
# Plot positions and labels
# -----------------------------------------------------------------------------

predictor_order <- c(
  "SWE_Ap1st",
  "PDSI_sept",
  "PCPN_spg",
  "Tmax_spg",
  "Tmin_spg"
)

predictor_labels <- c(
  "SWE_Ap1st" = "April 1 SWE",
  "PDSI_sept" = "September PDSI",
  "PCPN_spg" = "April-June PCPN",
  "Tmax_spg" = "April-June Tmax",
  "Tmin_spg" = "April-June Tmin"
)

predictor_positions <- data.table(
  predictor = predictor_order,
  y_base = rev(seq_along(predictor_order))
)

model_offsets <- data.table(
  model_id = model_ids,
  y_offset = c(0.27, 0.09, -0.09, -0.27)
)

plot_dt <- merge(
  wide,
  predictor_positions,
  by = "predictor",
  all.x = TRUE,
  sort = FALSE
)

plot_dt <- merge(
  plot_dt,
  model_offsets,
  by = "model_id",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(plot_dt$y_base) || anyNA(plot_dt$y_offset)) {
  stop("Unexpected predictor/model encountered in Figure 2.")
}

plot_dt[, y_plot := y_base + y_offset]
plot_dt[, model_id := factor(model_id, levels = model_ids)]

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------

p <- ggplot(plot_dt) +

  # RF-GBM span. This is algorithm sensitivity, not a confidence interval.
  geom_segment(
    aes(
      x = algorithm_min,
      xend = algorithm_max,
      y = y_plot,
      yend = y_plot,
      color = model_id
    ),
    linewidth = 1.15,
    alpha = 0.85,
    lineend = "round"
  ) +

  # Small end caps identify the two algorithm-specific endpoints without adding
  # a second legend that would compete with the approved configuration legend.
  geom_segment(
    aes(
      x = algorithm_min,
      xend = algorithm_min,
      y = y_plot - 0.035,
      yend = y_plot + 0.035,
      color = model_id
    ),
    linewidth = 0.65,
    alpha = 0.90
  ) +

  geom_segment(
    aes(
      x = algorithm_max,
      xend = algorithm_max,
      y = y_plot - 0.035,
      yend = y_plot + 0.035,
      color = model_id
    ),
    linewidth = 0.65,
    alpha = 0.90
  ) +

  # Equal-weight RF + GBM consensus.
  geom_point(
    aes(
      x = ensemble_importance,
      y = y_plot,
      color = model_id,
      fill = model_id
    ),
    shape = 22,
    size = 3.0,
    stroke = 0.45
  ) +

  scale_x_continuous(
    name = paste0(
      "\u2190 Less important | More important \u2192",
      "\nNormalized variable importance (%)"
    ),
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    expand = expansion(mult = c(0.01, 0.025))
  ) +

  scale_y_continuous(
    name = NULL,
    breaks = predictor_positions$y_base,
    labels = predictor_labels[predictor_positions$predictor],
    limits = c(0.55, 5.45),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_color_manual(
    name = "Configuration",
    values = SPS_RUN_COLORS,
    breaks = model_ids,
    drop = FALSE
  ) +

  scale_fill_manual(
    name = "Configuration",
    values = scales::alpha(SPS_RUN_COLORS, 0.55),
    breaks = model_ids,
    drop = FALSE
  ) +

  sps_theme(11) +

  theme(
    axis.title.x = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 10.5,
      color = "black"
    ),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(
      size = 10,
      face = "bold"
    ),
    legend.text = element_text(size = 10),
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.9, "cm"),
    panel.grid.minor.y = element_blank(),
    plot.margin = margin(5, 5, 0, 5)
  ) +

  guides(
    color = guide_legend(
      order = 1,
      nrow = 1,
      override.aes = list(
        shape = 22,
        size = 3.6,
        linewidth = 1.2,
        alpha = 1
      )
    ),
    fill = "none"
  )

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure2_variable_importance_M0_M3_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 8.6,
  height = 3.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# Audits
# -----------------------------------------------------------------------------

fold_coverage <- importance_raw[
  ,
  .(
    n_folds = uniqueN(held_out_wy),
    first_wy = min(held_out_wy),
    last_wy = max(held_out_wy)
  ),
  by = .(algorithm, model_id, predictor)
]

algorithm_sums <- algorithm_summary[
  ,
  .(normalized_sum = sum(normalized_importance)),
  by = .(algorithm, model_id)
]

ensemble_sums <- wide[
  ,
  .(ensemble_sum = sum(ensemble_importance)),
  by = model_id
]

expected_summary_rows <- 2L * sum(registry$n_predictors)

qc <- data.table(
  check = c(
    "expected_algorithm_summary_rows",
    "exact_LOYO_fold_coverage",
    "algorithm_normalized_sums",
    "ensemble_normalized_sums",
    "finite_algorithm_importance",
    "finite_ensemble_importance",
    "negative_RF_raw_importance_count"
  ),
  expected = c(
    expected_summary_rows,
    0L,
    0L,
    0L,
    0L,
    0L,
    NA_integer_
  ),
  actual = c(
    nrow(algorithm_summary),
    fold_coverage[
      n_folds != N_ANALYSIS_YEARS |
        first_wy != ANALYSIS_START |
        last_wy != ANALYSIS_END,
      .N
    ],
    algorithm_sums[abs(normalized_sum - 100) > 1e-8, .N],
    ensemble_sums[abs(ensemble_sum - 100) > 1e-8, .N],
    algorithm_summary[!is.finite(normalized_importance), .N],
    wide[!is.finite(ensemble_importance), .N],
    negative_rf
  )
)

qc[, pass := fifelse(is.na(expected), TRUE, expected == actual)]

fwrite(
  importance_raw,
  file.path(aud_dir, "Figure2_raw_importance_by_fold.csv")
)

fwrite(
  algorithm_summary[
    ,
    .(
      algorithm,
      model_id,
      predictor,
      n_folds,
      mean_raw_importance,
      median_raw_importance,
      mean_composition_importance,
      normalized_importance
    )
  ],
  file.path(aud_dir, "Figure2_algorithm_normalized_importance.csv")
)

fwrite(
  wide[
    ,
    .(
      model_id,
      predictor,
      RF,
      GBM,
      ensemble_importance,
      algorithm_min,
      algorithm_max,
      algorithm_difference
    )
  ],
  file.path(aud_dir, "Figure2_ensemble_relative_importance.csv")
)

fwrite(
  data.table(
    setting = c(
      "aggregation_order",
      "RF_negative_importance_handling",
      "algorithm_normalization",
      "ensemble_weighting",
      "point_definition",
      "line_definition",
      "interpretation"
    ),
    value = c(
      "Mean raw importance across LOYO folds first; normalize second",
      "Negative ranger permutation importance floored at zero before fold averaging",
      "Within algorithm x model; fold-mean predictor importance sums to 100%",
      "50% RF + 50% GBM after algorithm-specific normalization",
      "Equal-weight RF + GBM ensemble-relative importance",
      "Min-max span of normalized RF and GBM importance; not uncertainty interval",
      "Descriptive relative-importance index; not variance explained or class-specific attribution"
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

cat("\nAlgorithm-normalized importance (%):\n")
print(
  algorithm_summary[
    order(model_id, match(predictor, predictor_order), algorithm),
    .(
      model_id,
      predictor = predictor_labels[predictor],
      algorithm,
      normalized_importance
    )
  ]
)

cat("\nEqual-weight RF + GBM ensemble-relative importance (%):\n")
print(
  wide[
    order(model_id, match(predictor, predictor_order)),
    .(
      model_id,
      predictor = predictor_labels[predictor],
      RF,
      GBM,
      ensemble_importance,
      algorithm_difference
    )
  ]
)

cat("\nFigure:\n  ", figure_file, "\n", sep = "")
