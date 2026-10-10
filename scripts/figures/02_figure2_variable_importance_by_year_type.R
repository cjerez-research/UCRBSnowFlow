# FIGURE 02 ====================================================================
# VARIABLE IMPORTANCE BY SNOW-FLOW YEAR TYPE
#
# Purpose:
#   Recover the approved SPS Figure 2 structure: four snow-flow year-type
#   panels, common predictor axis, M0-M3 configuration colors, and one shared
#   normalized-importance axis.
#
# Calculation:
#   1. Assign each held-out WY to the canonical snow-flow class.
#   2. Retain raw importance from every LOYO training fold.
#   3. RF permutation importance: floor negative values at zero.
#   4. Within year type x algorithm x model x predictor, average raw importance
#      across the LOYO folds whose held-out year belongs to that year type.
#   5. Normalize those fold-mean importances to sum to 100% within
#      year type x algorithm x model.
#   6. Because the final forecast gives RF and GBM equal weight, define the
#      plotted ensemble-relative importance as the 50/50 mean of the two
#      algorithm-specific normalized values.
#
# Display:
#   * square = equal-weight RF + GBM ensemble-relative importance
#   * whisker = range between RF and GBM normalized importance
#   * color = model configuration (M0-M3), matching the approved SPS figure
#
# Interpretation:
#   Grouping is by the CLASS OF THE HELD-OUT YEAR. Therefore, differences among
#   panels diagnose how stable the fitted importance hierarchy is to omission of
#   different year types. They are NOT class-specific causal attribution.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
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

required_files <- c(analysis_input_file, rf_file, gbm_file)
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

# -----------------------------------------------------------------------------
# Canonical year classes
# -----------------------------------------------------------------------------

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

year_class <- dat[
  ,
  .(
    held_out_wy = get(YEAR_COL),
    snow_flow_group = sps_four_class(
      SWE_Ap1st,
      Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    )
  )
]

class_levels <- c(
  "High SWE-High flow",
  "Paradox Dry",
  "Low SWE-Low flow",
  "Paradox Wet"
)

year_class[
  ,
  snow_flow_group := factor(
    snow_flow_group,
    levels = class_levels
  )
]

if (anyNA(year_class$snow_flow_group)) {
  stop("At least one analysis year could not be assigned a snow-flow class.")
}

class_counts <- year_class[
  ,
  .(n = .N),
  by = snow_flow_group
]

class_counts[
  ,
  panel_label := paste0(
    letters[match(as.character(snow_flow_group), class_levels)],
    ") ",
    as.character(snow_flow_group),
    "\n(n = ",
    n,
    ")"
  )
]

panel_labeller <- setNames(
  class_counts$panel_label,
  as.character(class_counts$snow_flow_group)
)

# -----------------------------------------------------------------------------
# Raw RF / GBM importance
# -----------------------------------------------------------------------------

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

importance_raw <- merge(
  importance_raw,
  year_class,
  by = "held_out_wy",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(importance_raw$snow_flow_group)) {
  stop("At least one importance row could not be assigned a snow-flow class.")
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
# Aggregate first, normalize second, separately by held-out year type
# -----------------------------------------------------------------------------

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
  by = .(snow_flow_group, algorithm, model_id, predictor)
]

algorithm_summary[
  ,
  normalization_sum := sum(mean_composition_importance),
  by = .(snow_flow_group, algorithm, model_id)
]

if (algorithm_summary[, any(!is.finite(normalization_sum) | normalization_sum <= 0)]) {
  stop("Invalid Figure 2 normalization denominator.")
}

algorithm_summary[
  ,
  normalized_importance :=
    100 * mean_composition_importance / normalization_sum
]

wide <- dcast(
  algorithm_summary,
  snow_flow_group + model_id + predictor ~ algorithm,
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
  "PDSI_sept" = "September\nPDSI",
  "PCPN_spg" = "April-June\nPCPN",
  "Tmax_spg" = "April-June\nTmax",
  "Tmin_spg" = "April-June\nTmin"
)

predictor_positions <- data.table(
  predictor = predictor_order,
  y_base = rev(seq_along(predictor_order))
)

# Match the approved Figure 2 grammar: four configurations dodged vertically
# within each predictor row.
model_offsets <- data.table(
  model_id = model_ids,
  y_offset = c(0.24, 0.08, -0.08, -0.24)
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
plot_dt[
  ,
  snow_flow_group := factor(
    snow_flow_group,
    levels = class_levels
  )
]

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
    linewidth = 1.0,
    alpha = 0.85,
    lineend = "round"
  ) +

  # Endpoint caps.
  geom_segment(
    aes(
      x = algorithm_min,
      xend = algorithm_min,
      y = y_plot - 0.045,
      yend = y_plot + 0.045,
      color = model_id
    ),
    linewidth = 0.55,
    alpha = 0.90
  ) +

  geom_segment(
    aes(
      x = algorithm_max,
      xend = algorithm_max,
      y = y_plot - 0.045,
      yend = y_plot + 0.045,
      color = model_id
    ),
    linewidth = 0.55,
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
    size = 2.55,
    stroke = 0.40
  ) +

  facet_wrap(
    ~ snow_flow_group,
    ncol = 4,
    drop = FALSE,
    labeller = as_labeller(panel_labeller)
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
      size = 9.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 10.0,
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 10.5,
      hjust = 0
    ),
    panel.spacing.x = unit(0.75, "lines"),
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
        size = 3.4,
        linewidth = 1.1,
        alpha = 1
      )
    ),
    fill = "none"
  )

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure2_variable_importance_by_snow_flow_group_%d_%d.png",
    ANALYSIS_START,
    ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 8.6,
  height = 3.2,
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
  by = .(snow_flow_group, algorithm, model_id, predictor)
]

algorithm_sums <- algorithm_summary[
  ,
  .(normalized_sum = sum(normalized_importance)),
  by = .(snow_flow_group, algorithm, model_id)
]

ensemble_sums <- wide[
  ,
  .(ensemble_sum = sum(ensemble_importance)),
  by = .(snow_flow_group, model_id)
]

expected_summary_rows <-
  2L * sum(registry$n_predictors) * length(class_levels)

qc <- data.table(
  check = c(
    "expected_algorithm_summary_rows",
    "algorithm_normalized_sums",
    "ensemble_normalized_sums",
    "finite_algorithm_importance",
    "finite_ensemble_importance",
    "class_count_total",
    "negative_RF_raw_importance_count"
  ),
  expected = c(
    expected_summary_rows,
    0L,
    0L,
    0L,
    0L,
    N_ANALYSIS_YEARS,
    NA_integer_
  ),
  actual = c(
    nrow(algorithm_summary),
    algorithm_sums[abs(normalized_sum - 100) > 1e-8, .N],
    ensemble_sums[abs(ensemble_sum - 100) > 1e-8, .N],
    algorithm_summary[!is.finite(normalized_importance), .N],
    wide[!is.finite(ensemble_importance), .N],
    sum(class_counts$n),
    negative_rf
  )
)

qc[, pass := fifelse(is.na(expected), TRUE, expected == actual)]

fwrite(
  year_class,
  file.path(aud_dir, "Figure2_year_classes.csv")
)

fwrite(
  importance_raw,
  file.path(aud_dir, "Figure2_raw_importance_by_fold_and_year_type.csv")
)

fwrite(
  algorithm_summary[
    ,
    .(
      snow_flow_group,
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
  file.path(aud_dir, "Figure2_algorithm_normalized_importance_by_year_type.csv")
)

fwrite(
  wide[
    ,
    .(
      snow_flow_group,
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
  file.path(aud_dir, "Figure2_ensemble_relative_importance_by_year_type.csv")
)

fwrite(
  data.table(
    setting = c(
      "year_type_definition",
      "aggregation_order",
      "RF_negative_importance_handling",
      "algorithm_normalization",
      "ensemble_weighting",
      "point_definition",
      "whisker_definition",
      "interpretation"
    ),
    value = c(
      paste0(
        "Held-out WY classified using SWE threshold ",
        swe_thr,
        " mm and finalized-reference flow threshold ",
        sprintf("%.6f", flow_thr),
        " MAF"
      ),
      "Mean raw importance across LOYO folds within held-out year type first; normalize second",
      "Negative ranger permutation importance floored at zero before fold averaging",
      "Within held-out year type x algorithm x model; predictor importance sums to 100%",
      "50% RF + 50% GBM after algorithm-specific normalization",
      "Equal-weight RF + GBM ensemble-relative importance",
      "Min-max span of normalized RF and GBM importance; not uncertainty interval",
      "LOYO omission-stability by held-out year type; not class-specific causal attribution"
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
  "SWE classification threshold: ",
  sprintf("%.1f", swe_thr),
  " mm\n",
  sep = ""
)
cat(
  "Flow classification threshold: ",
  sprintf("%.6f", flow_thr),
  " MAF\n",
  sep = ""
)
cat(
  "Raw negative ranger permutation-importance values floored at zero: ",
  negative_rf,
  "\n",
  sep = ""
)

cat("\nSnow-flow class counts:\n")
print(class_counts)

cat("\nEqual-weight RF + GBM ensemble-relative importance by year type (%):\n")
print(
  wide[
    order(
      snow_flow_group,
      model_id,
      match(predictor, predictor_order)
    ),
    .(
      snow_flow_group,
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
