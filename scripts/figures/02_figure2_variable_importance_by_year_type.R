# FIGURE 02 ====================================================================
# VARIABLE IMPORTANCE BY SNOW-FLOW YEAR TYPE
#
# Purpose:
#   Preserve the four approved snow-flow year-type panels while replacing the
#   low-contrast point/whisker display with 100% stacked composition bars.
#   Each M0-M3 bar shows the equal-weight RF + GBM relative importance.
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
#   * four panels = held-out snow-flow year type
#   * horizontal 100% stacked bars = M0-M3 model configurations
#   * fill = predictor; each model bar sums to 100%
#   * labels = ensemble-relative importance >= 8%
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
# Plot data and labels
# -----------------------------------------------------------------------------

predictor_order <- c("SWE_Ap1st", "PDSI_sept", "PCPN_spg", "Tmax_spg", "Tmin_spg")
predictor_labels <- c(
  "SWE_Ap1st" = "April 1 SWE", "PDSI_sept" = "September PDSI",
  "PCPN_spg" = "April-June PCPN", "Tmax_spg" = "April-June Tmax",
  "Tmin_spg" = "April-June Tmin"
)

pred_cols <- c(
  "April 1 SWE" = "#1f78b4",
  "September PDSI" = "#e31a1c",
  "April-June PCPN" = "#cab2d6",
  "April-June Tmax" = "#33a02c",
  "April-June Tmin" = "#b2df8a",
  "October-March PCPN" = "#a6cee3",
  "September SPI-12" = "#ff7f00"
)

legend_order <- unname(predictor_labels[predictor_order])
model_labels <- c(
  "M0" = "M0\nSWE only",
  "M1" = "M1 = M0\n+ September PDSI",
  "M2" = "M2 = M1\n+ April-June PCPN",
  "M3" = "M3 = M2\n+ April-June temperature"
)

label_threshold <- 8
plot_dt <- copy(wide)
plot_dt[, predictor := factor(predictor, levels = predictor_order,
                              labels = predictor_labels[predictor_order])]
plot_dt[, model_id := factor(model_id, levels = model_ids)]
plot_dt[, snow_flow_group := factor(snow_flow_group, levels = class_levels)]
setorder(plot_dt, snow_flow_group, model_id, predictor)
plot_dt[, ymax := cumsum(ensemble_importance), by = .(snow_flow_group, model_id)]
plot_dt[, ymin := ymax - ensemble_importance]
plot_dt[, label_y := ymin + ensemble_importance / 2]
plot_dt[, label := fifelse(ensemble_importance >= label_threshold,
                           sprintf("%.0f%%", ensemble_importance), NA_character_)]
plot_dt[, text_col := fifelse(
  as.character(predictor) %in% c("April-June PCPN", "April-June Tmin"),
  "black", "white"
)]

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------

p <-
  ggplot(plot_dt, aes(x = model_id, y = ensemble_importance, fill = predictor)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.92,
           color = NA, linewidth = 0) +
  geom_label(data = plot_dt[!is.na(label)],
             aes(x = model_id, y = label_y, label = label,
                 fill = predictor, color = text_col),
             inherit.aes = FALSE, size = 2.5, fontface = "bold",
             linewidth = 0, label.padding = unit(0.08, "lines"),
             label.r = unit(0.06, "lines"), show.legend = FALSE) +
  coord_flip(ylim = c(0, 100)) +
  facet_wrap(~ snow_flow_group, ncol = 4, drop = FALSE,
             labeller = as_labeller(panel_labeller)) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE, title.position = "left")) + 
  scale_x_discrete(name = NULL, limits = rev(model_ids), labels = model_labels, drop = FALSE) +
  scale_y_continuous(name = "Normalized variable importance (%)",
                     breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  scale_fill_manual("Predictor", values = pred_cols, breaks = legend_order, drop = TRUE) +
  scale_color_identity() +
  sps_theme(11) +
  theme(
    axis.title.x = element_text(size = 11, face = "bold"),
    axis.text.x = element_text(size = 9.2, color = "black"),
    axis.text.y = element_text(size = 8.6, color = "black", lineheight = 0.95),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 10, hjust = 0),
    panel.spacing.x  = unit(1.15, "lines"),
    legend.position = "bottom", 
    legend.direction = "horizontal",
    legend.title = element_text(size = 9.5, face = "bold"),
    legend.text = element_text(size = 8.2),
    legend.key.height = grid::unit(0.3, "cm"),
    legend.key.width = grid::unit(0.8, "cm"),
    legend.spacing.x = unit(0.10, "cm"),
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    plot.margin = margin(5, 5, 0, 5)
  )
  

figure_file <- file.path(
  out_dir,
  sprintf("Figure2_variable_importance_by_snow_flow_group_%d_%d.png",
          ANALYSIS_START, ANALYSIS_END)
)

ggsave(filename = figure_file, plot = p, width = 10.2, height = 3.4,
       units = "in", dpi = 600, bg = "white")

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
      "bar_definition",
      "label_definition",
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
      "Each stacked M0-M3 bar shows equal-weight RF + GBM ensemble-relative importance and sums to 100%",
      "Rounded percentage labels shown only for segments >= 8%; labels are display annotations",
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
