# SUPPLEMENTARY FIGURE S10 =====================================================
# INTEGRATED SENSITIVITY SUMMARY
#
# Figure-only script. No sensitivity analysis is recalculated here.
# Reads the tidy outputs written by:
#   scripts/sensitivity/11_paradox_thresholds.R
#   scripts/sensitivity/12_serial_persistence.R
#
# Layout:
#   a) Hydroclimatic contrast sensitivity      b) Paradox-year membership
#   c) Serial dependence (three ACF facets across one row)
#   d) LOYO versus blocked-LOYO skill
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggpubr)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from within the UCRBSnowFlow repository.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

s11_dir <- file.path(metric_dir, "sensitivity", "11_paradox_thresholds")
s12_dir <- file.path(metric_dir, "sensitivity", "12_serial_persistence")

contrast_file <- file.path(s11_dir, "11_paired_hydroclimate_contrasts.csv")
membership_file <- file.path(s11_dir, "11_year_classification_by_definition.csv")
acf_file <- file.path(s12_dir, "12_ACF_lags1to5.csv")
cv_file <- file.path(s12_dir, "12_LOYO_vs_BLOCKED3_metrics.csv")

required_files <- c(contrast_file, membership_file, acf_file, cv_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop(
    "Figure S10 requires completed sensitivity analyses. Missing:\n  ",
    paste(missing_files, collapse = "\n  "),
    "\nRun scripts/sensitivity/11_paradox_thresholds.R and ",
    "scripts/sensitivity/12_serial_persistence.R first."
  )
}

out_dir <- file.path(figure_dir, "supplementary")
aud_dir <- file.path(audit_dir, "figures", "FigureS10")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Shared display settings
# -----------------------------------------------------------------------------

definition_levels <- c(
  "Canonical historical thresholds",
  "Sample median split",
  "Mean split",
  "60/40 percentiles"
)

definition_labels <- c(
  "Canonical historical thresholds" = "Canonical thresholds",
  "Sample median split" = "Sample median",
  "Mean split" = "Mean",
  "60/40 percentiles" = "60/40 percentiles"
)

definition_shapes <- c(
  "Canonical historical thresholds" = 17,
  "Sample median split" = 3,
  "Mean split" = 15,
  "60/40 percentiles" = 16
)

contrast_levels <- c(
  "Paradox Dry - High SWE-High flow",
  "Paradox Wet - Low SWE-Low flow"
)

contrast_cols <- c(
  "Paradox Dry - High SWE-High flow" = SPS_PD,
  "Paradox Wet - Low SWE-Low flow" = SPS_PW
)

contrast_labels <- c(
  "Paradox Dry - High SWE-High flow" = "Dry contrast",
  "Paradox Wet - Low SWE-Low flow" = "Wet contrast"
)

# -----------------------------------------------------------------------------
# a) Hydroclimatic contrast sensitivity
# -----------------------------------------------------------------------------

paired_contrasts <- fread(contrast_file)

needed_a <- c(
  "definition", "variable",
  "PD_minus_HH_mean", "PW_minus_LL_mean"
)
missing_a <- setdiff(needed_a, names(paired_contrasts))
if (length(missing_a)) {
  stop("Panel a input missing columns: ", paste(missing_a, collapse = ", "))
}

contrast_long <- melt(
  paired_contrasts,
  id.vars = c("definition", "variable"),
  measure.vars = c("PD_minus_HH_mean", "PW_minus_LL_mean"),
  variable.name = "comparison",
  value.name = "mean_z_difference"
)

contrast_long[, comparison := factor(
  comparison,
  levels = c("PD_minus_HH_mean", "PW_minus_LL_mean"),
  labels = contrast_levels
)]
contrast_long[, definition := factor(definition, levels = definition_levels)]

variable_levels <- c(
  "April-June PCPN",
  "September PDSI",
  "April-June Tmax",
  "April-June Tmin"
)
contrast_long[, variable := factor(variable, levels = variable_levels)]
contrast_long <- contrast_long[is.finite(mean_z_difference)]

# Separate the two contrasts vertically within each predictor row.
y_lookup <- setNames(seq_along(variable_levels), variable_levels)
contrast_long[, y_base := unname(y_lookup[as.character(variable)])]
contrast_long[, y_plot := y_base + fifelse(
  as.character(comparison) == contrast_levels[1], 0.13, -0.13
)]

p_a <- ggplot(
  contrast_long,
  aes(
    x = mean_z_difference,
    y = y_plot,
    color = comparison,
    shape = definition
  )
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.35, color = "grey45") +
  geom_point(size = 2.7, stroke = 0.8) +
  scale_y_continuous(
    breaks = seq_along(variable_levels),
    labels = variable_levels,
    expand = expansion(add = c(0.45, 0.45))
  ) +
  scale_color_manual(
    values = contrast_cols,
    breaks = contrast_levels,
    labels = contrast_labels,
    name = "Year-type contrast"
  ) +
  scale_shape_manual(
    values = definition_shapes,
    breaks = definition_levels,
    labels = definition_labels,
    name = "Definition"
  ) +
  labs(
    x = "Difference in standardized mean anomaly (z)",
    y = NULL,
    title = "a) Hydroclimatic contrast sensitivity",
    subtitle = paste0(
      "Difference = Paradox Dry - High SWE-High flow (orange) or ",
      "Paradox Wet - Low SWE-Low flow (blue)"
    )
  ) +
  sps_theme(10.5) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 10.5),
    plot.subtitle = element_text(hjust = 0, size = 7.9, color = "grey30"),
    axis.text.y = element_text(size = 9.2),
    axis.text.x = element_text(size = 8.7),
    axis.title.x = element_text(size = 9.5, face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal",
    legend.title = element_text(size = 8.0, face = "bold"),
    legend.text = element_text(size = 7.4),
    legend.key.width = unit(0.45, "cm"),
    legend.key.height = unit(0.30, "cm"),
    plot.margin = margin(4, 4, 2, 4)
  ) +
  guides(
    color = guide_legend(
      order = 1, nrow = 1, byrow = TRUE, title.position = "left"
    ),
    shape = guide_legend(
      order = 2, nrow = 1, byrow = TRUE, title.position = "left"
    )
  )

# -----------------------------------------------------------------------------
# b) Paradox-year membership sensitivity
# -----------------------------------------------------------------------------

membership <- fread(membership_file)

needed_b <- c("definition", "wyears", "year_type")
missing_b <- setdiff(needed_b, names(membership))
if (length(missing_b)) {
  stop("Panel b input missing columns: ", paste(missing_b, collapse = ", "))
}

membership[, paradox_status := fifelse(
  year_type %in% c("Paradox Dry", "Paradox Wet"),
  year_type,
  "Not paradox"
)]
membership[, definition := factor(
  definition,
  levels = rev(definition_levels)
)]

p_b <- ggplot(
  membership,
  aes(x = wyears, y = definition, fill = paradox_status)
) +
  geom_tile(color = "white", linewidth = 0.10) +
  scale_fill_manual(
    values = c(
      "Not paradox" = "grey92",
      "Paradox Dry" = SPS_PD,
      "Paradox Wet" = SPS_PW
    ),
    breaks = c("Not paradox", "Paradox Dry", "Paradox Wet"),
    name = "Classification"
  ) +
  scale_y_discrete(
    labels = c(
      "Canonical historical thresholds" = "Canonical\nhistorical\nthresholds",
      "Sample median split" = "Sample median\nsplit",
      "Mean split" = "Mean\nsplit",
      "60/40 percentiles" = "60/40\npercentiles"
    )
  ) +
  scale_x_continuous(
    breaks = seq(ANALYSIS_START, ANALYSIS_END, 10),
    expand = c(0, 0)
  ) +
  labs(
    x = "Water year",
    y = NULL,
    title = "b) Paradox-year membership sensitivity"
  ) +
  sps_theme(10.5) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 10.5),
    axis.text.y = element_text(size = 8.8),
    axis.text.x = element_text(size = 8.7),
    axis.title.x = element_text(size = 9.5, face = "bold"),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 8.3, face = "bold"),
    legend.text = element_text(size = 7.7),
    legend.key.height = unit(0.30, "cm"),
    legend.key.width = unit(0.50, "cm"),
    plot.margin = margin(4, 4, 2, 4)
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE, title.position = "left"))

# -----------------------------------------------------------------------------
# c) Serial dependence
# -----------------------------------------------------------------------------

acf_dt <- fread(acf_file)

needed_c <- c("series", "lag", "acf", "approx_95_bound")
missing_c <- setdiff(needed_c, names(acf_dt))
if (length(missing_c)) {
  stop("Panel c input missing columns: ", paste(missing_c, collapse = ", "))
}

series_levels <- c(
  "Continuous SWE-flow departure",
  "M0 LOYO median error",
  "M2 LOYO median error"
)
series_labels <- c(
  "Continuous SWE-flow departure" = "Continuous SWE-flow departure",
  "M0 LOYO median error" = "M0 LOYO error",
  "M2 LOYO median error" = "M2 LOYO error"
)
acf_dt[, series := factor(series, levels = series_levels)]

p_c <- ggplot(acf_dt, aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0, linewidth = 0.30, color = "black") +
  geom_hline(
    aes(yintercept = approx_95_bound),
    linetype = 2, linewidth = 0.30, color = "grey45"
  ) +
  geom_hline(
    aes(yintercept = -approx_95_bound),
    linetype = 2, linewidth = 0.30, color = "grey45"
  ) +
  geom_segment(aes(xend = lag, y = 0, yend = acf), linewidth = 0.65) +
  geom_point(size = 2.4) +
  facet_wrap(
    ~series,
    nrow = 1,
    labeller = as_labeller(series_labels)
  ) +
  scale_x_continuous(breaks = 1:5) +
  labs(
    x = "Lag (years)",
    y = "Autocorrelation",
    title = "c) Serial dependence",
    subtitle = "Dashed lines show approximate 95% bounds (±1.96/sqrt(n))"
  ) +
  sps_theme(10.5) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 10.5),
    plot.subtitle = element_text(hjust = 0, size = 8.3, color = "grey30"),
    strip.text = element_text(face = "bold", size = 9.4),
    axis.text = element_text(size = 8.7),
    axis.title = element_text(size = 9.5, face = "bold"),
    panel.grid.minor = element_blank(),
    panel.spacing.x = unit(0.65, "lines"),
    plot.margin = margin(4, 4, 3, 4)
  )

# -----------------------------------------------------------------------------
# d) LOYO versus blocked-LOYO skill
# -----------------------------------------------------------------------------

cv <- fread(cv_file)

needed_d <- c(
  "model_id", "year_group", "validation",
  "RMSE", "R2", "NSE", "KGE"
)
missing_d <- setdiff(needed_d, names(cv))
if (length(missing_d)) {
  stop("Panel d input missing columns: ", paste(missing_d, collapse = ", "))
}

cv_plot <- cv[
  year_group == "Full period" &
    model_id %in% c("M0", "M2"),
  .(model_id, validation, RMSE, R2, NSE, KGE)
]

cv_plot[, validation := factor(
  validation,
  levels = c("LOYO", "BLOCKED3"),
  labels = c("LOYO", "Blocked LOYO (±1 year)")
)]
cv_plot[, model_id := factor(model_id, levels = c("M0", "M2"))]

cv_long <- melt(
  cv_plot,
  id.vars = c("model_id", "validation"),
  measure.vars = c("RMSE", "R2", "NSE", "KGE"),
  variable.name = "metric",
  value.name = "value"
)
cv_long[, metric := factor(metric, levels = c("RMSE", "R2", "NSE", "KGE"))]

metric_labels <- c(
  "RMSE" = "RMSE (MAF)",
  "R2" = "R² (-)",
  "NSE" = "NSE (-)",
  "KGE" = "KGE (-)"
)

p_d <- ggplot(
  cv_long,
  aes(x = model_id, y = value, shape = validation, group = validation)
) +
  geom_point(size = 3.2, position = position_dodge(width = 0.24)) +
  facet_wrap(
    ~metric,
    scales = "free_y",
    nrow = 1,
    labeller = as_labeller(metric_labels)
  ) +
  scale_shape_manual(
    values = c(
      "LOYO" = 17,
      "Blocked LOYO (±1 year)" = 16
    ),
    name = "Validation"
  ) +
  labs(
    x = "Model configuration",
    y = NULL,
    title = "d) Sensitivity to adjacent-year exclusion",
    subtitle = "Blocked LOYO excludes t-1, t, and t+1 from training"
  ) +
  sps_theme(10.5) +
  theme(
    plot.title = element_text(hjust = 0, face = "bold", size = 10.5),
    plot.subtitle = element_text(hjust = 0, size = 8.3, color = "grey30"),
    strip.text = element_text(face = "bold", size = 9.4),
    axis.text = element_text(size = 8.7),
    axis.title.x = element_text(size = 9.5, face = "bold"),
    panel.grid.minor = element_blank(),
    panel.spacing.x = unit(0.65, "lines"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 8.3, face = "bold"),
    legend.text = element_text(size = 8.0),
    legend.key.width = unit(0.45, "cm"),
    legend.key.height = unit(0.32, "cm"),
    plot.margin = margin(4, 4, 3, 4)
  ) +
  guides(shape = guide_legend(nrow = 1, byrow = TRUE, title.position = "left"))

# -----------------------------------------------------------------------------
# Assemble: a) b) / c) / d)
# -----------------------------------------------------------------------------

top_row <- ggpubr::ggarrange(
  p_a, p_b,
  ncol = 2,
  widths = c(1.08, 0.92),
  align = "h"
)

fig <- ggpubr::ggarrange(
  top_row,
  p_c,
  p_d,
  ncol = 1,
  heights = c(1.10, 0.82, 0.78),
  align = "v"
)

figure_file <- file.path(
  out_dir,
  sprintf(
    "FigureS10_sensitivity_summary_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = fig,
  width = 10.0,
  height = 10.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# Figure-only QC and provenance
# -----------------------------------------------------------------------------

qc <- data.table(
  check = c(
    "panel_a_four_definitions",
    "panel_a_four_predictors",
    "panel_b_analysis_years",
    "panel_b_four_definitions",
    "panel_c_three_series",
    "panel_c_lags_1_to_5",
    "panel_d_two_models",
    "panel_d_two_validation_schemes"
  ),
  expected = c(4L, 4L, N_ANALYSIS_YEARS, 4L, 3L, 5L, 2L, 2L),
  actual = c(
    uniqueN(paired_contrasts$definition),
    uniqueN(paired_contrasts$variable),
    uniqueN(membership$wyears),
    uniqueN(membership$definition),
    uniqueN(acf_dt$series),
    uniqueN(acf_dt$lag),
    uniqueN(cv_plot$model_id),
    uniqueN(cv_plot$validation)
  )
)
qc[, pass := expected == actual]
fwrite(qc, file.path(aud_dir, "FigureS10_hard_QC.csv"))

inputs <- data.table(
  panel = c("a", "b", "c", "d"),
  source_file = c(contrast_file, membership_file, acf_file, cv_file)
)
fwrite(inputs, file.path(aud_dir, "FigureS10_inputs.csv"))
writeLines(capture.output(sessionInfo()), file.path(aud_dir, "FigureS10_sessionInfo.txt"))

if (any(!qc$pass)) {
  print(qc)
  stop("Figure S10 failed hard QC.")
}

cat("\nFigure S10 reproduced successfully.\n")
cat("Figure:\n  ", figure_file, "\n", sep = "")
