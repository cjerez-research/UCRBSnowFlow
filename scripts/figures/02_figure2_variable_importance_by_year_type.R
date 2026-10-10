# FIGURE 02 ====================================================================
# REPRODUCE APPROVED SPS VARIABLE-IMPORTANCE FIGURE BY SNOW-FLOW YEAR TYPE
#
# SPS source:
#   7-VarImp.r, "VARIABLE IMPORTANCE BY SNOW-FLOW YEAR TYPE"
#
# Interpretation is unchanged: each LOYO fit is trained without the held-out
# year. Grouping importance by the held-out year's snow-flow class is therefore
# a stability-to-omission diagnostic, not class-specific variable attribution.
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
  stop("Missing Figure 2 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

out_dir <- file.path(figure_dir, "main")
aud_dir <- file.path(audit_dir, "figures", "Figure2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

year_class <- as_tibble(dat) %>%
  transmute(
    held_out_wy = wyears,
    snow_flow_group = sps_four_class(
      SWE_Ap1st, Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    )
  ) %>%
  mutate(
    snow_flow_group = factor(
      snow_flow_group,
      levels = c(
        "High SWE-High flow",
        "Paradox Dry",
        "Low SWE-Low flow",
        "Paradox Wet"
      ),
      labels = c(
        "a) High SWE-High flow",
        "b) Paradox Dry",
        "c) Low SWE-Low flow",
        "d) Paradox Wet"
      )
    )
  )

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
  model_id %in% c("M0", "M1", "M2", "M3"),
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "RF",
    raw_importance = permutation_importance
  )
]
gbm_norm <- gbm[
  model_id %in% c("M0", "M1", "M2", "M3"),
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "GBM",
    raw_importance = relative_influence
  )
]

importance <- rbindlist(list(rf_norm, gbm_norm), use.names = TRUE)

# GBM relative influence is non-negative. Ranger permutation importance can be
# slightly negative for noise variables. The approved SPS figure displays
# normalized importance on a 0-100 contribution scale, so negative permutation
# importance is treated as zero before within-fold normalization.
importance[, importance_nonnegative := pmax(raw_importance, 0)]
importance[, normalization_sum := sum(importance_nonnegative),
           by = .(algorithm, model_id, held_out_wy)]

zero_cases <- importance[normalization_sum <= 0,
                         unique(.SD),
                         .SDcols = c("algorithm", "model_id", "held_out_wy")]
if (nrow(zero_cases)) {
  print(zero_cases)
  stop("At least one algorithm/model/fold has zero total non-negative importance.")
}

importance[, importance := 100 * importance_nonnegative / normalization_sum]
importance[, c("importance_nonnegative", "normalization_sum") := NULL]

importance <- merge(
  importance,
  as.data.table(year_class),
  by = "held_out_wy",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(importance$snow_flow_group)) {
  stop("At least one importance row could not be assigned a snow-flow class.")
}

predictor_levels <- c(
  "Tmin_spg",
  "Tmax_spg",
  "PCPN_spg",
  "PDSI_sept",
  "SWE_Ap1st"
)
predictor_labels <- c(
  "April-June\nTmin",
  "April-June\nTmax",
  "April-June\nPCPN",
  "September\nPDSI",
  "April 1 SWE"
)

plot_dt <- as_tibble(importance) %>%
  mutate(
    model_id = factor(model_id, levels = c("M0", "M1", "M2", "M3")),
    predictor = factor(
      predictor,
      levels = predictor_levels,
      labels = predictor_labels
    )
  )

if (anyNA(plot_dt$predictor)) {
  stop("Unexpected predictor encountered in Figure 2 M0-M3 importance data.")
}

facet_counts <- year_class %>%
  count(snow_flow_group, .drop = FALSE) %>%
  mutate(
    facet_label = paste0(
      as.character(snow_flow_group),
      "\n(n = ", n, ")"
    )
  )

facet_labeller <- setNames(
  facet_counts$facet_label,
  as.character(facet_counts$snow_flow_group)
)

p <- ggplot(
  plot_dt,
  aes(x = predictor, y = importance, color = model_id, fill = model_id)) +
  geom_boxplot(
    aes(group = interaction(predictor, model_id)),
    # width = 1,
    outlier.shape = NA,
    staplewidth = 0.7,
    linewidth = 0.2,
    alpha = 0.70,
    position = position_dodge2(width = 0.75, preserve = "single")
  ) +
  coord_flip() +
  facet_wrap(
    ~ snow_flow_group,
    ncol = 4,
    drop = FALSE,
    labeller = as_labeller(facet_labeller)
  ) +
  scale_color_manual(
    name = "Configuration",
    values = SPS_RUN_COLORS,
    drop = FALSE
  ) +
  scale_fill_manual(
    name = "Configuration",
    values = scales::alpha(SPS_RUN_COLORS, 0.35),
    drop = FALSE
  ) +
  scale_y_continuous(
    name = paste0(
      "\u2190 Less important | More important \u2192",
      "\nNormalized variable importance (%)"
    ),
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    expand = expansion(mult = c(0.01, 0.04))
  ) +
  labs(x = NULL) +
  guides(
    color = guide_legend(
      order = 1, nrow = 1,
      override.aes = list(alpha = 1, linewidth = 1)
    ),
    fill = guide_legend(
      order = 1, nrow = 1,
      override.aes = list(alpha = 0.70)
    )
  ) +
  sps_theme(11) +
  theme(
    axis.title.x = element_text(size = 11, face = "bold"),
    axis.title.y = element_text(size = 10, face = "plain"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    # legend.key.size = unit(1, "cm"),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width = unit(1.4, "cm"),
    # legend.margin = margin(t = -4, unit = "pt"),
    # legend.box.margin = margin(t = -6, unit = "pt"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0),
    plot.margin = margin(5, 5, 0, 5)
  )

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure2_variable_importance_by_snow_flow_group_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 8.6,
  height = 3.0,
  units = "in",
  dpi = 600,
  bg = "white"
)

negative_rf <- rf_norm[raw_importance < 0, .N]
qc <- data.table(
  check = c(
    "expected_models",
    "year_coverage",
    "algorithms",
    "normalized_importance_finite",
    "normalized_fold_sums",
    "negative_RF_raw_importance_count"
  ),
  expected = c(4L, N_ANALYSIS_YEARS, 2L, 0L, 0L, NA_integer_),
  actual = c(
    uniqueN(importance$model_id),
    uniqueN(importance$held_out_wy),
    uniqueN(importance$algorithm),
    importance[!is.finite(importance), .N],
    importance[
      ,
      .(s = sum(importance)),
      by = .(algorithm, model_id, held_out_wy)
    ][abs(s - 100) > 1e-8, .N],
    negative_rf
  )
)
qc[, pass := fifelse(is.na(expected), TRUE, expected == actual)]

fwrite(
  importance,
  file.path(aud_dir, "Figure2_normalized_importance_by_fold.csv")
)
fwrite(qc, file.path(aud_dir, "Figure2_hard_QC.csv"))

cat("\nFigure 2 reproduced successfully.\n")
cat("Raw negative ranger permutation-importance values floored at zero: ",
    negative_rf, "\n", sep = "")
cat("Figure:\n  ", figure_file, "\n", sep = "")
