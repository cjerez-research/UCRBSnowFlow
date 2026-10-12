# SUPPLEMENTARY FIGURE S3 CANDIDATE ============================================
# VARIABLE IMPORTANCE, M0-M5
#
# Candidate visual only. Uses the SAME fold-normalized importance values as the
# current Figure S3; bars summarize the mean normalized importance across LOYO
# folds. Because each fold sums to 100% within algorithm x model, the fold mean
# also sums to 100% across predictors.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) stop("Run this script from the UCRBSnowFlow repository root.")
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "model_registry.R"))

rf_file <- file.path(metric_dir, "05_RF_LOYO", "05_RF_LOYO_variable_importance_by_fold.rds")
gbm_file <- file.path(metric_dir, "06_GBM_LOYO", "06_GBM_LOYO_variable_importance_by_fold.rds")
missing_files <- c(rf_file, gbm_file)[!file.exists(c(rf_file, gbm_file))]
if (length(missing_files)) stop("Missing Figure S3 input(s):\n  ", paste(missing_files, collapse = "\n  "))

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS3_candidates")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

model_ids <- paste0("M", 0:5)
rf <- as.data.table(readRDS(rf_file))
gbm <- as.data.table(readRDS(gbm_file))

rf_dt <- rf[model_id %in% model_ids,
            .(model_id, held_out_wy, predictor, algorithm = "RF",
              raw_importance = as.numeric(permutation_importance))]
gbm_dt <- gbm[model_id %in% model_ids,
              .(model_id, held_out_wy, predictor, algorithm = "GBM",
                raw_importance = as.numeric(relative_influence))]
importance <- rbindlist(list(rf_dt, gbm_dt), use.names = TRUE)
if (importance[, any(!is.finite(raw_importance))]) stop("Figure S3 raw importance contains non-finite values.")

negative_rf <- importance[algorithm == "RF" & raw_importance < 0, .N]
importance[, importance_nonnegative := fifelse(algorithm == "RF", pmax(raw_importance, 0), raw_importance)]
importance[, norm_sum := sum(importance_nonnegative), by = .(algorithm, model_id, held_out_wy)]
if (importance[norm_sum <= 0, .N]) stop("Figure S3 contains a fold with zero total non-negative importance.")
importance[, importance := 100 * importance_nonnegative / norm_sum]

summary_dt <- importance[, .(
  mean_importance = mean(importance),
  median_importance = median(importance),
  q25 = quantile(importance, 0.25),
  q75 = quantile(importance, 0.75)
), by = .(model_id, algorithm, predictor)]

sum_check <- summary_dt[, .(sum_mean = sum(mean_importance)), by = .(model_id, algorithm)]
if (sum_check[abs(sum_mean - 100) > 1e-8, .N]) stop("Mean normalized importance does not sum to 100%.")

predictor_order <- c("SWE_Ap1st", "PDSI_sept", "PCPN_spg", "Tmax_spg",
                     "Tmin_spg", "PCPN_fall_wint", "SPI12_sept")
predictor_labels <- c(
  "SWE_Ap1st" = "April 1 SWE", "PCPN_fall_wint" = "October-March PCPN",
  "PDSI_sept" = "September PDSI", "SPI12_sept" = "September SPI-12",
  "PCPN_spg" = "April-June PCPN", "Tmax_spg" = "April-June Tmax",
  "Tmin_spg" = "April-June Tmin"
)

summary_dt[, model_id := factor(model_id, levels = model_ids)]
summary_dt[, algorithm := factor(algorithm, levels = c("GBM", "RF"))]

# -----------------------------------------------------------------------------
# OPTION B: 100% stacked horizontal composition bars
# Labels are shown only for predictor shares >= 5% to avoid clutter.
# Percentage labels use predictor-matched text colors with a white halo.
# -----------------------------------------------------------------------------

plot_b <- copy(summary_dt)
plot_b[, predictor := factor(predictor, levels = predictor_order,
                             labels = predictor_labels[predictor_order])]

pred_cols <- c(
  "April 1 SWE" = "#1F78B4",
  "September PDSI" = "#E68613",
  "April-June PCPN" = "#33A02C",
  "April-June Tmax" = "#D95F02",
  "April-June Tmin" = "#C8B400",
  "October-March PCPN" = "#4DB6C8",
  "September SPI-12" = "#8E63C7"
)

legend_order <- c(
  "April 1 SWE", "September PDSI", "April-June PCPN", "April-June Tmax",
  "April-June Tmin", "October-March PCPN", "September SPI-12"
)

label_cols <- c(
  "April 1 SWE" = "#0B4F7A",
  "September PDSI" = "#8A4F00",
  "April-June PCPN" = "#176B22",
  "April-June Tmax" = "#8F3900",
  "April-June Tmin" = "#756900",
  "October-March PCPN" = "#146273",
  "September SPI-12" = "#5E3A92"
)

# Compute label positions explicitly so percentages align exactly with the
# stacked segments. The stack follows the narrative predictor order.
plot_b[, predictor := factor(as.character(predictor), levels = legend_order)]
setorder(plot_b, model_id, algorithm, predictor)
plot_b[, ymax := cumsum(mean_importance), by = .(model_id, algorithm)]
plot_b[, ymin := ymax - mean_importance]
plot_b[, label_y := ymin + mean_importance / 2]
plot_b[, label := fifelse(mean_importance >= 5, sprintf("%.0f%%", mean_importance), NA_character_)]
plot_b[, label_color := label_cols[as.character(predictor)]]

plot_b[, label := fifelse(mean_importance >= 5, sprintf("%.0f%%", mean_importance), NA_character_)]
plot_b[, text_col := fifelse(
  as.character(predictor) %in% c("October-March PCPN", "April-June Tmin"),
  "black", "white"
)]

p <- ggplot(plot_b, aes(x = algorithm, y = mean_importance, fill = predictor)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.94,
           color = NA, linewidth = 0) +
  geom_label(
    data = plot_b[!is.na(label)],
    aes(x = algorithm, y = label_y, label = label, fill = predictor, color = text_col),
    inherit.aes = FALSE,
    size = 3.0, fontface = "bold",
    label.size = 0,
    label.padding = unit(0.10, "lines"),
    label.r = unit(0.08, "lines"),
    show.legend = FALSE
  ) +
  coord_flip() +
  facet_wrap(~ model_id, ncol = 3) +
  scale_fill_manual("Predictor", values = pred_cols, breaks = legend_order, drop = FALSE) +
  scale_color_identity() +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Normalized variable importance (%)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 10, color = "black"),
        axis.text.y = element_text(size = 9.5, color = "black"),
        axis.title.x = element_text(size = 10, face = "bold"),
        strip.text = element_text(size = 9, face = "bold"),
        strip.background = element_blank(), panel.spacing.x = unit(1, "lines"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7.6),
        legend.key.height = unit(0.28, "cm"), legend.key.width = unit(0.50, "cm"),
        legend.spacing.x = unit(0.12, "cm"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(color = "#bdbdbd", linetype = "dashed", linewidth = 0.15),
        plot.margin = margin(5, 5, 0, 5)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "left"))

p

figure_file <- file.path(supp_out,
  sprintf("FigureS3_candidate_B_stacked_composition_%d_%d.png", ANALYSIS_START, ANALYSIS_END))
ggsave(figure_file, p, width = 6, height = 3.8, units = "in", dpi = 600, bg = "white")

fwrite(summary_dt, file.path(aud_out, "FigureS3_candidate_summary.csv"))
cat("\nFigure S3 candidate B reproduced successfully.\n")
cat("Raw negative ranger permutation-importance values floored at zero: ", negative_rf, "\n", sep = "")
cat("Figure:\n  ", figure_file, "\n", sep = "")
