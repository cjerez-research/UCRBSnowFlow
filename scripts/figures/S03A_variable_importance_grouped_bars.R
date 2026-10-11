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

predictor_order <- c("SWE_Ap1st", "PCPN_fall_wint", "PDSI_sept", "SPI12_sept",
                     "PCPN_spg", "Tmax_spg", "Tmin_spg")
predictor_labels <- c(
  "SWE_Ap1st" = "April 1 SWE", "PCPN_fall_wint" = "October-March PCPN",
  "PDSI_sept" = "September PDSI", "SPI12_sept" = "September SPI-12",
  "PCPN_spg" = "April-June PCPN", "Tmax_spg" = "April-June Tmax",
  "Tmin_spg" = "April-June Tmin"
)

summary_dt[, model_id := factor(model_id, levels = model_ids)]
summary_dt[, algorithm := factor(algorithm, levels = c("GBM", "RF"))]

# -----------------------------------------------------------------------------
# OPTION A: grouped horizontal bars, preserving the approved 2 x 3 model layout
# -----------------------------------------------------------------------------

plot_a <- copy(summary_dt)
plot_a[, predictor := factor(predictor, levels = rev(predictor_order),
                             labels = rev(predictor_labels[predictor_order]))]

alg_cols <- c("GBM" = "#762A83", "RF" = "#1B7837")

p <- ggplot(plot_a, aes(x = predictor, y = mean_importance, fill = algorithm)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62,
           color = "black", linewidth = 0.20) +
  coord_flip() +
  facet_wrap(~ model_id, ncol = 3) +
  scale_fill_manual("Model", values = alg_cols) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.01, 0.03))) +
  labs(x = NULL, y = paste0("\u2190 Less important | More important \u2192",
                            "\nNormalized variable importance (%)")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 10, color = "black"),
        axis.text.y = element_text(size = 9, color = "black"),
        axis.title.x = element_text(size = 10, face = "bold"),
        strip.text = element_text(size = 9, face = "bold"),
        strip.background = element_blank(), panel.spacing.x = unit(1, "lines"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 9),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        panel.grid.minor = element_line(color = "#bdbdbd", linetype = "dashed", linewidth = 0.1),
        panel.grid.major = element_line(color = "#969696", linetype = "dashed", linewidth = 0.1),
        plot.margin = margin(5, 5, 0, 5))

figure_file <- file.path(supp_out,
  sprintf("FigureS3_candidate_A_grouped_bars_%d_%d.png", ANALYSIS_START, ANALYSIS_END))
ggsave(figure_file, p, width = 6, height = 3.8, units = "in", dpi = 600, bg = "white")

fwrite(summary_dt, file.path(aud_out, "FigureS3_candidate_summary.csv"))
cat("\nFigure S3 candidate A reproduced successfully.\n")
cat("Raw negative ranger permutation-importance values floored at zero: ", negative_rf, "\n", sep = "")
cat("Figure:\n  ", figure_file, "\n", sep = "")
