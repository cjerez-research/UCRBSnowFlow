# SUPPLEMENTARY FIGURE S1 =======================================================
# APRIL 1 SWE RECONSTRUCTION DIAGNOSTICS
#
# Reproduces the approved SPS figure:
#   SWErecons_and_diags_1950_2025.png
#
# SPS source:
#   0-SWE-reconstruction.r
#
# Only the canonical data period/results are updated. Panel structure, styling,
# palette, and dimensions follow the approved figure.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(broom)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")

der_dir <- file.path(derived_dir, "01_analysis_dataset")
fit_file <- file.path(der_dir, "01_SWE_reconstruction_model.rds")
calib_file <- file.path(der_dir, "01_SWE_calibration_data.csv")
recon_file <- file.path(der_dir, "01_SWE_reconstruction_full.csv")
cv_file <- file.path(der_dir, "01_SWE_LOOCV_predictions.csv")

required_files <- c(fit_file, calib_file, recon_file, cv_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing Figure S1 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS1")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

fit <- readRDS(fit_file)
recon_df <- fread(calib_file)
swe_back_df <- fread(recon_file)
cv_df <- fread(cv_file)

required_calib <- c(
  "wyears", "SWE_Ap1st_obs",
  "PCPN_fall_wint", "Tmin_fall_wint", "Tmax_fall_wint"
)
if (length(setdiff(required_calib, names(recon_df)))) {
  stop("Figure S1 calibration file has an unexpected schema.")
}

aug <- broom::augment(fit)

fit_pcp <- lm(SWE_Ap1st_obs ~ PCPN_fall_wint, data = recon_df)
r_pcp <- cor(
  recon_df$SWE_Ap1st_obs,
  recon_df$PCPN_fall_wint,
  use = "complete.obs"
)

label_pcp <- paste0(
  "R = ", sprintf("%.2f", r_pcp), "\n",
  "y = ", sprintf("%.1f", coef(fit_pcp)[1]), " + ",
  sprintf("%.2f", coef(fit_pcp)[2]), "x; ",
  "adj. R² = ", sprintf("%.2f", summary(fit_pcp)$adj.r.squared)
)

theme_diag <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.45),
      panel.grid.major = element_line(
        color = "grey85", linewidth = 0.25, linetype = "dotted"
      ),
      panel.grid.minor = element_line(
        color = "grey92", linewidth = 0.20, linetype = "dotted"
      ),
      text = element_text(color = "black"),
      plot.title = element_text(
        face = "bold", size = base_size, hjust = 0.5,
        margin = margin(b = 3)
      ),
      axis.title = element_text(
        face = "plain", size = base_size * 0.90, color = "black"
      ),
      axis.title.x = element_text(margin = margin(t = 4)),
      axis.title.y = element_text(margin = margin(r = 4)),
      axis.text = element_text(
        face = "plain", size = base_size * 0.95, color = "black"
      ),
      axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5),
      axis.text.y = element_text(angle = 0, hjust = 0.5, vjust = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      axis.ticks.length = unit(2.2, "pt"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size * 0.85),
      legend.text = element_text(face = "plain", size = base_size * 0.80),
      plot.margin = margin(4, 5, 4, 5)
    )
}

p_scatter <- ggplot(
  recon_df,
  aes(x = PCPN_fall_wint, y = SWE_Ap1st_obs)
) +
  geom_point(
    shape = 21, size = 2.8,
    fill = "#df65b0", color = "black",
    stroke = 0.35, alpha = 0.9
  ) +
  geom_smooth(
    method = "lm",
    colour = "#525252",
    fill = "#bdbdbd",
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = min(recon_df$PCPN_fall_wint, na.rm = TRUE),
    y = max(recon_df$SWE_Ap1st_obs, na.rm = TRUE),
    label = label_pcp,
    hjust = 0,
    vjust = 1,
    size = 3.2
  ) +
  labs(
    x = "October-March precipitation (mm)",
    y = "April 1 SWE (mm w.e.)",
    title = "SWE-precipitation relation"
  ) +
  theme_diag(11)

p_resid <- ggplot(aug, aes(x = .fitted, y = .resid)) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey60",
    linewidth = 0.4
  ) +
  geom_point(
    shape = 21, fill = "#df65b0", color = "black",
    stroke = 0.35, size = 2.6, alpha = 0.9
  ) +
  geom_smooth(
    method = "loess",
    se = FALSE,
    colour = "#525252",
    linewidth = 0.7
  ) +
  labs(
    x = "Fitted April 1 SWE (mm w.e.)",
    y = "Residual (mm)",
    title = "Residuals versus fitted values"
  ) +
  theme_diag(11)

p_qq <- ggplot(aug, aes(sample = .resid)) +
  stat_qq(
    shape = 21, fill = "#df65b0", color = "black",
    stroke = 0.35, size = 2.6, alpha = 0.9
  ) +
  stat_qq_line(colour = "#525252", linewidth = 0.6) +
  labs(
    x = "Theoretical quantiles",
    y = "Empirical quantiles",
    title = "Normal Q-Q plot"
  ) +
  theme_diag(11)

swe_obs_df <- recon_df[
  wyears >= SWE_CALIBRATION_START & wyears <= SWE_CALIBRATION_END
]

p_back <- ggplot() +
  geom_ribbon(
    data = swe_back_df[
      wyears >= ANALYSIS_START & wyears <= ANALYSIS_END
    ],
    aes(x = wyears, ymin = SWE_Ap1st_lwr95, ymax = SWE_Ap1st_upr95),
    fill = "grey75",
    alpha = 0.55
  ) +
  geom_line(
    data = swe_back_df[
      wyears >= ANALYSIS_START & wyears <= ANALYSIS_END
    ],
    aes(x = wyears, y = SWE_Ap1st),
    color = "#525252",
    linetype = 5,
    linewidth = 0.55
  ) +
  geom_line(
    data = swe_obs_df,
    aes(x = wyears, y = SWE_Ap1st_obs),
    linetype = 5,
    color = "#df65b0",
    linewidth = 0.55
  ) +
  geom_point(
    data = swe_obs_df,
    aes(x = wyears, y = SWE_Ap1st_obs),
    shape = 21,
    fill = "#df65b0",
    color = "black",
    stroke = 0.35,
    size = 2.6,
    alpha = 0.9
  ) +
  scale_x_continuous(
    breaks = seq(ANALYSIS_START, ANALYSIS_END, by = 10),
    limits = c(ANALYSIS_START, ANALYSIS_END)
  ) +
  scale_y_continuous(
    limits = c(0, 800),
    breaks = seq(0, 800, by = 200)
  ) +
  labs(
    y = "April 1 SWE (mm w.e.)",
    x = NULL,
    title = paste0(
      "Observed (", SWE_CALIBRATION_START, "-", SWE_CALIBRATION_END,
      ") and reconstructed (", ANALYSIS_START, "-", ANALYSIS_END,
      ") April 1 SWE with 95% prediction interval"
    )
  ) +
  theme_diag(11)

diags <- ggpubr::ggarrange(
  p_scatter,
  p_resid,
  p_qq,
  ncol = 3,
  labels = c("a)", "b)", "c)"),
  font.label = list(size = 7, face = "bold")
)

fig <- ggpubr::ggarrange(
  diags,
  p_back,
  ncol = 1,
  heights = c(0.85, 0.95),
  labels = c("", "d)"),
  font.label = list(size = 7, face = "bold")
)

figure_file <- file.path(
  supp_out,
  sprintf("FigureS1_SWE_reconstruction_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = figure_file,
  plot = fig,
  width = 8.5,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)

cv_metrics <- data.table(
  n = nrow(cv_df),
  RMSE_mm = sqrt(mean((cv_df$pred - cv_df$obs)^2)),
  MAE_mm = mean(abs(cv_df$pred - cv_df$obs)),
  Bias_mm = mean(cv_df$pred - cv_df$obs),
  R = cor(cv_df$pred, cv_df$obs)
)

fwrite(cv_metrics, file.path(aud_out, "FigureS1_SWE_LOOCV_metrics.csv"))
fwrite(
  data.table(
    metric = c("PCPN_R", "PCPN_adj_R2"),
    value = c(r_pcp, summary(fit_pcp)$adj.r.squared)
  ),
  file.path(aud_out, "FigureS1_panel_a_metrics.csv")
)

cat("\nFigure S1 reproduced successfully.\n")
cat("Figure:\n  ", figure_file, "\n", sep = "")
cat("\nSWE reconstruction LOOCV metrics:\n")
print(cv_metrics)
