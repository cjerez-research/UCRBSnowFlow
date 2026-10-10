# SUPPLEMENTARY FIGURE S3 =======================================================
# VARIABLE IMPORTANCE BY TREE-BASED ALGORITHM AND MODEL CONFIGURATION
#
# Reproduces the approved SPS figure:
#   VarImp_M0-M5<period>.png
#
# SPS source:
#   7-VarImp.r
#
# This is intentionally the SAME six-panel boxplot figure. The only changes are
# the canonical WY1950-2026 LOYO outputs and the final M0-M5 model definitions.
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
source(file.path(repo_root, "R", "model_registry.R"))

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
  stop("Missing Figure S3 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS3")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

model_ids <- paste0("M", 0:5)
registry <- build_model_registry()[model_id %in% model_ids]

rf <- as.data.table(readRDS(rf_file))
gbm <- as.data.table(readRDS(gbm_file))

rf_dt <- rf[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "RF",
    raw_importance = as.numeric(permutation_importance)
  )
]

gbm_dt <- gbm[
  model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    predictor,
    algorithm = "GBM",
    raw_importance = as.numeric(relative_influence)
  )
]

importance <- rbindlist(list(rf_dt, gbm_dt), use.names = TRUE)

if (importance[, any(!is.finite(raw_importance))]) {
  stop("Figure S3 raw importance contains non-finite values.")
}

negative_rf <- importance[
  algorithm == "RF" & raw_importance < 0,
  .N
]

importance[
  ,
  importance_nonnegative := fifelse(
    algorithm == "RF",
    pmax(raw_importance, 0),
    raw_importance
  )
]

importance[
  ,
  norm_sum := sum(importance_nonnegative),
  by = .(algorithm, model_id, held_out_wy)
]

if (importance[norm_sum <= 0, .N]) {
  stop("Figure S3 contains a fold with zero total non-negative importance.")
}

importance[
  ,
  importance := 100 * importance_nonnegative / norm_sum
]

predictor_levels <- c(
  "Tmin_spg",
  "Tmax_spg",
  "PCPN_spg",
  "PDSI_sept",
  "SPI12_sept",
  "PCPN_fall_wint",
  "SWE_Ap1st"
)

predictor_labels <- c(
  "April-June Tmin",
  "April-June Tmax",
  "April-June PCPN",
  "September PDSI",
  "September SPI-12",
  "October-March PCPN",
  "April 1 SWE"
)

plot_dt <- importance[
  ,
  .(
    model_id = factor(model_id, levels = model_ids),
    held_out_wy,
    predictor = factor(
      predictor,
      levels = predictor_levels,
      labels = predictor_labels
    ),
    algorithm = factor(algorithm, levels = c("GBM", "RF")),
    importance
  )
]

if (anyNA(plot_dt$predictor)) {
  stop("Unexpected predictor encountered in Figure S3.")
}

color_model <- c("GBM" = "#40004b", "RF" = "#00441b")
fill_model <- c("GBM" = "#e7d4e8", "RF" = "#d9f0d3")

text_size <- 11
custom_theme <- theme_bw(base_size = text_size) +
  theme(
    text = element_text(size = text_size),
    axis.text.x = element_text(
      size = text_size - 1, vjust = 0.5, hjust = 0.5, color = "black"
    ),
    axis.text.y = element_text(size = 0.8 * text_size, color = "black"),
    axis.title = element_text(size = text_size, face = "bold"),
    axis.title.x = element_text(size = text_size - 1, face = "bold"),
    axis.title.y = element_text(size = text_size - 1, face = "plain"),
    plot.title = element_text(size = text_size, hjust = 0.5, face = "bold"),
    axis.ticks = element_line(linewidth = 0.2),
    strip.text = element_text(size = 0.8 * text_size, face = "bold"),
    strip.background = element_blank(),
    panel.spacing.x = unit(1, "lines"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(0.8, "cm"),
    legend.key.height = unit(0.3, "cm"),
    legend.key.width = unit(0.8, "cm"),
    legend.background = element_blank(),
    legend.title = element_text(size = 0.8 * text_size, face = "bold"),
    legend.text = element_text(size = 0.8 * text_size),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
    panel.grid.minor = element_line(
      color = "#bdbdbd", linetype = "dashed", linewidth = 0.1
    ),
    panel.grid.major = element_line(
      color = "#969696", linetype = "dashed", linewidth = 0.1
    ),
    legend.margin = margin(t = -4, unit = "pt"),
    legend.box.margin = margin(t = -6, unit = "pt"),
    plot.margin = margin(5, 5, 0, 5)
  )

p <- ggplot(
  plot_dt,
  aes(x = predictor, y = importance)
) +
  geom_boxplot(
    aes(color = algorithm, fill = algorithm),
    width = 1,
    outlier.shape = NA,
    staplewidth = 0.7,
    linewidth = 0.25,
    alpha = 0.70,
    position = position_dodge2(width = 0.75, preserve = "single")
  ) +
  coord_flip() +
  facet_wrap(~ model_id, ncol = 3) +
  labs(
    x = NULL,
    y = paste0(
      "\u2190 Less important | More important \u2192",
      "\nNormalized variable importance (%)"
    )
  ) +
  scale_color_manual("Model", values = color_model) +
  scale_fill_manual("Model", values = fill_model) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    expand = expansion(mult = c(0.01, 0.03))
  ) +
  custom_theme

figure_file <- file.path(
  supp_out,
  sprintf("FigureS3_variable_importance_M0_M5_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 6,
  height = 3.8,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  importance[
    ,
    .(
      model_id,
      held_out_wy,
      predictor,
      algorithm,
      raw_importance,
      importance
    )
  ],
  file.path(aud_out, "FigureS3_normalized_importance_by_fold.csv")
)

fwrite(
  importance[
    ,
    .(
      median = median(importance),
      q25 = quantile(importance, 0.25),
      q75 = quantile(importance, 0.75)
    ),
    by = .(model_id, algorithm, predictor)
  ],
  file.path(aud_out, "FigureS3_importance_summary.csv")
)

cat("\nFigure S3 reproduced successfully.\n")
cat(
  "Raw negative ranger permutation-importance values floored at zero: ",
  negative_rf, "\n",
  sep = ""
)
cat("Figure:\n  ", figure_file, "\n", sep = "")
