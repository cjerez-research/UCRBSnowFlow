# FIGURE 04 ====================================================================
# REPRODUCE APPROVED SPS M0-vs-M2 HINDCAST + SCATTER FIGURE
#
# SPS source:
#   9-Fcst_Time-series.r, "Time series + scatter for M0 and M2"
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

ensemble_file <- file.path(
  forecast_dir, "07_RF_GBM_ensemble",
  "07_RF_GBM_ensemble_1000members.rds"
)

required_files <- c(analysis_input_file, ensemble_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing Figure 4 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

out_dir <- file.path(figure_dir, "main")
aud_dir <- file.path(audit_dir, "figures", "Figure4")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

members <- as.data.table(readRDS(ensemble_file))
members <- members[model_id %in% c("M0", "M2")]

expected_rows <- 2L * N_ANALYSIS_YEARS * (RF_N_TREES + GBM_N_MEMBERS)
if (nrow(members) != expected_rows) {
  stop(
    "Unexpected Figure 4 member count: expected ",
    expected_rows, ", found ", nrow(members), "."
  )
}

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

year_class <- dat[, .(
  held_out_wy = wyears,
  type = sps_year_type(
    SWE_Ap1st, Flow_spg,
    swe_median = swe_thr,
    flow_median = flow_thr
  )
)]

members <- merge(
  members,
  year_class,
  by = "held_out_wy",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(members$type)) {
  stop("At least one Figure 4 member lacks a canonical year type.")
}

members[, type := factor(
  type,
  levels = c("Paradox Dry", "Paradox Wet", "Other")
)]

members[, Run := factor(
  model_id,
  levels = c("M0", "M2"),
  labels = c(
    "M0: SWE-only model",
    "M2: selected\nhydroclimatic model"
  )
)]

obs_dt <- unique(
  members[, .(Run, held_out_wy, observed_maf, type)]
)

scatter_dt <- members[, .(
  observed_maf = unique(observed_maf),
  ensemble_median_maf = median(prediction_maf)
), by = .(Run, held_out_wy, type)]

if (scatter_dt[, anyDuplicated(paste(Run, held_out_wy))] != 0L) {
  stop("Figure 4 scatter cases are not unique.")
}

fill_scale <- c(
  "Paradox Dry" = SPS_PD,
  "Paradox Wet" = SPS_PW,
  "Other" = SPS_OTHER
)

last_decade <- floor(ANALYSIS_END / 10) * 10
x_breaks <- seq(ANALYSIS_START, last_decade, by = 10)

p_ts <- ggplot() +
  geom_hline(
    yintercept = flow_thr,
    linetype = 5,
    linewidth = 0.3,
    color = "#000000"
  ) +
  geom_boxplot(
    data = members,
    aes(
      x = held_out_wy,
      y = prediction_maf,
      group = held_out_wy,
      fill = type
    ),
    width = 1,
    outlier.shape = NA,
    linewidth = 0.15,
    color = "grey25",
    staplewidth = 1
  ) +
  geom_point(
    data = obs_dt,
    aes(
      x = held_out_wy,
      y = observed_maf,
      shape = "Observations"
    ),
    size = 2,
    alpha = 0.75,
    stroke = 0.2,
    color = "black",
    fill = SPS_OBS
  ) +
  facet_wrap(~ Run, ncol = 1, strip.position = "right") +
  scale_y_continuous(
    limits = c(0, 20),
    breaks = seq(0, 20, 5)
  ) +
  scale_x_continuous(
    breaks = x_breaks,
    limits = c(ANALYSIS_START - 3, ANALYSIS_END + 3),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    "Year type",
    values = fill_scale,
    drop = FALSE
  ) +
  scale_shape_manual(
    name = NULL,
    values = c("Observations" = 21)
  ) +
  guides(
    shape = guide_legend(
      override.aes = list(
        color = "black",
        fill = SPS_OBS,
        alpha = 1,
        size = 3.5,
        stroke = 0.2
      )
    )
  ) +
  labs(
    x = NULL,
    y = "Hindcast April-July flow (MAF)"
  ) +
  sps_theme(11) +
  theme(
    strip.text = element_blank(),
    axis.title.x = element_text(size = 0.7 * 11, face = "bold"),
    axis.title.y = element_text(size = 0.9 * 11, face = "bold")
  )

label_pos <- min(17, max(scatter_dt$observed_maf) - 1)

p_scatter <- ggplot(
  scatter_dt,
  aes(
    x = observed_maf,
    y = ensemble_median_maf,
    fill = type
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    color = "black"
  ) +
  geom_vline(
    xintercept = flow_thr,
    linetype = "dotted",
    linewidth = 0.25,
    color = "grey35"
  ) +
  geom_hline(
    yintercept = flow_thr,
    linetype = "dotted",
    linewidth = 0.25,
    color = "grey35"
  ) +
  annotate(
    "text",
    x = label_pos,
    y = flow_thr - 0.7,
    hjust = 0,
    size = 2,
    color = "grey35",
    label = sprintf("%.1f MAF", flow_thr)
  ) +
  annotate(
    "text",
    x = flow_thr - 0.7,
    y = label_pos,
    hjust = 0,
    size = 2,
    color = "grey35",
    label = sprintf("%.1f MAF", flow_thr),
    angle = 90
  ) +
  geom_point(
    shape = 21,
    size = 2,
    alpha = 0.9,
    color = "grey20",
    stroke = 0.25
  ) +
  facet_wrap(~ Run, ncol = 1, strip.position = "right") +
  scale_fill_manual(
    "Year type",
    values = fill_scale,
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 20),
    breaks = seq(0, 20, 5)
  ) +
  scale_y_continuous(
    limits = c(0, 20),
    breaks = seq(0, 20, 5)
  ) +
  coord_equal() +
  labs(
    x = "Observed April-July flow (MAF)",
    y = "Ensemble median April-July flow (MAF)"
  ) +
  sps_theme(11) +
  theme(
    axis.title.x = element_text(size = 0.7 * 11, face = "bold"),
    axis.title.y = element_text(size = 0.9 * 11, face = "bold")
  )

fig <- ggpubr::ggarrange(
  p_ts,
  NULL,
  p_scatter,
  ncol = 3,
  align = "hv",
  common.legend = TRUE,
  legend = "bottom",
  widths = c(2.3, -0.15, 1),
  heights = c(1, 1, 1),
  labels = c("a)", "", "b)"),
  font.label = list(size = 9, face = "bold")
)

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure4_hindcast_M0_M2_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = fig,
  width = 8.5,
  height = 4.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

summary_dt <- scatter_dt[, .(
  n_years = .N,
  RMSE = sqrt(mean((ensemble_median_maf - observed_maf)^2)),
  MAE = mean(abs(ensemble_median_maf - observed_maf)),
  Bias = mean(ensemble_median_maf - observed_maf),
  R2 = cor(ensemble_median_maf, observed_maf)^2
), by = Run]

fwrite(
  scatter_dt,
  file.path(aud_dir, "Figure4_ensemble_median_by_year.csv")
)
fwrite(
  summary_dt,
  file.path(aud_dir, "Figure4_summary_metrics.csv")
)

cat("\nFigure 4 reproduced successfully.\n")
print(summary_dt)
cat("Figure:\n  ", figure_file, "\n", sep = "")
