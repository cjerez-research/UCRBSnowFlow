# FIGURE 03 ====================================================================
# REPRODUCE APPROVED SPS SKILL HEATMAPS WITH FINAL CANONICAL VERIFICATION
#
# SPS source:
#   8-Skills.r, "Skill heatmap + RMSE improvement heatmap relative to M0"
#
# Metric definitions come from scripts/08_build_final_verification.R:
#   CRPSS/RPSS use strict fold-specific LOYO climatology;
#   KGE/NSE/R2/RMSESS use ensemble-median hindcasts.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(grid)
  library(scico)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

ver_dir <- file.path(metric_dir, "08_verification")
det_file <- file.path(
  ver_dir, "08_deterministic_metrics_ensemble_median.csv"
)
prob_file <- file.path(
  ver_dir, "08_probabilistic_skill_summary.csv"
)
fold_file <- file.path(
  ver_dir, "08_foldwise_verification_and_skill.rds"
)

required_files <- c(
  analysis_input_file, det_file, prob_file, fold_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing Figure 3 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

out_dir <- file.path(figure_dir, "main")
aud_dir <- file.path(audit_dir, "figures", "Figure3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

det <- fread(det_file)
prob <- fread(prob_file)
foldwise <- as.data.table(readRDS(fold_file))
dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

model_levels <- c("M0", "M1", "M2", "M3", "M4", "M5")

model_desc <- c(
  "M0" = "SWE only",
  "M1" = "+ September PDSI",
  "M2" = "+ April-June PCPN",
  "M3" = "+ April-June temperature",
  "M4" = "October-March PCPN + April-June PCPN\n+ September SPI-12",
  "M5" = "M4 + April-June temperature"
)

# -----------------------------------------------------------------------------
# Panel a: full-period skill score heatmap
# -----------------------------------------------------------------------------

full_skill <- merge(
  det[, .(
    model_id,
    KGE = kge,
    NSE = nse,
    `R²` = r_squared,
    RMSESS = pmin(pmax(rmse_skill_vs_loyo_climatology, 0), 1)
  )],
  prob[, .(
    model_id,
    CRPSS = crpss_aggregate,
    RPSS = rpss_aggregate
  )],
  by = "model_id",
  all = TRUE,
  sort = FALSE
)

if (nrow(full_skill) != length(model_levels) ||
    !setequal(full_skill$model_id, model_levels)) {
  stop("Full-period skill table does not contain exactly M0-M5.")
}

skill_long <- as_tibble(full_skill) %>%
  pivot_longer(
    cols = c(CRPSS, RPSS, KGE, NSE, `R²`, RMSESS),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    model_id = factor(model_id, levels = model_levels),
    metric = factor(
      metric,
      levels = c("RMSESS", "R²", "NSE", "KGE", "RPSS", "CRPSS")
    ),
    label = sprintf("%.2f", value)
  )

batlow_soft <- scico::scico(
  n = 256,
  palette = "batlow",
  begin = 0.25,
  end = 1
)

p_a <- ggplot(
  skill_long,
  aes(x = model_id, y = metric, fill = value)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = label), size = 4, color = "black") +
  scale_fill_gradientn(
    colours = batlow_soft,
    limits = c(0.35, 0.95),
    breaks = c(0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
    oob = scales::squish,
    na.value = "grey90",
    guide = guide_colorbar(
      barwidth = unit(7.5, "cm"),
      barheight = unit(0.6, "cm")
    )
  ) +
  scale_x_discrete(labels = model_levels) +
  labs(
    x = NULL,
    y = NULL,
    title = "a) Full-period skill score (0-1)"
  ) +
  sps_theme(11) +
  theme(
    axis.text.x = element_text(size = 11, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 11, angle = 0, hjust = 0.5),
    plot.title = element_text(size = 11, hjust = 0, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 0.8 * 11),
    legend.title = element_blank(),
    legend.key.width = unit(1.5, "cm"),
    legend.key.height = unit(0.5, "cm")
  )

# -----------------------------------------------------------------------------
# Panel b: subgroup RMSE improvement relative to M0
# -----------------------------------------------------------------------------

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

year_type <- dat[, .(
  held_out_wy = wyears,
  year_group = sps_year_type(
    SWE_Ap1st, Flow_spg,
    swe_median = swe_thr,
    flow_median = flow_thr
  )
)]
year_type[year_group == "Other", year_group := "O"]
year_type[year_group == "Paradox Dry", year_group := "PD"]
year_type[year_group == "Paradox Wet", year_group := "PW"]

year_group_counts <- year_type[, .(n = .N), by = year_group]
group_n <- setNames(year_group_counts$n, year_group_counts$year_group)
group_labels <- c(
  "FP" = sprintf("Full period\n(n = %d)", nrow(year_type)),
  "PD" = sprintf("Paradox Dry\n(n = %d)", group_n[["PD"]]),
  "PW" = sprintf("Paradox Wet\n(n = %d)", group_n[["PW"]]),
  "O"  = sprintf("Other years\n(n = %d)", group_n[["O"]])
)

fw <- merge(
  foldwise,
  year_type,
  by = "held_out_wy",
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(fw$year_group)) {
  stop("At least one verification row lacks a canonical year type.")
}

rmse_group <- rbindlist(
  list(
    fw[, .(
      RMSE = sqrt(mean((ensemble_median_maf - observed_maf)^2))
    ), by = model_id][, year_group := "FP"],
    fw[, .(
      RMSE = sqrt(mean((ensemble_median_maf - observed_maf)^2))
    ), by = .(model_id, year_group)]
  ),
  use.names = TRUE,
  fill = FALSE
)

setcolorder(rmse_group, c("model_id", "year_group", "RMSE"))

if (!is.numeric(rmse_group$RMSE)) {
  stop("Figure 3 subgroup RMSE column is not numeric after aggregation.")
}

m0 <- rmse_group[
  model_id == "M0",
  .(year_group, RMSE_M0 = RMSE)
]
delta <- merge(
  rmse_group[model_id != "M0"],
  m0,
  by = "year_group",
  all.x = TRUE,
  sort = FALSE
)
delta[, rmse_perc := 100 * (RMSE_M0 - RMSE) / RMSE_M0]

delta[, model_id := factor(
  model_id,
  levels = c("M1", "M2", "M3", "M4", "M5")
)]
delta[, year_group := factor(
  year_group,
  levels = c("O", "PW", "PD", "FP")
)]
delta[, label := sprintf("%.0f", rmse_perc)]

limit_delta <- ceiling(max(abs(delta$rmse_perc), na.rm = TRUE) / 10) * 10
if (limit_delta < 10) limit_delta <- 10
breaks_delta <- seq(-limit_delta, limit_delta, by = 20)

p_b <- ggplot(
  delta,
  aes(x = model_id, y = year_group, fill = rmse_perc)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = label), size = 4, color = "black") +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-limit_delta, limit_delta),
    breaks = breaks_delta,
    oob = scales::squish,
    guide = guide_colorbar(
      barwidth = unit(7.5, "cm"),
      barheight = unit(0.6, "cm")
    )
  ) +
  scale_x_discrete(labels = c("M1", "M2", "M3", "M4", "M5")) +
  scale_y_discrete(labels = group_labels) +
  labs(
    x = NULL,
    y = NULL,
    title = "b) RMSE improvement relative to M0 (%)"
  ) +
  sps_theme(11) +
  theme(
    axis.text.x = element_text(size = 11, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 11, angle = 0, hjust = 0.5,
                               lineheight = 0.95),
    plot.title = element_text(size = 11, hjust = 0, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 0.75 * 11),
    legend.title = element_blank(),
    legend.key.width = unit(1.3, "cm"),
    legend.key.height = unit(0.5, "cm")
  )

# -----------------------------------------------------------------------------
# Shared model-configuration key and figure assembly
# -----------------------------------------------------------------------------

legend_a <- ggpubr::get_legend(p_a)
legend_b <- ggpubr::get_legend(p_b)

p_a_noleg <- p_a + theme(legend.position = "none")
p_b_noleg <- p_b + theme(legend.position = "none")

heatmaps <- ggpubr::ggarrange(
  p_a_noleg, p_b_noleg,
  ncol = 2, align = "h",
  widths = c(1.25, 1.05)
)

model_desc <- c(
  "M0" = "SWE only",
  "M1" = "M0 + September PDSI",
  "M2" = "M1 + April-June PCPN",
  "M3" = "M2 + April-June temperature",
  "M4" = "October-March PCPN + September SPI-12+ April-June PCPN",
  "M5" = "M4 + April-June temperature"
)

model_key <- ggplot() +
  xlim(0, 1) + ylim(0, 1) +
  annotate("text", x = 0.01, y = 0.92, label = "Model configurations",
           hjust = 0, fontface = "bold", size = 3.7) +
  
  # Row 1: M0-M3
  annotate("text", x = c(0.02, 0.13, 0.3, 0.48), y = 0.60,
           label = c("M0", "M1", "M2", "M3"),
           hjust = 0, fontface = "bold", size = 3.25) +
  annotate("text", x = c(0.05, 0.16, 0.33, 0.51), y = 0.60,
           label = unname(model_desc[c("M0", "M1", "M2", "M3")]),
           hjust = 0, size = 2.95, lineheight = 0.95) +
  
  # Row 2: alternative branch M4-M5
  annotate("text", x = c(0.02, 0.4), y = 0.2,
           label = c("M4", "M5"),
           hjust = 0, fontface = "bold", size = 3.25) +
  annotate("text", x = c(0.05, 0.43), y = 0.18,
           label = unname(model_desc[c("M4", "M5")]),
           hjust = 0, size = 2.95, lineheight = 0.92) +
  
  theme_void() +
  theme(plot.margin = margin(0, 2, 0, 2))

colorbars <- ggpubr::ggarrange(legend_a, legend_b, 
                               ncol = 2, widths = c(1.5, .8))

fig <- ggpubr::ggarrange(heatmaps, colorbars, model_key,
  ncol = 1, heights = c(1, 0.15, 0.22))

figure_file <- file.path(
  out_dir, sprintf("Figure3_skill_heatmaps_%d_%d_RF_GBM.png",
    ANALYSIS_START, ANALYSIS_END))

ggsave(filename = figure_file,
  plot = fig,
  width = 10.8, height = 5.2,
  units = "in", dpi = 600, bg = "white")

fwrite(
  as.data.table(full_skill),
  file.path(aud_dir, "Figure3_full_period_skill_values.csv")
)
fwrite(
  delta,
  file.path(aud_dir, "Figure3_RMSE_improvement_by_year_type.csv")
)

qc <- data.table(
  check = c(
    "six_models_panel_a",
    "five_models_panel_b",
    "four_year_groups_panel_b",
    "finite_panel_a_values",
    "finite_panel_b_values"
  ),
  expected = c(6L, 5L, 4L, 0L, 0L),
  actual = c(
    uniqueN(full_skill$model_id),
    uniqueN(as.character(delta$model_id)),
    uniqueN(as.character(delta$year_group)),
    sum(!is.finite(skill_long$value)),
    sum(!is.finite(delta$rmse_perc))
  )
)
qc[, pass := expected == actual]
fwrite(qc, file.path(aud_dir, "Figure3_hard_QC.csv"))

if (any(!qc$pass)) {
  print(qc)
  stop("Figure 3 failed hard QC.")
}

cat("\nFigure 3 reproduced successfully.\n")
print(full_skill)
cat("\nRMSE improvement relative to M0 (%):\n")
print(delta[, .(year_group, model_id, rmse_perc)])
cat("Figure:\n  ", figure_file, "\n", sep = "")
