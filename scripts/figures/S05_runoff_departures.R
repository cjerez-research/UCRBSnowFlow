# SUPPLEMENTARY FIGURE S5 =======================================================
# RUNOFF DEPARTURES FROM THE SWE-BASED EXPECTATION BY YEAR TYPE
#
# Reproduces the approved SPS figure:
#   Boxplot_Runoff_efficiency_1950_2025.png
#
# SPS source:
#   3-TimeSeries.r / 3-TimeSeries_with_boxplots.r
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS5")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

required <- c("wyears", "Flow_spg", "SWE_Ap1st")
missing <- setdiff(required, names(dat))
if (length(missing)) {
  stop("Figure S5 input missing columns: ", paste(missing, collapse = ", "))
}

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

plot_dt <- as_tibble(dat) %>%
  transmute(
    year = wyears,
    q = Flow_spg,
    SWE_Ap1st,
    year_type = sps_year_type(
      SWE_Ap1st,
      Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    )
  ) %>%
  mutate(
    year_type = factor(
      year_type,
      levels = c("Other", "Paradox Dry", "Paradox Wet")
    )
  )

lm_m0 <- lm(q ~ SWE_Ap1st, data = plot_dt)

plot_dt <- plot_dt %>%
  mutate(
    q_M0_expected = predict(lm_m0, newdata = plot_dt),
    runoff_eff_anom = q - q_M0_expected,
    runoff_eff_anom_pct =
      100 * (q - q_M0_expected) / q_M0_expected
  )

eff_summary <- plot_dt %>%
  group_by(year_type) %>%
  summarise(
    n = n(),
    mean_departure_MAF = mean(runoff_eff_anom, na.rm = TRUE),
    median_departure_MAF = median(runoff_eff_anom, na.rm = TRUE),
    mean_departure_pct = mean(runoff_eff_anom_pct, na.rm = TRUE),
    median_departure_pct = median(runoff_eff_anom_pct, na.rm = TRUE),
    .groups = "drop"
  )

pd_vals <- eff_summary %>% filter(year_type == "Paradox Dry")
pw_vals <- eff_summary %>% filter(year_type == "Paradox Wet")

ann_text <- paste0(
  "PD: ", sprintf("%+.2f", pd_vals$mean_departure_MAF), " MAF (",
  sprintf("%+.1f", pd_vals$mean_departure_pct), "%)\n",
  "PW: ", sprintf("%+.2f", pw_vals$mean_departure_MAF), " MAF (",
  sprintf("%+.1f", pw_vals$mean_departure_pct), "%)"
)

year_type_cols <- c(
  "Other" = SPS_OTHER,
  "Paradox Dry" = SPS_PD,
  "Paradox Wet" = SPS_PW
)

p <- ggplot(
  plot_dt,
  aes(x = year_type, y = runoff_eff_anom, fill = year_type)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.2,
    alpha = 0.85,
    shape = 21,
    color = "grey20"
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = ann_text,
    hjust = 1.05,
    vjust = 1.25,
    size = 4.2,
    fontface = "bold",
    color = "#b30000"
  ) +
  scale_fill_manual(values = year_type_cols, name = NULL) +
  labs(
    x = NULL,
    y = "Runoff departure from SWE expectation (MAF)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 11, face = "bold"),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    panel.grid.minor = element_line(
      color = "#d9d9d9", linetype = "dashed", linewidth = 0.15
    ),
    panel.grid.major = element_line(
      color = "#bdbdbd", linetype = "dashed", linewidth = 0.2
    )
  )

figure_file <- file.path(
  supp_out,
  sprintf("FigureS5_runoff_departures_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 5,
  height = 4.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  as.data.table(plot_dt),
  file.path(aud_out, "FigureS5_residual_dataset.csv")
)
fwrite(
  as.data.table(eff_summary),
  file.path(aud_out, "FigureS5_departure_summary.csv")
)

cat("\nFigure S5 reproduced successfully.\n")
cat("SWE classification threshold: ", swe_thr, " mm\n", sep = "")
cat("Flow classification threshold: ", sprintf("%.6f", flow_thr), " MAF\n", sep = "")
cat("\nDeparture summary:\n")
print(eff_summary)
cat("\nFigure:\n  ", figure_file, "\n", sep = "")
