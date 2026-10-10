# SUPPLEMENTARY FIGURE S2 =======================================================
# CORRELATION STRUCTURE AMONG FLOW AND HYDROCLIMATIC PREDICTORS
#
# Reproduces the approved SPS figure:
#   Spring_LinearCorr_1950_2025.png
#
# SPS source:
#   4-Correlation.r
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

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS2")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

variables <- c(
  "Flow_spg", "SWE_Ap1st", "SPI12_sept", "PDSI_sept",
  "PCPN_fall_wint", "PCPN_spg", "Tmax_spg", "Tmin_spg"
)

missing <- setdiff(variables, names(dat))
if (length(missing)) {
  stop("Figure S2 input missing: ", paste(missing, collapse = ", "))
}

var_labels <- c(
  "April-July\nflow",
  "April 1\nSWE",
  "September\nSPI-12",
  "September\nPDSI",
  "October-March\nPCPN",
  "April-June\nPCPN",
  "April-June\nTmax",
  "April-June\nTmin"
)

mat <- cor(
  as.data.frame(dat[, ..variables]),
  use = "pairwise.complete.obs",
  method = "pearson"
)

corr_dt <- as.data.table(as.table(mat))
setnames(corr_dt, c("x", "y", "r"))
corr_dt[, x_i := match(as.character(x), variables)]
corr_dt[, y_i := match(as.character(y), variables)]
corr_dt <- corr_dt[y_i >= x_i]
corr_dt[, x := factor(as.character(x), levels = variables, labels = var_labels)]
corr_dt[, y := factor(as.character(y), levels = variables, labels = var_labels)]

rho_palette <- rev(c(
  "#a50026", "#d73027", "#f46d43", "#fdae61", "#fee090",
  "#ffffbf", "#e0f3f8", "#abd9e9", "#74add1", "#4575b4", "#313695"
))

text_size <- 11

custom_theme <- theme_bw(base_size = text_size) +
  theme(
    axis.text.x = element_text(size = 0.8 * text_size, hjust = 0.5, vjust = 0.5, angle = 90),
    axis.text.y = element_text(size = 0.8 * text_size, hjust = 0.5, vjust = 0.5),
    axis.title = element_text(size = text_size, face = "bold"),
    plot.title = element_text(size = text_size, hjust = 0.5, face = "bold"),
    text = element_text(size = text_size),
    legend.position = "right",
    legend.text = element_text(size = 0.8 * text_size),
    legend.title = element_text(size = 0.8 * text_size),
    legend.key.width = unit(0.4, "cm"),
    legend.key.height = unit(1, "cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.minor = element_line(
      color = "#bdbdbd", linetype = "dashed", linewidth = 0.1
    ),
    panel.grid.major = element_line(
      color = "#969696", linetype = "dashed", linewidth = 0.1
    )
  )

p <- ggplot(corr_dt, aes(x, y, fill = r)) +
  geom_tile(color = "grey30") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
  scale_fill_gradientn(
    name = expression(rho~"(-)"),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    colors = rho_palette,
    limits = c(-1, 1)
  ) +
  scale_x_discrete(position = "bottom") +
  labs(x = NULL, y = NULL) +
  coord_equal() +
  custom_theme

figure_file <- file.path(
  supp_out,
  sprintf("FigureS2_correlation_structure_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 4.2,
  height = 3.8,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  as.data.table(mat, keep.rownames = "variable"),
  file.path(aud_out, "FigureS2_Pearson_correlation_matrix.csv")
)

cat("\nFigure S2 reproduced successfully.\n")
cat("Figure:\n  ", figure_file, "\n", sep = "")
