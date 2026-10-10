# SUPPLEMENTARY FIGURE S6 =======================================================
# HINDCAST PERFORMANCE DURING PARADOX DRY YEARS
#   a) M0-M5 ensemble distributions for each Paradox Dry year
#   b) signed ensemble-median hindcast error
#   c) mean absolute error and central 90% ensemble coverage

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
  forecast_dir,
  "07_RF_GBM_ensemble",
  "07_RF_GBM_ensemble_1000members.rds"
)
verification_file <- file.path(
  metric_dir,
  "08_verification",
  "08_foldwise_verification_and_skill.rds"
)

required_files <- c(analysis_input_file, ensemble_file, verification_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing Figure S6 input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS6")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

analysis <- as.data.table(readRDS(analysis_input_file))
analysis <- analysis[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(analysis, YEAR_COL)

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(analysis))

year_class <- analysis[
  ,
  .(
    held_out_wy = get(YEAR_COL),
    year_type = sps_year_type(
      SWE_Ap1st,
      Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    )
  )
]

dry_years <- year_class[
  year_type == "Paradox Dry",
  held_out_wy
]

if (!length(dry_years)) {
  stop("No canonical Paradox Dry years found.")
}

members <- as.data.table(readRDS(ensemble_file))
foldwise <- as.data.table(readRDS(verification_file))

member_required <- c(
  "model_id", "held_out_wy", "observed_maf", "prediction_maf"
)
fold_required <- c(
  "model_id", "held_out_wy", "observed_maf",
  "ensemble_median_maf", "error_median_maf",
  "absolute_error_median_maf",
  "q05_maf", "q25_maf", "q50_maf", "q75_maf", "q95_maf",
  "covered_90"
)

if (length(setdiff(member_required, names(members)))) {
  stop("Figure S6 ensemble member file has an unexpected schema.")
}
if (length(setdiff(fold_required, names(foldwise)))) {
  stop("Figure S6 verification file has an unexpected schema.")
}

model_ids <- paste0("M", 0:5)

members_dry <- members[
  held_out_wy %in% dry_years & model_id %in% model_ids
]

dry_summary <- foldwise[
  held_out_wy %in% dry_years & model_id %in% model_ids,
  .(
    model_id,
    held_out_wy,
    observed_maf,
    ensemble_median_maf,
    error_median_maf,
    absolute_error_median_maf,
    q05_maf,
    q25_maf,
    q50_maf,
    q75_maf,
    q95_maf,
    covered_90
  )
]

dry_summary[, model_id := factor(model_id, levels = model_ids)]
dry_summary[, year_f := factor(held_out_wy, levels = sort(dry_years))]
members_dry[, model_id := factor(model_id, levels = model_ids)]
members_dry[, year_f := factor(held_out_wy, levels = sort(dry_years))]

n_years <- length(dry_years)

dry_metrics <- dry_summary[
  ,
  .(
    n_years = .N,
    MAE = mean(absolute_error_median_maf),
    RMSE = sqrt(mean(error_median_maf^2)),
    bias = mean(error_median_maf),
    captured_90 = sum(covered_90)
  ),
  by = model_id
]

# -----------------------------------------------------------------------------
# a) Hindcast distributions during Paradox Dry years
# -----------------------------------------------------------------------------

panel_a <- ggplot(dry_summary, aes(x = year_f)) +
  # Thin 5-95% ensemble interval.
  geom_linerange(aes(ymin = q05_maf, ymax = q95_maf),
    linewidth = 0.45, color = "grey55") +
  # Thick 25-75% ensemble interval.
  geom_linerange(aes(ymin = q25_maf, ymax = q75_maf),
    linewidth = 4.2, color = "grey40" ) +
  # White dash = ensemble median.
  geom_linerange(aes(ymin = q50_maf, ymax = q50_maf),
    linewidth = 2.4,color = "white") +
  
  geom_point(aes(y = observed_maf,fill = covered_90),
    shape = 21, size = 2.2, stroke = 0.65, color = "black" ) +
  
  facet_wrap(~ model_id, ncol = 3) +
  
  scale_fill_manual(
    name = "Observed flow", values = c("FALSE" = "white", "TRUE" = SPS_OBS ),
    breaks = c(FALSE, TRUE),
    labels = c("Outside 90% interval", "Captured")) +
  labs(
    x = NULL,
    y = "April-July flow (MAF)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
    axis.text.y = element_text(size = 8.5),
    axis.title.y = element_text(face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    strip.text = element_text(face = "bold", size = 8.5),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 7.5),
    panel.grid.minor = element_blank(),
    plot.margin = margin(3, 3, 3, 3)
  ) +
  guides(
    fill = guide_legend(
      title.position = "left",
      nrow = 1,
      override.aes = list(shape = 21, size = 2.5)
    )
  )

# Add the approved 2007 failure highlight when 2007 remains a Paradox Dry year.
if (2007L %in% dry_years) {
  hi <- dry_summary[
    held_out_wy == 2007L,
    .(
      model_id,
      year_f,
      ymin = pmin(q05_maf, observed_maf) - 0.25,
      ymax = pmax(q95_maf, observed_maf) + 0.25
    )
  ]

  year_index <- match("2007", levels(dry_summary$year_f))
  hi[, `:=`(
    xmin = year_index - 0.32,
    xmax = year_index + 0.32
  )]

  panel_a <- panel_a +
    geom_rect(
      data = hi,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      inherit.aes = FALSE,
      fill = NA,
      color = "black",
      linetype = "dashed",
      linewidth = 0.45
    )
}

# Compose panel-a header explicitly so the observed-flow legend sits in the
# upper-right corner on the SAME horizontal line as the panel-a title.
# This preserves the approved plot body while avoiding a separate centered
# legend row above the facets.
panel_a_legend <- ggpubr::get_legend(
  panel_a +
    theme(
      legend.position = "top",
      legend.justification = "right",
      legend.box.just = "right",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0)
    )
)

panel_a_body <- panel_a +
  theme(
    legend.position = "none",
    plot.margin = margin(1, 3, 2, 3)
  )

panel_a_title <- ggpubr::text_grob(
  "a) Hindcast distributions during Paradox Dry years",
  x = 0,
  hjust = 0,
  face = "bold",
  size = 10
)

panel_a_subtitle <- ggpubr::text_grob(
  paste0(
    "Thick intervals show 25-75%; thin intervals show 5-95%; ",
    "white dashes show ensemble medians; circles show observations"
  ),
  x = 0,
  hjust = 0,
  size = 8.2,
  color = "grey30"
)

panel_a_header <- ggpubr::ggarrange(
  panel_a_title,
  panel_a_legend,
  ncol = 2,
  widths = c(1.20, 1.05),
  align = "h"
)

panel_a <- ggpubr::ggarrange(
  panel_a_header,
  panel_a_subtitle,
  panel_a_body,
  ncol = 1,
  heights = c(0.10, 0.08, 1)
)

# -----------------------------------------------------------------------------
# b) Signed median hindcast error
# -----------------------------------------------------------------------------

heat_dt <- copy(dry_summary)
heat_dt[, model_plot := factor(model_id, levels = rev(model_ids))]

lim <- max(abs(heat_dt$error_median_maf), na.rm = TRUE)

panel_b <- ggplot(
  heat_dt,
  aes(x = year_f, y = model_plot, fill = error_median_maf)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(
    aes(label = sprintf("%.1f", error_median_maf)),
    size = 2.7
  ) +
  scale_fill_gradient2(
    name = "Median error\n(MAF)",
    low = "#4575b4",
    mid = "white",
    high = "#d73027",
    midpoint = 0,
    limits = c(-lim, lim),
    oob = scales::squish
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "b) Signed median hindcast error",
    subtitle = "Positive values indicate overprediction"
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0, size = 9.5),
    plot.subtitle = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
    axis.text.y = element_text(size = 8.5),
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 7.5),
    plot.margin = margin(3, 3, 3, 3)
  )

# -----------------------------------------------------------------------------
# c) Central accuracy and predictive interval coverage
# -----------------------------------------------------------------------------

panel_c <- ggplot(
  dry_metrics,
  aes(x = model_id, y = MAE)
) +
  geom_col(
    width = 0.65,
    fill = "grey80",
    color = "grey30",
    linewidth = 0.35
  ) +
  geom_text(
    aes(
      label = paste0(
        sprintf("%.2f", MAE),
        "\n",
        captured_90,
        "/",
        n_years,
        " captured"
      )
    ),
    vjust = -0.25,
    size = 2.7
  ) +
  labs(
    x = NULL,
    y = "Mean absolute error (MAF)",
    title = "c) Central accuracy and predictive interval coverage",
    subtitle = "Labels report MAE and observations within the 5-95% predictive interval"
  ) +
  expand_limits(y = max(dry_metrics$MAE) * 1.20) +
  theme_bw(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0, size = 9.5),
    plot.subtitle = element_text(size = 8),
    axis.text.x = element_text(size = 8.5),
    axis.text.y = element_text(size = 8.5),
    axis.title.y = element_text(face = "bold", size = 9),
    panel.grid.minor = element_blank(),
    plot.margin = margin(3, 3, 3, 3)
  )

bottom <- ggpubr::ggarrange(
  panel_b,
  panel_c,
  ncol = 2,
  widths = c(1.05, 1)
)

fig <- ggpubr::ggarrange(
  panel_a,
  bottom,
  ncol = 1,
  heights = c(1.60, 1)
)

figure_file <- file.path(
  supp_out,
  sprintf(
    "FigureS6_Paradox_Dry_hindcast_%d_%d.png",
    ANALYSIS_START,
    ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = fig,
  width = 11.5,
  height = 7.3,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  dry_summary,
  file.path(aud_out, "FigureS6_Paradox_Dry_fold_summary.csv")
)
fwrite(
  dry_metrics,
  file.path(aud_out, "FigureS6_Paradox_Dry_metrics.csv")
)

cat("\nFigure S6 reproduced successfully.\n")
cat("Paradox Dry years: ", paste(sort(dry_years), collapse = ", "), "\n", sep = "")
cat("\nPerformance summary:\n")
print(dry_metrics)
cat("\nFigure:\n  ", figure_file, "\n", sep = "")
