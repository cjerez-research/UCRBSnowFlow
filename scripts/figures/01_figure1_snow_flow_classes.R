# FIGURE 01 ====================================================================
# REPRODUCE APPROVED SPS FIGURE 1 WITH CANONICAL WY1950-2026 INPUTS
#
# SPS source:
#   3-TimeSeries.r / 3-TimeSeries_with_boxplots.r
# Approved visual:
#   TimeSeries_Par_Wet&Dry_Boxplots_1950_2025.png
#
# Changes are intentionally limited to:
#   * canonical WY1950-2026 input;
#   * fixed 390-mm SWE threshold from the observed SNOTEL/NRCS median;
#   * April-July flow threshold = median of finalized WY1950-2019 reference;
#   * updated snow-flow class membership and sample sizes.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(ggbeeswarm)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

out_dir <- file.path(figure_dir, "main")
aud_dir <- file.path(audit_dir, "figures", "Figure1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

required <- c(
  "wyears", "Flow_spg", "SWE_Ap1st",
  "PCPN_spg", "PDSI_sept", "Tmax_spg", "Tmin_spg"
)
missing <- setdiff(required, names(dat))
if (length(missing)) {
  stop("Figure 1 input missing columns: ", paste(missing, collapse = ", "))
}
if (any(!is.finite(as.matrix(dat[, ..required])))) {
  stop("Figure 1 input contains non-finite required values.")
}

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

plot_dt <- as_tibble(dat) %>%
  mutate(
    year_type = sps_year_type(
      SWE_Ap1st, Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    ),
    year_type = factor(
      year_type,
      levels = c("Paradox Dry", "Paradox Wet", "Other")
    ),
    snow_flow_group = sps_four_class(
      SWE_Ap1st, Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    ),
    snow_flow_group = factor(
      snow_flow_group,
      levels = c(
        "High SWE-High flow",
        "Paradox Dry",
        "Low SWE-Low flow",
        "Paradox Wet"
      )
    )
  )

# -----------------------------------------------------------------------------
# Panel a: April 1 SWE and April-July flow
# -----------------------------------------------------------------------------

flow_swe_factor <- mean(plot_dt$Flow_spg) / mean(plot_dt$SWE_Ap1st)
plot_dt <- plot_dt %>% mutate(SWE_plot = SWE_Ap1st * flow_swe_factor)
swe_line <- swe_thr * flow_swe_factor

year_colors <- c(
  "Paradox Dry" = SPS_PD,
  "Paradox Wet" = SPS_PW,
  "Other" = SPS_OTHER
)

last_decade <- floor(ANALYSIS_END / 10) * 10
x_breaks <- seq(ANALYSIS_START, last_decade, by = 10)

label_x <- max(ANALYSIS_START + 5, ANALYSIS_END - 28)
label_y <- 0.95 * max(plot_dt$Flow_spg)

flow_label <- sprintf("April-July flow threshold ≈ %.1f MAF", flow_thr)
swe_label <- sprintf("April 1 SWE threshold = %.0f mm w.e.", swe_thr)

p_a <- ggplot() +
  geom_col(
    data = plot_dt,
    aes(x = wyears, y = Flow_spg, fill = year_type),
    color = "grey35", linewidth = 0.15, width = 0.9
  ) +
  scale_fill_manual(name = "Year type", values = year_colors) +
  geom_line(
    data = plot_dt,
    aes(x = wyears, y = SWE_plot),
    color = SPS_SWE, linewidth = 0.8
  ) +
  geom_hline(
    yintercept = flow_thr,
    color = SPS_FLOW_MEDIAN, linetype = 2, linewidth = 0.3
  ) +
  geom_hline(
    yintercept = swe_line,
    color = SPS_SWE, linetype = 2, linewidth = 0.3
  ) +
  scale_y_continuous(
    name = "April-July flow (MAF)",
    breaks = seq(0, 18, 6),
    sec.axis = sec_axis(
      ~ . / flow_swe_factor,
      name = "April 1 SWE (mm w.e.)",
      breaks = c(0, 250, 500, 750)
    )
  ) +
  scale_x_continuous(
    breaks = x_breaks,
    limits = c(ANALYSIS_START - 1, ANALYSIS_END + 1),
    expand = expansion(mult = c(0, 0))
  ) +
  annotate(
    "text",
    x = label_x, y = label_y,
    label = flow_label,
    colour = SPS_FLOW_MEDIAN,
    hjust = 0, size = 4
  ) +
  annotate(
    "text",
    x = label_x, y = 0.90 * label_y,
    label = swe_label,
    colour = "#B2182B",
    hjust = 0, size = 4
  ) +
  labs(
    x = NULL,
    title = "a)  April 1 SWE and April-July flow"
  ) +
  sps_theme(12) +
  theme(
    plot.title = element_text(hjust = 0),
    axis.ticks.x.top = element_blank(),
    axis.text.x.top = element_blank()
  )

# -----------------------------------------------------------------------------
# Panels b-e: standardized hydroclimate by four snow-flow groups
# -----------------------------------------------------------------------------

z_score <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

box_long <- plot_dt %>%
  transmute(
    wyears,
    snow_flow_group,
    `b)  April-June precipitation` = z_score(PCPN_spg),
    `c)  September PDSI` = z_score(PDSI_sept),
    `d)  April-June maximum temperature` = z_score(Tmax_spg),
    `e)  April-June minimum temperature` = z_score(Tmin_spg)
  ) %>%
  pivot_longer(
    cols = -c(wyears, snow_flow_group),
    names_to = "variable",
    values_to = "z"
  ) %>%
  mutate(
    variable = factor(
      variable,
      levels = c(
        "b)  April-June precipitation",
        "c)  September PDSI",
        "d)  April-June maximum temperature",
        "e)  April-June minimum temperature"
      )
    )
  )

box_levels <- levels(plot_dt$snow_flow_group)
box_n <- plot_dt %>%
  count(snow_flow_group, .drop = FALSE)

box_x_labels <- setNames(
  paste0(
    c(
      "High SWE\nHigh flow",
      "Paradox\nDry",
      "Low SWE\nLow flow",
      "Paradox\nWet"
    ),
    "\n(n = ",
    box_n$n[match(box_levels, box_n$snow_flow_group)],
    ")"
  ),
  box_levels
)

box_colors <- c(
  "High SWE-High flow" = SPS_OTHER,
  "Paradox Dry" = SPS_PD,
  "Low SWE-Low flow" = SPS_OTHER,
  "Paradox Wet" = SPS_PW
)

box_z_max <- max(abs(box_long$z), na.rm = TRUE)
box_z_lim <- ceiling(box_z_max * 2) / 2
header_y <- box_z_lim + 0.28
header_space <- 0.75

header_high <- distinct(box_long, variable)
header_high$snow_flow_group <- factor(
  box_levels[2], levels = box_levels
)
header_high$label <- "Above-threshold SWE"
header_high$y <- header_y

header_low <- distinct(box_long, variable)
header_low$snow_flow_group <- factor(
  box_levels[3], levels = box_levels
)
header_low$label <- "Below-threshold SWE"
header_low$y <- header_y

p_be <- ggplot(
  box_long,
  aes(x = snow_flow_group, y = z, fill = snow_flow_group)
) +
  geom_hline(
    yintercept = 0,
    linetype = 2, color = "#bdbdbd", linewidth = 0.35
  ) +
  geom_vline(
    xintercept = 2.5,
    linetype = 2, color = "#969696", linewidth = 0.35
  ) +
  geom_text(
    data = header_high,
    aes(x = snow_flow_group, y = y, label = label),
    inherit.aes = FALSE,
    position = position_nudge(x = -0.5),
    size = 3, fontface = "bold", color = "#525252"
  ) +
  geom_text(
    data = header_low,
    aes(x = snow_flow_group, y = y, label = label),
    inherit.aes = FALSE,
    position = position_nudge(x = 0.5),
    size = 3, fontface = "bold", color = "#525252"
  ) +
  geom_boxplot(
    width = 0.58,
    outlier.shape = NA,
    alpha = 0.82,
    color = "grey25",
    linewidth = 0.35
  ) +
  ggbeeswarm::geom_quasirandom(
    width = 0.16,
    shape = 21,
    size = 1.55,
    stroke = 0.18,
    alpha = 0.82,
    color = "grey25"
  ) +
  facet_wrap(~ variable, ncol = 2, scales = "fixed") +
  scale_fill_manual(values = box_colors, drop = FALSE) +
  scale_x_discrete(labels = box_x_labels, drop = FALSE) +
  scale_y_continuous(
    name = "Standardized anomaly (z)",
    limits = c(-box_z_lim, box_z_lim + header_space),
    breaks = scales::pretty_breaks(n = 5),
    expand = expansion(mult = c(0.04, 0.02))
  ) +
  labs(x = NULL) +
  guides(fill = "none") +
  sps_theme(12) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
    axis.text.y = element_text(angle = 0, hjust = 1),
    axis.title.y = element_text(angle = 90, hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0),
    strip.placement = "outside",
    plot.margin = margin(4, 8, 2, 8)
  )

fig <- ggpubr::ggarrange(
  p_a,
  p_be,
  ncol = 1,
  align = "v",
  heights = c(0.82, 1.2),
  common.legend = TRUE,
  legend = "bottom"
)

figure_file <- file.path(
  out_dir,
  sprintf(
    "Figure1_snow_flow_classes_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = figure_file,
  plot = fig,
  width = 8.6,
  height = 5.6,
  units = "in",
  dpi = 600,
  bg = "white"
)

class_table <- plot_dt %>%
  transmute(
    wyears,
    Flow_spg,
    SWE_Ap1st,
    year_type,
    snow_flow_group
  )

class_counts <- class_table %>%
  count(snow_flow_group, .drop = FALSE)

fwrite(
  as.data.table(class_table),
  file.path(aud_dir, "Figure1_year_classification.csv")
)
fwrite(
  as.data.table(class_counts),
  file.path(aud_dir, "Figure1_class_counts.csv")
)
fwrite(
  data.table(
    setting = c(
      "analysis_period",
      "SWE_classification_threshold_mm",
      "SWE_classification_threshold_source",
      "Flow_classification_threshold_MAF",
      "figure_width_in",
      "figure_height_in",
      "dpi",
      "SPS_source"
    ),
    value = c(
      paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
      format(swe_thr, digits = 15),
      SWE_CLASSIFICATION_THRESHOLD_SOURCE,
      format(flow_thr, digits = 15),
      "8.6", "5.6", "600",
      "3-TimeSeries.r / 3-TimeSeries_with_boxplots.r"
    )
  ),
  file.path(aud_dir, "Figure1_settings.csv")
)

cat("\nFigure 1 reproduced successfully.\n")
cat("SWE classification threshold (observed SNOTEL/NRCS median): ", sprintf("%.3f", swe_thr), " mm\n", sep = "")
cat("Flow classification threshold: ", sprintf("%.6f", flow_thr), " MAF\n", sep = "")
print(class_counts)
cat("Figure:\n  ", figure_file, "\n", sep = "")
