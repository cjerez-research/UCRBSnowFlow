# SUPPLEMENTARY FIGURES S7 AND S8 ==============================================
# SPATIAL COMPOSITES FOR SNOW-FLOW DECOUPLING
#
# Reproduces the approved SPS composite maps from:
#   10-CompMaps.r
#
# Figure S7:
#   October-March precipitation, April-June precipitation, September PDSI
#
# Figure S8:
#   April-June P-PET, PET, and Tmax
#
# The 3 x 3 map grammar, palettes, limits, and dimensions are preserved.
# Canonical Paradox Dry/Wet membership is read from the WY1950-2026 analysis
# dataset. September PDSI is aligned antecedently: Sep(Y-1) -> WY(Y).
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(ggplot2)
  library(sf)
  library(ggpubr)
  library(RColorBrewer)
  library(scales)
  library(grid)
  library(FNN)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}

source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")
source(file.path(repo_root, "R", "figure_style.R"))

project_root <- dirname(dirname(repo_root))

grid_drought_file <- Sys.getenv(
  "UCRBSNOWFLOW_PRISM_GRID_DROUGHT_FILE",
  unset = file.path(
    project_root,
    "R Outputs",
    "PRISM_UCRB",
    "PRISM_UCRB_grid_droughtidx_1920-01-01_2025-10-01.rds"
  )
)

river_file <- Sys.getenv(
  "UCRBSNOWFLOW_UCRB_RIVER_FILE",
  unset = file.path(
    project_root,
    "R GIS",
    "Colorado_River_Basin_Rivers",
    "colorado_river.shp"
  )
)

required_files <- c(
  analysis_input_file,
  PRISM_RECOVERED_GRID_FILE,
  grid_drought_file,
  PRISM_UCRB_SHP_FILE,
  river_file
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop(
    "Missing Figure S7/S8 input(s):\n  ",
    paste(missing_files, collapse = "\n  "),
    "\nUse UCRBSNOWFLOW_PRISM_GRID_DROUGHT_FILE and/or ",
    "UCRBSNOWFLOW_UCRB_RIVER_FILE to override external paths."
  )
}

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS7_S8")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

ucrb_sf <- sf::st_read(PRISM_UCRB_SHP_FILE, quiet = TRUE) |>
  sf::st_transform("EPSG:4326")

river_sf <- sf::st_read(river_file, quiet = TRUE) |>
  sf::st_transform("EPSG:4326")

ucrb_river <- suppressWarnings(sf::st_intersection(river_sf, ucrb_sf))

analysis <- as.data.table(readRDS(analysis_input_file))
analysis <- analysis[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(analysis, YEAR_COL)

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(analysis))

year_type <- analysis[
  ,
  .(
    wyears = get(YEAR_COL),
    year_type = sps_year_type(
      SWE_Ap1st,
      Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    )
  )
]

paradox_dry_years <- year_type[
  year_type == "Paradox Dry",
  wyears
]

paradox_wet_years <- year_type[
  year_type == "Paradox Wet",
  wyears
]

if (!length(paradox_dry_years) || !length(paradox_wet_years)) {
  stop("Canonical Paradox Dry/Wet groups are empty.")
}

prism_vars <- as_tibble(readRDS(PRISM_RECOVERED_GRID_FILE))
prism_idx <- as_tibble(readRDS(grid_drought_file))

required_vars <- c(
  "lon", "lat", "date", "ppt", "tmax", "pet_thorn", "wb_thorn"
)
required_idx <- c(
  "lon", "lat", "date", "pdsi_thorn"
)

if (length(setdiff(required_vars, names(prism_vars)))) {
  stop(
    "PRISM grid-variable file is missing: ",
    paste(setdiff(required_vars, names(prism_vars)), collapse = ", ")
  )
}

if (length(setdiff(required_idx, names(prism_idx)))) {
  stop(
    "PRISM grid-drought file is missing: ",
    paste(setdiff(required_idx, names(prism_idx)), collapse = ", ")
  )
}

prism_vars <- prism_vars %>%
  mutate(date = as.Date(date))

prism_idx <- prism_idx %>%
  mutate(date = as.Date(date))

# The recovered gridded archive ends in Oct-2025. All current paradox event
# years are contained within this archive. Keep the original 1950-2025 spatial
# climatology so the reproduced map semantics remain unchanged.
baseline_years <- 1950:2025

lon_breaks <- c(-111, -107)
lat_breaks <- c(37, 40, 43)

RdBu_palette <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
BrBG_palette <- colorRampPalette(brewer.pal(11, "BrBG"))(100)

guide_scale <- guide_colourbar(
  barheight = unit(4, "cm"),
  barwidth = unit(0.5, "cm"),
  title = NULL,
  label.hjust = 0.5,
  label.vjust = 0.5
)

text_size <- 13

theme_map <- theme_bw(base_size = text_size) +
  theme(
    axis.text.x = element_text(size = text_size, hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(
      size = text_size, angle = 90, hjust = 0.5, vjust = 0.5
    ),
    axis.title = element_text(size = text_size, face = "bold"),
    axis.ticks.length = unit(0.12, "cm"),
    plot.title = element_text(
      size = text_size, hjust = 0.5, face = "bold"
    ),
    strip.text = element_text(size = text_size, face = "bold", hjust = 0.5),
    strip.background = element_blank(),
    panel.spacing.x = unit(1, "lines"),
    legend.position = "right",
    legend.background = element_blank(),
    legend.title = element_text(size = text_size, face = "bold"),
    legend.text = element_text(size = 0.75 * text_size, angle = 270),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

fill_nearest <- function(df, value_col, lon_col = "lon", lat_col = "lat") {

  value_col <- rlang::ensym(value_col)
  value_name <- rlang::as_name(value_col)

  ok <- df %>% filter(!is.na(.data[[value_name]]))
  bad_idx <- which(is.na(df[[value_name]]))

  if (!length(bad_idx) || !nrow(ok)) {
    return(df)
  }

  nn <- FNN::get.knnx(
    data = as.matrix(ok[, c(lon_col, lat_col)]),
    query = as.matrix(df[bad_idx, c(lon_col, lat_col)]),
    k = 1
  )

  df[[value_name]][bad_idx] <- ok[[value_name]][nn$nn.index[, 1]]
  df
}

add_water_year <- function(df) {
  df %>%
    mutate(
      yr = year(date),
      mo = month(date),
      wy = if_else(mo >= 10, yr + 1L, yr)
    )
}

make_var_composite <- function(
    data,
    var,
    months,
    event_years,
    baseline_years,
    aggregation = c("sum", "mean"),
    anomaly_type = c("absolute", "percent"),
    clip = NULL,
    label = NULL
) {

  aggregation <- match.arg(aggregation)
  anomaly_type <- match.arg(anomaly_type)

  var <- rlang::ensym(var)
  var_name <- rlang::as_name(var)

  if (is.null(label)) {
    label <- var_name
  }

  seasonal <- data %>%
    add_water_year() %>%
    filter(mo %in% months) %>%
    group_by(lon, lat, wy) %>%
    summarise(
      value = if (aggregation == "sum") {
        sum(.data[[var_name]], na.rm = TRUE)
      } else {
        mean(.data[[var_name]], na.rm = TRUE)
      },
      .groups = "drop"
    )

  clim <- seasonal %>%
    filter(wy %in% baseline_years) %>%
    group_by(lon, lat) %>%
    summarise(clim = mean(value, na.rm = TRUE), .groups = "drop") %>%
    fill_nearest(clim)

  comp <- seasonal %>%
    filter(wy %in% event_years) %>%
    group_by(lon, lat) %>%
    summarise(comp = mean(value, na.rm = TRUE), .groups = "drop") %>%
    fill_nearest(comp)

  out <- comp %>%
    left_join(clim, by = c("lon", "lat")) %>%
    mutate(
      anomaly = case_when(
        anomaly_type == "percent" & clim != 0 ~ 100 * (comp / clim - 1),
        anomaly_type == "percent" & clim == 0 ~ NA_real_,
        anomaly_type == "absolute" ~ comp - clim
      ),
      variable = label
    )

  if (!is.null(clip)) {
    out <- out %>%
      mutate(anomaly = pmin(pmax(anomaly, -clip), clip))
  }

  out
}

make_september_pdsi_composite <- function(
    data,
    event_years,
    baseline_years,
    clip = NULL,
    label = "September PDSI"
) {

  # Antecedent September: Sep(Y-1) maps to target WY(Y).
  monthly <- data %>%
    mutate(
      yr = year(date),
      mo = month(date),
      wy = yr + 1L
    ) %>%
    filter(mo == 9) %>%
    group_by(lon, lat, wy) %>%
    summarise(
      value = mean(pdsi_thorn, na.rm = TRUE),
      .groups = "drop"
    )

  clim <- monthly %>%
    filter(wy %in% baseline_years) %>%
    group_by(lon, lat) %>%
    summarise(clim = mean(value, na.rm = TRUE), .groups = "drop") %>%
    fill_nearest(clim)

  comp <- monthly %>%
    filter(wy %in% event_years) %>%
    group_by(lon, lat) %>%
    summarise(comp = mean(value, na.rm = TRUE), .groups = "drop") %>%
    fill_nearest(comp)

  out <- comp %>%
    left_join(clim, by = c("lon", "lat")) %>%
    mutate(
      anomaly = comp - clim,
      variable = label
    )

  if (!is.null(clip)) {
    out <- out %>%
      mutate(anomaly = pmin(pmax(anomaly, -clip), clip))
  }

  out
}

make_difference <- function(dry_df, wet_df, label = "Dry - Wet") {
  dry_df %>%
    select(lon, lat, dry = anomaly) %>%
    left_join(
      wet_df %>% select(lon, lat, wet = anomaly),
      by = c("lon", "lat")
    ) %>%
    mutate(
      anomaly = dry - wet,
      variable = label
    )
}

plot_composite_map <- function(
    df,
    title = NULL,
    y_label = NULL,
    fill_label = NULL,
    limits = NULL,
    breaks = waiver(),
    palette = BrBG_palette
) {
  ggplot() +
    geom_raster(data = df, aes(lon, lat, fill = anomaly)) +
    geom_sf(
      data = ucrb_sf,
      colour = "black",
      fill = NA,
      linewidth = 0.35
    ) +
    geom_sf(
      data = ucrb_river,
      colour = "grey55",
      fill = NA,
      linewidth = 0.25
    ) +
    coord_sf(expand = FALSE) +
    scale_x_continuous(
      breaks = lon_breaks,
      minor_breaks = NULL,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = lat_breaks,
      minor_breaks = NULL,
      expand = c(0, 0)
    ) +
    scale_fill_gradientn(
      colours = palette,
      limits = limits,
      breaks = breaks,
      oob = scales::squish,
      na.value = "grey80",
      guide = guide_scale,
      name = fill_label
    ) +
    labs(x = NULL, y = y_label, title = title) +
    theme_map
}

# -----------------------------------------------------------------------------
# Figure S7: precipitation and antecedent PDSI
# -----------------------------------------------------------------------------

oct_mar_dry <- make_var_composite(
  prism_vars, ppt,
  months = c(10, 11, 12, 1, 2, 3),
  event_years = paradox_dry_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "percent",
  clip = 100,
  label = "October-March precipitation"
)

oct_mar_wet <- make_var_composite(
  prism_vars, ppt,
  months = c(10, 11, 12, 1, 2, 3),
  event_years = paradox_wet_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "percent",
  clip = 100,
  label = "October-March precipitation"
)

oct_mar_diff <- make_difference(
  oct_mar_dry,
  oct_mar_wet,
  "October-March precipitation: Paradox Dry - Paradox Wet"
)

apr_jun_dry <- make_var_composite(
  prism_vars, ppt,
  months = 4:6,
  event_years = paradox_dry_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "percent",
  clip = 100,
  label = "April-June precipitation"
)

apr_jun_wet <- make_var_composite(
  prism_vars, ppt,
  months = 4:6,
  event_years = paradox_wet_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "percent",
  clip = 100,
  label = "April-June precipitation"
)

apr_jun_diff <- make_difference(
  apr_jun_dry,
  apr_jun_wet,
  "April-June precipitation: Paradox Dry - Paradox Wet"
)

pdsi_dry <- make_september_pdsi_composite(
  prism_idx,
  event_years = paradox_dry_years,
  baseline_years = baseline_years
)

pdsi_wet <- make_september_pdsi_composite(
  prism_idx,
  event_years = paradox_wet_years,
  baseline_years = baseline_years
)

pdsi_diff <- make_difference(
  pdsi_dry,
  pdsi_wet,
  "September PDSI: Paradox Dry - Paradox Wet"
)

p1 <- plot_composite_map(
  oct_mar_dry,
  title = "Paradox Dry",
  y_label = "October-March PCPN",
  fill_label = "%",
  limits = c(-60, 60),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p2 <- plot_composite_map(
  oct_mar_wet,
  title = "Paradox Wet",
  fill_label = "%",
  limits = c(-60, 60),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p3 <- plot_composite_map(
  oct_mar_diff,
  title = "Dry - Wet",
  fill_label = "pp",
  limits = c(-80, 80),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p4 <- plot_composite_map(
  apr_jun_dry,
  y_label = "April-June PCPN",
  fill_label = "%",
  limits = c(-80, 80),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p5 <- plot_composite_map(
  apr_jun_wet,
  fill_label = "%",
  limits = c(-80, 80),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p6 <- plot_composite_map(
  apr_jun_diff,
  fill_label = "pp",
  limits = c(-100, 100),
  breaks = c(-50, 0, 50),
  palette = BrBG_palette
)
p7 <- plot_composite_map(
  pdsi_dry,
  y_label = "September PDSI",
  fill_label = "PDSI",
  limits = c(-3, 3),
  breaks = c(-2, 0, 2),
  palette = BrBG_palette
)
p8 <- plot_composite_map(
  pdsi_wet,
  fill_label = "PDSI",
  limits = c(-3, 3),
  breaks = c(-2, 0, 2),
  palette = BrBG_palette
)
p9 <- plot_composite_map(
  pdsi_diff,
  fill_label = "PDSI",
  limits = c(-4, 4),
  breaks = c(-3, 0, 3),
  palette = BrBG_palette
)

fig_s7 <- ggpubr::ggarrange(
  p1, p2, p3,
  p4, p5, p6,
  p7, p8, p9,
  ncol = 3,
  nrow = 3,
  align = "hv",
  labels = paste0(letters[1:9], ")"),
  font.label = list(size = 12, face = "bold", family = "Times")
)

s7_file <- file.path(
  supp_out,
  sprintf("FigureS7_spatial_moisture_composites_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = s7_file,
  plot = fig_s7,
  width = 7.5,
  height = 7.5,
  units = "in",
  dpi = 450,
  bg = "white"
)

# -----------------------------------------------------------------------------
# Figure S8: spring water balance, PET, Tmax
# -----------------------------------------------------------------------------

wb_dry <- make_var_composite(
  prism_vars, wb_thorn,
  months = 4:6,
  event_years = paradox_dry_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "absolute",
  label = "April-June water balance"
)

wb_wet <- make_var_composite(
  prism_vars, wb_thorn,
  months = 4:6,
  event_years = paradox_wet_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "absolute",
  label = "April-June water balance"
)

wb_diff <- make_difference(
  wb_dry,
  wb_wet,
  "April-June water balance: Paradox Dry - Paradox Wet"
)

pet_dry <- make_var_composite(
  prism_vars, pet_thorn,
  months = 4:6,
  event_years = paradox_dry_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "absolute",
  label = "April-June PET"
)

pet_wet <- make_var_composite(
  prism_vars, pet_thorn,
  months = 4:6,
  event_years = paradox_wet_years,
  baseline_years = baseline_years,
  aggregation = "sum",
  anomaly_type = "absolute",
  label = "April-June PET"
)

pet_diff <- make_difference(
  pet_dry,
  pet_wet,
  "April-June PET: Paradox Dry - Paradox Wet"
)

tmax_dry <- make_var_composite(
  prism_vars, tmax,
  months = 4:6,
  event_years = paradox_dry_years,
  baseline_years = baseline_years,
  aggregation = "mean",
  anomaly_type = "absolute",
  label = "April-June Tmax"
)

tmax_wet <- make_var_composite(
  prism_vars, tmax,
  months = 4:6,
  event_years = paradox_wet_years,
  baseline_years = baseline_years,
  aggregation = "mean",
  anomaly_type = "absolute",
  label = "April-June Tmax"
)

tmax_diff <- make_difference(
  tmax_dry,
  tmax_wet,
  "April-June Tmax: Paradox Dry - Paradox Wet"
)

s1 <- plot_composite_map(
  wb_dry,
  title = "Paradox Dry",
  y_label = "April-June P - PET",
  fill_label = "mm",
  limits = c(-100, 100),
  breaks = c(-75, 0, 75),
  palette = BrBG_palette
)
s2 <- plot_composite_map(
  wb_wet,
  title = "Paradox Wet",
  fill_label = "mm",
  limits = c(-100, 100),
  breaks = c(-75, 0, 75),
  palette = BrBG_palette
)
s3 <- plot_composite_map(
  wb_diff,
  title = "Dry - Wet",
  fill_label = "mm",
  limits = c(-150, 150),
  breaks = c(-100, 0, 100),
  palette = BrBG_palette
)
s4 <- plot_composite_map(
  pet_dry,
  y_label = "April-June PET",
  fill_label = "mm",
  limits = c(-50, 50),
  breaks = c(-40, 0, 40),
  palette = RdBu_palette
)
s5 <- plot_composite_map(
  pet_wet,
  fill_label = "mm",
  limits = c(-50, 50),
  breaks = c(-40, 0, 40),
  palette = RdBu_palette
)
s6 <- plot_composite_map(
  pet_diff,
  fill_label = "mm",
  limits = c(-75, 75),
  breaks = c(-50, 0, 50),
  palette = RdBu_palette
)
s7 <- plot_composite_map(
  tmax_dry,
  y_label = "April-June Tmax",
  fill_label = "°C",
  limits = c(-2.5, 2.5),
  breaks = c(-2, 0, 2),
  palette = RdBu_palette
)
s8 <- plot_composite_map(
  tmax_wet,
  fill_label = "°C",
  limits = c(-2.5, 2.5),
  breaks = c(-2, 0, 2),
  palette = RdBu_palette
)
s9 <- plot_composite_map(
  tmax_diff,
  fill_label = "°C",
  limits = c(-3, 3),
  breaks = c(-2, 0, 2),
  palette = RdBu_palette
)

fig_s8 <- ggpubr::ggarrange(
  s1, s2, s3,
  s4, s5, s6,
  s7, s8, s9,
  ncol = 3,
  nrow = 3,
  align = "hv",
  labels = paste0(letters[1:9], ")"),
  font.label = list(size = 12, face = "bold", family = "Times")
)

s8_file <- file.path(
  supp_out,
  sprintf("FigureS8_spatial_energy_composites_%d_%d.png", ANALYSIS_START, ANALYSIS_END)
)

ggsave(
  filename = s8_file,
  plot = fig_s8,
  width = 7.5,
  height = 7.5,
  units = "in",
  dpi = 450,
  bg = "white"
)

fwrite(
  year_type,
  file.path(aud_out, "FigureS7_S8_year_types.csv")
)

fwrite(
  data.table(
    group = c("Paradox Dry", "Paradox Wet"),
    years = c(
      paste(paradox_dry_years, collapse = ";"),
      paste(paradox_wet_years, collapse = ";")
    )
  ),
  file.path(aud_out, "FigureS7_S8_event_years.csv")
)

cat("\nFigures S7 and S8 reproduced successfully.\n")
cat("Paradox Dry years: ", paste(paradox_dry_years, collapse = ", "), "\n", sep = "")
cat("Paradox Wet years: ", paste(paradox_wet_years, collapse = ", "), "\n", sep = "")
cat("Figure S7:\n  ", s7_file, "\n", sep = "")
cat("Figure S8:\n  ", s8_file, "\n", sep = "")
