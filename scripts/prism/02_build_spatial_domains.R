# PRISM 02 =====================================================================
# BUILD FULL-UCRB AND >6500-FT HEADWATER CELL DOMAINS
#
# Uses the legacy/reproducible elevation mask to classify each PRISM grid-cell
# center. The compact cell-domain table is committed and reused downstream.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")
source("R/prism_grid_utils.R")

for (f in c(PRISM_RECOVERED_GRID_FILE, PRISM_HEADWATER_MASK_FILE)) {
  if (!file.exists(f)) stop("Required file not found: ", f)
}

x <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!all(c("lon", "lat") %in% names(x))) {
  stop("Recovered PRISM grid must contain lon and lat.")
}

grid_info <- assign_prism_cell_ids(
  x,
  expected_dates = PRISM_RECOVERED_EXPECTED_DATES
)
ref <- grid_info$reference_grid

cells <- ref[, .(
  cell_id,
  lon = ref_lon,
  lat = ref_lat
)]
setorder(cells, cell_id)

high <- terra::rast(PRISM_HEADWATER_MASK_FILE)
xy <- as.matrix(cells[, .(lon, lat)])
z <- terra::extract(high, xy)

if (ncol(z) < 1L) stop("Could not extract values from headwater mask.")
mask_value <- z[[ncol(z)]]

cells[, headwater6500 := is.finite(mask_value)]
cells[, elevation_mask_value := as.numeric(mask_value)]

if (!any(cells$headwater6500)) {
  stop("No PRISM cells intersect the >6500-ft mask.")
}

fwrite(cells, PRISM_SPATIAL_DOMAIN_FILE)

qc <- data.table(
  domain = c("full_UCRB", "headwaters_ge_6500ft"),
  n_cells = c(nrow(cells), cells[headwater6500 == TRUE, .N])
)
fwrite(qc, file.path(PRISM_AUDIT_DIR, "02_spatial_domain_cell_counts.csv"))

cat("\nSpatial domains written to:\n  ", PRISM_SPATIAL_DOMAIN_FILE, "\n", sep = "")
print(qc)
