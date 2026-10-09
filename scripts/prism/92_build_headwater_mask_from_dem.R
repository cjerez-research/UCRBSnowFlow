# PRISM 92 =====================================================================
# REBUILD THE >=6500-FT UCRB HEADWATER MASK
#
# Reproduces the archived SPS mask construction:
#   threshold_m = 6500 / 3.281
# applied to the 4-km PRISM DEM after clipping/masking to the UCRB.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(terra)
  library(sf)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

for (f in c(PRISM_DEM_FILE, PRISM_UCRB_SHP_FILE)) {
  if (!file.exists(f)) stop("Required spatial input not found: ", f)
}

ucrb_sf <- sf::st_read(PRISM_UCRB_SHP_FILE, quiet = TRUE)
ucrb_sf <- sf::st_transform(ucrb_sf, "EPSG:4326")
ucrb_v <- terra::vect(ucrb_sf)

dem <- terra::rast(PRISM_DEM_FILE)
if (!terra::same.crs(dem, "EPSG:4326")) {
  dem <- terra::project(dem, "EPSG:4326")
}

ucrb_dem <- terra::mask(terra::crop(dem, ucrb_v), ucrb_v)
high <- terra::ifel(
  ucrb_dem >= PRISM_ELEVATION_THRESHOLD_M,
  ucrb_dem,
  NA
)

terra::writeRaster(
  high,
  PRISM_FROM_SCRATCH_HEADWATER_MASK,
  overwrite = TRUE,
  gdal = c("COMPRESS=LZW")
)

cat("\nHeadwater mask written to:\n  ",
    PRISM_FROM_SCRATCH_HEADWATER_MASK, "\n", sep = "")
cat("Threshold: ", PRISM_ELEVATION_THRESHOLD_FT, " ft = ",
    round(PRISM_ELEVATION_THRESHOLD_M, 3), " m\n", sep = "")
cat(
  "To use it downstream, set:\n",
  "  export UCRBSNOWFLOW_HEADWATER_MASK_FILE='",
  PRISM_FROM_SCRATCH_HEADWATER_MASK, "'\n",
  sep = ""
)
