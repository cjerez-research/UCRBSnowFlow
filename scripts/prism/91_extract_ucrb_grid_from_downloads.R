# PRISM 91 =====================================================================
# EXTRACT DOWNLOADED PRISM ARCHIVES TO THE FULL UCRB GRID
#
# Reads the monthly PRISM archives downloaded by script 90, masks each raster
# to the UCRB boundary, and builds the full monthly grid used by scripts 01-06.
# Large outputs remain under cache/prism.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
  library(sf)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

if (!file.exists(PRISM_UCRB_SHP_FILE)) {
  stop(
    "UCRB boundary not found:\n  ", PRISM_UCRB_SHP_FILE,
    "\nSet UCRBSNOWFLOW_UCRB_SHP_FILE if needed."
  )
}

ucrb_sf <- sf::st_read(PRISM_UCRB_SHP_FILE, quiet = TRUE)
ucrb_sf <- sf::st_transform(ucrb_sf, "EPSG:4326")
ucrb_v <- terra::vect(ucrb_sf)

vars <- c("ppt", "tmin", "tmax")
dates <- PRISM_EXPECTED_DATES

extract_one <- function(var, date) {
  y <- format(date, "%Y")
  ym <- format(date, "%Y%m")
  zip_file <- file.path(
    PRISM_RAW_DIR, var, y,
    sprintf("prism_%s_us_25m_%s.zip", var, ym)
  )

  if (!file.exists(zip_file)) stop("Missing PRISM archive: ", zip_file)

  out_dir <- file.path(PRISM_EXTRACT_DIR, var)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, sprintf("%s_%s.rds", var, ym))

  if (file.exists(out_file) && !PRISM_FORCE) {
    return(invisible(out_file))
  }

  td <- tempfile(pattern = paste0("prism_", var, "_", ym, "_"))
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  utils::unzip(zip_file, exdir = td)

  raster_files <- list.files(
    td,
    pattern = "\\.(bil|tif|tiff)$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (!length(raster_files)) {
    stop("No raster found inside: ", zip_file)
  }

  preferred <- raster_files[
    grepl(var, basename(raster_files), ignore.case = TRUE) &
      grepl(ym, basename(raster_files), fixed = TRUE)
  ]
  if (length(preferred)) raster_files <- preferred
  if (length(raster_files) != 1L) {
    stop(
      "Expected one PRISM raster for ", var, " ", ym,
      "; found ", length(raster_files), "."
    )
  }

  r <- terra::rast(raster_files[1])
  if (!terra::same.crs(r, "EPSG:4326")) {
    r <- terra::project(r, "EPSG:4326")
  }

  r <- terra::mask(terra::crop(r, ucrb_v), ucrb_v)
  df <- as.data.table(
    terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  )
  if (ncol(df) != 3L) {
    stop("Unexpected extracted raster shape for ", var, " ", ym, ".")
  }

  setnames(df, c("lon", "lat", "value"))
  df[value == -9999, value := NA_real_]
  if (any(!is.finite(df$value))) {
    stop("Non-finite extracted values for ", var, " ", ym, ".")
  }
  df[, date := date]
  setcolorder(df, c("lon", "lat", "date", "value"))

  saveRDS(df, out_file)
  invisible(out_file)
}

for (var in vars) {
  cat("\n=== extracting ", var, " ===\n", sep = "")
  for (d in dates) {
    extract_one(var, d)
    if (as.integer(format(d, "%m")) == 12L) {
      cat("Completed ", format(d, "%Y"), "\n", sep = "")
    }
  }
}

read_var <- function(var) {
  files <- file.path(
    PRISM_EXTRACT_DIR, var,
    sprintf("%s_%s.rds", var, format(dates, "%Y%m"))
  )
  if (!all(file.exists(files))) {
    stop("One or more extracted monthly files are missing for ", var, ".")
  }
  z <- rbindlist(lapply(files, readRDS), use.names = TRUE)
  setnames(z, "value", var)
  z
}

ppt <- read_var("ppt")
tmin <- read_var("tmin")
tmax <- read_var("tmax")

grid <- merge(ppt, tmin, by = c("lon", "lat", "date"), all = TRUE)
grid <- merge(grid, tmax, by = c("lon", "lat", "date"), all = TRUE)
setorder(grid, date, lat, lon)
grid[, tmean := 0.5 * (tmin + tmax)]

required <- c("ppt", "tmin", "tmax", "tmean")
if (any(!is.finite(as.matrix(grid[, ..required])))) {
  stop("Merged from-scratch PRISM grid contains non-finite values.")
}

date_counts <- grid[, .N, by = date]
if (!identical(sort(unique(grid$date)), PRISM_EXPECTED_DATES) ||
    uniqueN(date_counts$N) != 1L) {
  stop("From-scratch PRISM grid failed temporal/spatial completeness QC.")
}

saveRDS(grid, PRISM_FROM_SCRATCH_GRID_FILE)

fwrite(
  date_counts[order(date)],
  file.path(PRISM_AUDIT_DIR, "91_from_scratch_grid_date_counts.csv")
)

cat("\nFrom-scratch full-UCRB grid written to:\n  ",
    PRISM_FROM_SCRATCH_GRID_FILE, "\n", sep = "")
cat(
  "To use it downstream, set:\n",
  "  export UCRBSNOWFLOW_PRISM_GRID_FILE='",
  PRISM_FROM_SCRATCH_GRID_FILE, "'\n",
  sep = ""
)
