# PRISM 07 =====================================================================
# EXTRACT AND APPEND OCT-2025 THROUGH JUN-2026 PRISM EXTENSION
#
# Prerequisite:
#   Download the overlap + extension months with script 90:
#
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_START=2025-10-01 \
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_END=2026-06-01 \
#   Rscript scripts/prism/90_download_prism_monthly.R
#
# October 2025 is intentionally re-extracted as an overlap month. Its geometry
# and climate values are compared against the recovered legacy grid before the
# new Nov-2025 through Jun-2026 months are appended.
#
# This script DOES NOT change ANALYSIS_END or the active PRISM_END_DATE.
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
source("R/prism_grid_utils.R")

for (f in c(PRISM_RECOVERED_GRID_FILE, PRISM_UCRB_SHP_FILE)) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}

vars <- c("ppt", "tmin", "tmax")
dates <- PRISM_EXTENSION_DATES

ucrb_sf <- sf::st_read(PRISM_UCRB_SHP_FILE, quiet = TRUE)
ucrb_sf <- sf::st_transform(ucrb_sf, "EPSG:4326")
ucrb_v <- terra::vect(ucrb_sf)

extract_month <- function(var, date) {
  date <- as.Date(date, origin = "1970-01-01")
  y  <- format(date, "%Y")
  ym <- format(date, "%Y%m")
  zip_file <- file.path(
    PRISM_RAW_DIR, var, y,
    sprintf("prism_%s_us_25m_%s.zip", var, ym)
  )

  if (!file.exists(zip_file)) {
    stop(
      "Missing PRISM archive: ", zip_file,
      "\nRun scripts/prism/90_download_prism_monthly.R for 2025-10 through 2026-06 first."
    )
  }

  td <- tempfile(pattern = paste0("prism_ext_", var, "_", ym, "_"))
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
  df <- as.data.table(terra::as.data.frame(r, xy = TRUE, na.rm = TRUE))

  if (ncol(df) != 3L) {
    stop("Unexpected raster shape for ", var, " ", ym, ".")
  }

  setnames(df, c("lon", "lat", "value"))
  df[value == -9999, value := NA_real_]
  if (any(!is.finite(df$value))) {
    stop("Non-finite extracted values for ", var, " ", ym, ".")
  }

  setorder(df, lat, lon)
  if (nrow(df) != PRISM_EXPECTED_FULL_GRID_CELLS) {
    stop(
      var, " ", ym, " has ", nrow(df), " UCRB cells; expected ",
      PRISM_EXPECTED_FULL_GRID_CELLS, "."
    )
  }

  df[, cell_id := seq_len(.N)]
  df[, date := date]
  setcolorder(df, c("date", "cell_id", "lon", "lat", "value"))
  df
}

cat("\nExtracting PRISM overlap + WY2026 extension months...\n")

monthly <- lapply(seq_along(dates), function(i) {
  d <- dates[i]
  pieces <- lapply(vars, extract_month, date = d)
  names(pieces) <- vars

  ref <- pieces[["ppt"]][, .(cell_id, lon, lat)]
  geom_qc <- rbindlist(lapply(c("tmin", "tmax"), function(v) {
    z <- pieces[[v]]
    data.table(
      date = d,
      variable = v,
      max_abs_dlon = max(abs(z$lon - ref$lon)),
      max_abs_dlat = max(abs(z$lat - ref$lat))
    )
  }))

  if (any(geom_qc$max_abs_dlon > PRISM_GRID_TOLERANCE_DEG) ||
      any(geom_qc$max_abs_dlat > PRISM_GRID_TOLERANCE_DEG)) {
    print(geom_qc)
    stop("PRISM variables do not share the same grid for ", as.character(d), ".")
  }

  out <- pieces[["ppt"]][, .(date, cell_id, lon, lat, ppt = value)]
  out[, tmin := pieces[["tmin"]]$value]
  out[, tmax := pieces[["tmax"]]$value]
  out[, tmean := 0.5 * (tmin + tmax)]

  attr(out, "within_month_geometry_qc") <- geom_qc
  out
})

extension_all <- rbindlist(monthly, use.names = TRUE)
within_geom <- rbindlist(lapply(monthly, attr, which = "within_month_geometry_qc"))

# ---------------------------------------------------------------------------
# October 2025 overlap validation against the recovered grid
# ---------------------------------------------------------------------------

legacy <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!inherits(legacy$date, "Date")) legacy[, date := as.Date(date)]

old_oct <- legacy[
  date == PRISM_EXTENSION_OVERLAP_DATE,
  .(lon, lat, ppt, tmin, tmax)
]
new_oct <- extension_all[
  date == PRISM_EXTENSION_OVERLAP_DATE,
  .(lon, lat, ppt, tmin, tmax)
]

setorder(old_oct, lat, lon)
setorder(new_oct, lat, lon)

if (nrow(old_oct) != PRISM_EXPECTED_FULL_GRID_CELLS ||
    nrow(new_oct) != PRISM_EXPECTED_FULL_GRID_CELLS) {
  stop("October 2025 overlap does not contain the expected UCRB cell count.")
}

overlap_qc <- data.table(
  variable = c("lon", "lat", "ppt", "tmin", "tmax"),
  max_abs_difference = c(
    max(abs(new_oct$lon  - old_oct$lon)),
    max(abs(new_oct$lat  - old_oct$lat)),
    max(abs(new_oct$ppt  - old_oct$ppt)),
    max(abs(new_oct$tmin - old_oct$tmin)),
    max(abs(new_oct$tmax - old_oct$tmax))
  ),
  tolerance = c(
    PRISM_GRID_TOLERANCE_DEG,
    PRISM_GRID_TOLERANCE_DEG,
    rep(PRISM_EXTENSION_VALUE_TOLERANCE, 3)
  )
)
overlap_qc[, pass := max_abs_difference <= tolerance]

fwrite(
  within_geom,
  file.path(PRISM_AUDIT_DIR, "07_extension_within_month_geometry_QC.csv")
)
fwrite(
  overlap_qc,
  file.path(PRISM_AUDIT_DIR, "07_Oct2025_overlap_QC.csv")
)

cat("\nOctober 2025 overlap QC:\n")
print(overlap_qc)

if (any(!overlap_qc$pass)) {
  stop(
    "October 2025 overlap differs from the recovered grid. ",
    "Do not append the extension until the source/product mismatch is resolved."
  )
}

# ---------------------------------------------------------------------------
# Append Nov-2025 through Jun-2026 and validate the complete grid
# ---------------------------------------------------------------------------

extension_new <- extension_all[date >= PRISM_EXTENSION_START_DATE]

# The recovered object may contain PET/water-balance columns. Preserve them for
# audit; the extension months intentionally leave those fields NA because PET
# and drought indices are recomputed from climate by script 03.
combined <- rbindlist(
  list(legacy, extension_new[, .(lon, lat, date, ppt, tmin, tmax, tmean)]),
  use.names = TRUE,
  fill = TRUE
)

setorder(combined, date, lat, lon)

extended_dates <- seq(PRISM_START_DATE, PRISM_EXTENSION_END_DATE, by = "month")
grid_info <- assign_prism_cell_ids(
  combined,
  expected_n = PRISM_EXPECTED_FULL_GRID_CELLS,
  expected_dates = extended_dates,
  reference_date = PRISM_REFERENCE_GRID_DATE,
  tolerance_deg = PRISM_GRID_TOLERANCE_DEG
)
geometry_qc <- grid_info$geometry_qc

core_vars <- c("ppt", "tmin", "tmax")
hard_qc <- data.table(
  check = c(
    "expected_unique_months",
    "expected_date_vector",
    "constant_cells_per_month",
    "expected_full_grid_cells",
    "each_cell_has_all_months",
    "all_monthly_geometries_within_tolerance",
    "finite_core_climate",
    "extension_first_month",
    "extension_last_month"
  ),
  expected = c(
    length(extended_dates),
    1L,
    1L,
    PRISM_EXPECTED_FULL_GRID_CELLS,
    1L,
    1L,
    0L,
    as.integer(PRISM_EXTENSION_START_DATE),
    as.integer(PRISM_EXTENSION_END_DATE)
  ),
  actual = c(
    uniqueN(combined$date),
    as.integer(identical(sort(unique(combined$date)), extended_dates)),
    as.integer(uniqueN(combined[, .N, by = date]$N) == 1L),
    combined[date == min(date), .N],
    as.integer(all(combined[, .N, by = cell_id]$N == length(extended_dates))),
    as.integer(all(geometry_qc$pass)),
    sum(!is.finite(as.matrix(combined[, ..core_vars]))),
    as.integer(min(extension_new$date)),
    as.integer(max(extension_new$date))
  )
)
hard_qc[, pass := expected == actual]

fwrite(
  hard_qc,
  file.path(PRISM_AUDIT_DIR, "07_extended_grid_hard_QC.csv")
)
fwrite(
  geometry_qc,
  file.path(PRISM_AUDIT_DIR, "07_extended_grid_geometry_QC.csv")
)

print(hard_qc)
if (any(!hard_qc$pass)) {
  stop("Extended 1920-2026 PRISM grid failed hard QC.")
}

saveRDS(extension_all, PRISM_EXTENSION_GRID_FILE)
saveRDS(combined, PRISM_EXTENDED_GRID_FILE)

cat("\nExtended PRISM grid written to:\n  ",
    PRISM_EXTENDED_GRID_FILE, "\n", sep = "")
cat("Months: ", min(combined$date), " through ", max(combined$date), "\n", sep = "")
cat("Rows: ", nrow(combined), "\n", sep = "")
