# PRISM 07 =====================================================================
# BUILD WY2026 CLIMATE EXTENSION (OCT-2025 THROUGH JUN-2026)
#
# Historical drought indices remain based on the recovered PRISM archive.
# For WY2026, only meteorological forcing after the antecedent Sep-2025 drought
# state is needed:
#   Oct-2025--Mar-2026  >=6500-ft cold-season climate
#   Apr-2026--Jun-2026  full-UCRB spring climate
#
# Current official PRISM is therefore used from Oct-2025 onward. October 2025
# is compared with the recovered archive as a revision diagnostic only; exact
# values are NOT required to match. Grid geometry and cell counts are hard QC.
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

required_files <- c(
  PRISM_RECOVERED_GRID_FILE,
  PRISM_SPATIAL_DOMAIN_FILE,
  PRISM_MONTHLY_CLIMATE_BASE_FILE,
  PRISM_UCRB_SHP_FILE
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

vars <- c("ppt", "tmin", "tmax")
dates <- PRISM_EXTENSION_DATES

domains <- fread(PRISM_SPATIAL_DOMAIN_FILE)
if (!all(c("cell_id", "lon", "lat", "headwater6500") %in% names(domains))) {
  stop("Spatial-domain table is malformed.")
}
setorder(domains, cell_id)

if (nrow(domains) != PRISM_EXPECTED_FULL_GRID_CELLS ||
    !identical(domains$cell_id, seq_len(PRISM_EXPECTED_FULL_GRID_CELLS))) {
  stop("Spatial-domain table does not contain the complete canonical grid.")
}

n_headwater <- domains[headwater6500 == TRUE, .N]

ucrb_sf <- sf::st_read(PRISM_UCRB_SHP_FILE, quiet = TRUE)
ucrb_sf <- sf::st_transform(ucrb_sf, "EPSG:4326")
ucrb_v <- terra::vect(ucrb_sf)

extract_month <- function(var, target_date) {
  target_date <- as.Date(target_date, origin = "1970-01-01")
  y  <- format(target_date, "%Y")
  ym <- format(target_date, "%Y%m")

  zip_file <- file.path(
    PRISM_RAW_DIR, var, y,
    sprintf("prism_%s_us_25m_%s.zip", var, ym)
  )
  if (!file.exists(zip_file)) {
    stop("Missing downloaded PRISM archive: ", zip_file)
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
  preferred <- raster_files[
    grepl(var, basename(raster_files), ignore.case = TRUE) &
      grepl(ym, basename(raster_files), fixed = TRUE)
  ]
  if (length(preferred)) raster_files <- preferred
  if (length(raster_files) != 1L) {
    stop("Expected one raster for ", var, " ", ym, "; found ", length(raster_files), ".")
  }

  r <- terra::rast(raster_files[1])
  if (!terra::same.crs(r, "EPSG:4326")) {
    r <- terra::project(r, "EPSG:4326")
  }

  r <- terra::mask(terra::crop(r, ucrb_v), ucrb_v)
  df <- as.data.table(terra::as.data.frame(r, xy = TRUE, na.rm = TRUE))
  if (ncol(df) != 3L) stop("Unexpected raster shape for ", var, " ", ym, ".")

  setnames(df, c("lon", "lat", "value"))
  df[value == -9999, value := NA_real_]
  if (any(!is.finite(df$value))) {
    stop("Non-finite extracted values for ", var, " ", ym, ".")
  }

  setorder(df, lat, lon)
  if (nrow(df) != PRISM_EXPECTED_FULL_GRID_CELLS) {
    stop(
      var, " ", ym, " has ", nrow(df), " cells; expected ",
      PRISM_EXPECTED_FULL_GRID_CELLS, "."
    )
  }

  df[, cell_id := seq_len(.N)]
  df[, date := target_date]
  df
}

cat("\nBuilding current PRISM climate extension Oct-2025 through Jun-2026...\n")

month_results <- lapply(seq_along(dates), function(i) {
  d <- dates[i]
  pieces <- lapply(vars, extract_month, target_date = d)
  names(pieces) <- vars

  ref <- pieces$ppt

  within_var_geom <- rbindlist(lapply(c("tmin", "tmax"), function(v) {
    z <- pieces[[v]]
    data.table(
      date = d,
      check = paste0(v, "_vs_ppt"),
      max_abs_dlon = max(abs(z$lon - ref$lon)),
      max_abs_dlat = max(abs(z$lat - ref$lat))
    )
  }))

  domain_geom <- data.table(
    date = d,
    check = "current_vs_canonical_domain",
    max_abs_dlon = max(abs(ref$lon - domains$lon)),
    max_abs_dlat = max(abs(ref$lat - domains$lat))
  )

  geom <- rbindlist(list(within_var_geom, domain_geom))
  geom[, pass := max_abs_dlon <= PRISM_GRID_TOLERANCE_DEG &
                  max_abs_dlat <= PRISM_GRID_TOLERANCE_DEG]

  if (any(!geom$pass)) {
    print(geom)
    stop("Grid-geometry QC failed for ", as.character(d), ".")
  }

  z <- ref[, .(
    date, cell_id, lon, lat,
    ppt = value
  )]
  z[, tmin := pieces$tmin$value]
  z[, tmax := pieces$tmax$value]
  z[domains, on = "cell_id", headwater6500 := i.headwater6500]

  if (anyNA(z$headwater6500)) {
    stop("Spatial-domain assignment failed for ", as.character(d), ".")
  }

  full <- z[, .(
    ppt = mean(ppt),
    tmin = mean(tmin),
    tmax = mean(tmax),
    n_cells_full = .N
  ), by = date]

  head <- z[headwater6500 == TRUE, .(
    ppt_hw6500 = mean(ppt),
    tmin_hw6500 = mean(tmin),
    tmax_hw6500 = mean(tmax),
    n_cells_hw6500 = .N
  ), by = date]

  list(
    monthly = merge(full, head, by = "date"),
    geometry = geom,
    grid = z[, .(date, cell_id, lon, lat, ppt, tmin, tmax)]
  )
})

extension_monthly <- rbindlist(lapply(month_results, `[[`, "monthly"))
geometry_qc <- rbindlist(lapply(month_results, `[[`, "geometry"))
extension_grid <- rbindlist(lapply(month_results, `[[`, "grid"))

setorder(extension_monthly, date)
setorder(geometry_qc, date, check)

if (!identical(extension_monthly$date, PRISM_EXTENSION_DATES)) {
  stop("Extension monthly date vector is incorrect.")
}
if (any(extension_monthly$n_cells_full != PRISM_EXPECTED_FULL_GRID_CELLS) ||
    any(extension_monthly$n_cells_hw6500 != n_headwater)) {
  stop("Extension spatial cell counts are inconsistent.")
}

# October 2025: diagnostic comparison only. The recovered snapshot and current
# official PRISM are different vintages, so value differences are expected.
base <- as.data.table(readRDS(PRISM_MONTHLY_CLIMATE_BASE_FILE))
if (!inherits(base$date, "Date")) base[, date := as.Date(date)]

old_oct <- base[date == PRISM_EXTENSION_START_DATE]
new_oct <- extension_monthly[date == PRISM_EXTENSION_START_DATE]

climate_vars <- c(
  "ppt", "tmin", "tmax",
  "ppt_hw6500", "tmin_hw6500", "tmax_hw6500"
)
oct_diag <- rbindlist(lapply(climate_vars, function(v) {
  data.table(
    variable = v,
    recovered_value = old_oct[[v]],
    current_value = new_oct[[v]],
    current_minus_recovered = new_oct[[v]] - old_oct[[v]]
  )
}))

# Splice exactly at the WY2026 boundary.
final_monthly <- rbindlist(
  list(
    base[date < PRISM_EXTENSION_START_DATE],
    extension_monthly
  ),
  use.names = TRUE,
  fill = TRUE
)
setorder(final_monthly, date)

final_monthly[, climate_source := fifelse(
  date < PRISM_EXTENSION_START_DATE,
  "recovered_PRISM_archive",
  "current_official_PRISM"
)]

required_climate <- c(
  "ppt", "tmin", "tmax",
  "ppt_hw6500", "tmin_hw6500", "tmax_hw6500"
)

hard_qc <- data.table(
  check = c(
    "expected_unique_months",
    "expected_date_vector",
    "duplicate_dates",
    "finite_required_climate",
    "full_UCRB_cell_count",
    "headwater_cell_count",
    "all_extension_geometries_pass"
  ),
  expected = c(
    length(PRISM_EXPECTED_DATES), 1L, 0L, 0L,
    PRISM_EXPECTED_FULL_GRID_CELLS, n_headwater, 1L
  ),
  actual = c(
    uniqueN(final_monthly$date),
    as.integer(identical(final_monthly$date, PRISM_EXPECTED_DATES)),
    anyDuplicated(final_monthly$date),
    sum(!is.finite(as.matrix(final_monthly[, ..required_climate]))),
    extension_monthly$n_cells_full[1],
    extension_monthly$n_cells_hw6500[1],
    as.integer(all(geometry_qc$pass))
  )
)
hard_qc[, pass := expected == actual]

fwrite(
  geometry_qc,
  file.path(PRISM_AUDIT_DIR, "07_WY2026_extension_geometry_QC.csv")
)
fwrite(
  oct_diag,
  file.path(PRISM_AUDIT_DIR, "07_Oct2025_vintage_difference.csv")
)
fwrite(
  hard_qc,
  file.path(PRISM_AUDIT_DIR, "07_WY2026_climate_extension_hard_QC.csv")
)

print(hard_qc)
cat("\nOct-2025 recovered-vs-current climate diagnostic:\n")
print(oct_diag)

if (any(!hard_qc$pass)) {
  stop("WY2026 PRISM climate extension failed hard QC.")
}

saveRDS(extension_grid, PRISM_EXTENSION_GRID_FILE)
saveRDS(extension_monthly, PRISM_MONTHLY_CLIMATE_EXTENSION_FILE)
saveRDS(final_monthly, PRISM_MONTHLY_CLIMATE_FILE)

fwrite(extension_monthly, sub("\\.rds$", ".csv", PRISM_MONTHLY_CLIMATE_EXTENSION_FILE))
fwrite(final_monthly, sub("\\.rds$", ".csv", PRISM_MONTHLY_CLIMATE_FILE))

cat("\nFinal monthly climate product written to:\n  ",
    PRISM_MONTHLY_CLIMATE_FILE, "\n", sep = "")
cat("Historical climate: recovered archive through Sep-2025.\n")
cat("WY2026 climate: current official PRISM Oct-2025 through Jun-2026.\n")
