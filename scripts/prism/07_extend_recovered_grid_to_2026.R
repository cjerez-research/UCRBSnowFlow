# PRISM 07 =====================================================================
# REPLACE 2025 WITH CURRENT STABLE PRISM AND EXTEND THROUGH JUN-2026
#
# Rationale:
#   The recovered archive ends in Oct-2025, when much of calendar year 2025
#   was still inside PRISM's rolling monthly revision window. Current official
#   PRISM is therefore used for all months from Jan-2025 onward.
#
# Stable overlap:
#   Dec-2024 is downloaded again and must agree with the recovered archive
#   before the splice is accepted.
#
# Required download:
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_START=2024-12-01 \
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_END=2026-06-01 \
#   Rscript scripts/prism/90_download_prism_monthly.R
#
# This script does NOT activate ANALYSIS_END=2026 or PRISM_END_DATE=2026-06.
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
      "\nDownload Dec-2024 through Jun-2026 with script 90 first."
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

cat("\nExtracting current official PRISM Dec-2024 through Jun-2026...\n")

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

current <- rbindlist(monthly, use.names = TRUE)
within_geom <- rbindlist(
  lapply(monthly, attr, which = "within_month_geometry_qc")
)

legacy <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!inherits(legacy$date, "Date")) legacy[, date := as.Date(date)]

# ---------------------------------------------------------------------------
# Stable overlap: Dec-2024
# ---------------------------------------------------------------------------

compare_one_month <- function(target_date, strict = FALSE) {
  # Avoid data.table name masking: using an argument called 'date' inside
  # DT[date == date] resolves both symbols to the column and selects all rows.
  target_date <- as.Date(target_date, origin = "1970-01-01")

  old <- legacy[
    date == target_date,
    .(lon, lat, ppt, tmin, tmax)
  ]
  new <- current[
    date == target_date,
    .(lon, lat, ppt, tmin, tmax)
  ]

  setorder(old, lat, lon)
  setorder(new, lat, lon)

  if (nrow(old) != PRISM_EXPECTED_FULL_GRID_CELLS ||
      nrow(new) != PRISM_EXPECTED_FULL_GRID_CELLS) {
    stop(
      "Overlap month ", as.character(target_date),
      " has old/new cell counts ", nrow(old), "/", nrow(new),
      "; expected ", PRISM_EXPECTED_FULL_GRID_CELLS, " each."
    )
  }

  vars0 <- c("ppt", "tmin", "tmax")
  ans <- rbindlist(lapply(vars0, function(v) {
    a <- old[[v]]
    b <- new[[v]]
    data.table(
      date = target_date,
      variable = v,
      old_mean = mean(a),
      new_mean = mean(b),
      mean_difference = mean(b - a),
      median_abs_difference = median(abs(b - a)),
      rmse_difference = sqrt(mean((b - a)^2)),
      max_abs_difference = max(abs(b - a)),
      spatial_correlation = cor(a, b)
    )
  }))

  geom <- data.table(
    date = target_date,
    variable = c("lon", "lat"),
    max_abs_difference = c(
      max(abs(new$lon - old$lon)),
      max(abs(new$lat - old$lat))
    ),
    tolerance = PRISM_GRID_TOLERANCE_DEG
  )
  geom[, pass := max_abs_difference <= tolerance]

  if (strict) {
    value_qc <- ans[
      ,
      .(
        variable,
        max_abs_difference,
        tolerance = PRISM_EXTENSION_VALUE_TOLERANCE,
        pass = max_abs_difference <= PRISM_EXTENSION_VALUE_TOLERANCE
      )
    ]
    return(list(summary = ans, hard_qc = rbindlist(list(geom, value_qc), fill = TRUE)))
  }

  list(summary = ans, hard_qc = geom)
}

stable <- compare_one_month(PRISM_EXTENSION_OVERLAP_DATE, strict = TRUE)

cat("\nStable Dec-2024 overlap QC:\n")
print(stable$hard_qc)

fwrite(
  stable$hard_qc,
  file.path(PRISM_AUDIT_DIR, "07_Dec2024_stable_overlap_QC.csv")
)
fwrite(
  stable$summary,
  file.path(PRISM_AUDIT_DIR, "07_Dec2024_stable_overlap_summary.csv")
)

if (any(!stable$hard_qc$pass)) {
  stop(
    "Stable Dec-2024 overlap differs from the recovered grid. ",
    "Do not splice the current PRISM archive until the source mismatch is resolved."
  )
}

# ---------------------------------------------------------------------------
# Audit revisions in Jan-Oct 2025.
# Differences are expected because these months were recent when the recovered
# archive was created. They are recorded, not treated as failures.
# ---------------------------------------------------------------------------

revision_dates <- seq(
  PRISM_EXTENSION_REPLACE_START_DATE,
  min(PRISM_END_DATE, as.Date("2025-10-01")),
  by = "month"
)

revision_diag <- rbindlist(lapply(revision_dates, function(d) {
  compare_one_month(d, strict = FALSE)$summary
}))
fwrite(
  revision_diag,
  file.path(PRISM_AUDIT_DIR, "07_2025_revision_diagnostics.csv")
)

cat("\nRecovered-vs-current 2025 revision diagnostics:\n")
print(revision_diag)

# ---------------------------------------------------------------------------
# Splice: recovered through Dec-2024, current official PRISM Jan-2025 onward.
# ---------------------------------------------------------------------------

current_new <- current[date >= PRISM_EXTENSION_REPLACE_START_DATE]

combined <- rbindlist(
  list(
    legacy[date < PRISM_EXTENSION_REPLACE_START_DATE],
    current_new[, .(lon, lat, date, ppt, tmin, tmax, tmean)]
  ),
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
    "current_replacement_first_month",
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
    as.integer(PRISM_EXTENSION_REPLACE_START_DATE),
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
    as.integer(min(current_new$date)),
    as.integer(max(current_new$date))
  )
)
hard_qc[, pass := expected == actual]

fwrite(
  within_geom,
  file.path(PRISM_AUDIT_DIR, "07_current_archive_within_month_geometry_QC.csv")
)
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

saveRDS(current, PRISM_EXTENSION_GRID_FILE)
saveRDS(combined, PRISM_EXTENDED_GRID_FILE)

cat("\nExtended PRISM grid written to:\n  ",
    PRISM_EXTENDED_GRID_FILE, "\n", sep = "")
cat("Splice: recovered through 2024-12; current official PRISM from 2025-01.\n")
cat("Months: ", min(combined$date), " through ", max(combined$date), "\n", sep = "")
cat("Rows: ", nrow(combined), "\n", sep = "")
