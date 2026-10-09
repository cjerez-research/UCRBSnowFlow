# PRISM 00b ====================================================================
# DIAGNOSE GRID GEOMETRY / COORDINATE REGIMES
#
# The recovered monthly PRISM object contains a constant number of rows per
# month, but exact floating-point lon/lat pairs may differ across subsets of
# the record. This script determines whether those differences are merely
# coordinate precision or a material grid shift before any canonical cell IDs
# are constructed.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

if (!file.exists(PRISM_RECOVERED_GRID_FILE)) {
  stop("Recovered PRISM grid not found: ", PRISM_RECOVERED_GRID_FILE)
}

x <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!inherits(x$date, "Date")) x[, date := as.Date(date)]

required <- c("lon", "lat", "date")
missing <- setdiff(required, names(x))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

date_counts <- x[, .N, by = date][order(date)]
if (uniqueN(date_counts$N) != 1L) {
  stop("Monthly row counts are not constant; resolve that before geometry diagnostics.")
}

n_month <- date_counts$N[1L]
ref_date <- min(x$date)
ref <- unique(x[date == ref_date, .(lon, lat)])
setorder(ref, lat, lon)

# Count exact matches to the first-month grid for every month.
exact_ref <- x[
  ref,
  on = .(lon, lat),
  nomatch = 0L,
  .N,
  by = date
]
all_dates <- data.table(date = sort(unique(x$date)))
exact_ref <- merge(all_dates, exact_ref, by = "date", all.x = TRUE)
exact_ref[is.na(N), N := 0L]
setnames(exact_ref, "N", "n_exact_ref_cells")

nonref_dates <- exact_ref[n_exact_ref_cells != n_month, date]

cat("\nReference month:", as.character(ref_date), "\n")
cat("Cells per month:", n_month, "\n")
cat("Exact unique lon/lat pairs over full record:",
    uniqueN(x, by = c("lon", "lat")), "\n")
cat("Months not exactly matching reference grid:", length(nonref_dates), "\n")

if (!length(nonref_dates)) {
  cat("All months use exactly the same lon/lat pairs.\n")
  fwrite(
    exact_ref,
    file.path(PRISM_AUDIT_DIR, "00b_grid_geometry_exact_reference_matches.csv")
  )
  quit(save = "no", status = 0)
}

alt_date <- nonref_dates[1L]
alt <- unique(x[date == alt_date, .(lon, lat)])
setorder(alt, lat, lon)

if (nrow(ref) != nrow(alt)) {
  stop("Reference and alternate grids have different cell counts.")
}

# Rowwise comparison after deterministic spatial sorting. With equal-size
# regular grids, this reveals whether the two coordinate regimes are the same
# physical grid represented with slightly different floating-point values.
delta <- data.table(
  ref_lon = ref$lon,
  ref_lat = ref$lat,
  alt_lon = alt$lon,
  alt_lat = alt$lat
)
delta[, `:=`(
  dlon = alt_lon - ref_lon,
  dlat = alt_lat - ref_lat
)]

precision_summary <- rbindlist(lapply(3:10, function(d) {
  ref_r <- unique(ref[, .(lon = round(lon, d), lat = round(lat, d))])
  alt_r <- unique(alt[, .(lon = round(lon, d), lat = round(lat, d))])
  data.table(
    digits = d,
    ref_cells = nrow(ref_r),
    alt_cells = nrow(alt_r),
    same_set = fsetequal(ref_r, alt_r)
  )
}))

delta_summary <- data.table(
  reference_date = ref_date,
  alternate_date = alt_date,
  n_cells = nrow(ref),
  max_abs_dlon = max(abs(delta$dlon)),
  median_abs_dlon = median(abs(delta$dlon)),
  max_abs_dlat = max(abs(delta$dlat)),
  median_abs_dlat = median(abs(delta$dlat)),
  mean_dlon = mean(delta$dlon),
  mean_dlat = mean(delta$dlat)
)

# Determine whether the alternate grid explains all remaining months exactly.
exact_alt <- x[
  alt,
  on = .(lon, lat),
  nomatch = 0L,
  .N,
  by = date
]
exact_alt <- merge(all_dates, exact_alt, by = "date", all.x = TRUE)
exact_alt[is.na(N), N := 0L]
setnames(exact_alt, "N", "n_exact_alt_cells")

regimes <- merge(exact_ref, exact_alt, by = "date", all = TRUE)
regimes[, grid_regime := fifelse(
  n_exact_ref_cells == n_month, "reference",
  fifelse(n_exact_alt_cells == n_month, "alternate", "other_or_partial")
)]

fwrite(
  regimes,
  file.path(PRISM_AUDIT_DIR, "00b_grid_geometry_regimes.csv")
)
fwrite(
  precision_summary,
  file.path(PRISM_AUDIT_DIR, "00b_grid_geometry_rounding_test.csv")
)
fwrite(
  delta_summary,
  file.path(PRISM_AUDIT_DIR, "00b_grid_geometry_delta_summary.csv")
)

cat("\nFirst alternate-grid month:", as.character(alt_date), "\n")
cat("\nCoordinate delta summary:\n")
print(delta_summary)
cat("\nRounded-coordinate set equality:\n")
print(precision_summary)
cat("\nGrid-regime counts:\n")
print(regimes[, .N, by = grid_regime][order(grid_regime)])
cat("\nFirst/last month by regime:\n")
print(regimes[, .(first = min(date), last = max(date), n_months = .N), by = grid_regime])
