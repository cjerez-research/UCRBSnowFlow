# PRISM 01 =====================================================================
# VALIDATE RECOVERED FULL-UCRB MONTHLY GRID
#
# Validates the repaired 1920-01 through 2025-10 gridded PRISM object before
# any new drought indices are calculated. The recovered file is a large local
# cache/input and is not committed to Git.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")
source("R/prism_grid_utils.R")

if (!file.exists(PRISM_RECOVERED_GRID_FILE)) {
  stop(
    "Recovered PRISM grid not found:\n  ", PRISM_RECOVERED_GRID_FILE,
    "\nSet UCRBSNOWFLOW_PRISM_GRID_FILE if it is stored elsewhere."
  )
}

x <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))

required <- c("lon", "lat", "date", "ppt", "tmin", "tmax")
missing <- setdiff(required, names(x))
if (length(missing)) {
  stop("Recovered grid missing columns: ", paste(missing, collapse = ", "))
}

if (!inherits(x$date, "Date")) x[, date := as.Date(date)]
if (anyNA(x$date)) stop("Unparseable dates in recovered PRISM grid.")

date_counts <- x[, .N, by = date][order(date)]

# Assign stable cell IDs by within-month spatial rank and validate every
# monthly geometry against the January 1920 reference grid.
grid_info <- assign_prism_cell_ids(
  x,
  expected_dates = PRISM_RECOVERED_EXPECTED_DATES
)
geometry_qc <- grid_info$geometry_qc
cell_counts <- x[, .N, by = cell_id]

core_na <- data.table(
  variable = c("ppt", "tmin", "tmax"),
  n_nonfinite = vapply(
    c("ppt", "tmin", "tmax"),
    function(v) sum(!is.finite(x[[v]])),
    numeric(1)
  )
)

pet_na <- data.table()
if ("pet_thorn" %in% names(x)) {
  pet_na <- x[, .(
    n_cells = .N,
    pet_thorn_nonfinite = sum(!is.finite(pet_thorn))
  ), by = date][pet_thorn_nonfinite > 0][order(date)]
}

qc <- data.table(
  check = c(
    "expected_unique_months",
    "expected_date_vector",
    "constant_cells_per_month",
    "expected_full_grid_cells",
    "ranked_unique_grid_cells",
    "each_cell_has_all_months",
    "all_monthly_geometries_within_tolerance",
    "finite_core_climate"
  ),
  expected = c(
    PRISM_EXPECTED_MONTHS, 1L, 1L,
    PRISM_EXPECTED_FULL_GRID_CELLS, PRISM_EXPECTED_FULL_GRID_CELLS, 1L, 1L, 0L
  ),
  actual = c(
    uniqueN(x$date),
    as.integer(identical(sort(unique(x$date)), PRISM_EXPECTED_DATES)),
    as.integer(uniqueN(date_counts$N) == 1L),
    if (nrow(date_counts)) date_counts$N[1] else NA_integer_,
    uniqueN(x$cell_id),
    as.integer(all(cell_counts$N == PRISM_EXPECTED_MONTHS)),
    as.integer(all(geometry_qc$pass)),
    sum(core_na$n_nonfinite)
  )
)
qc[, pass := expected == actual]

fwrite(qc, file.path(PRISM_AUDIT_DIR, "01_recovered_grid_hard_QC.csv"))
fwrite(date_counts, file.path(PRISM_AUDIT_DIR, "01_recovered_grid_date_counts.csv"))
fwrite(geometry_qc, file.path(PRISM_AUDIT_DIR, "01_recovered_grid_geometry_QC.csv"))
fwrite(core_na, file.path(PRISM_AUDIT_DIR, "01_recovered_grid_core_nonfinite.csv"))
if (nrow(pet_na)) {
  fwrite(pet_na, file.path(PRISM_AUDIT_DIR, "01_recovered_grid_pet_nonfinite_by_month.csv"))
}

writeLines(
  capture.output({
    cat("Recovered PRISM grid:\n", PRISM_RECOVERED_GRID_FILE, "\n\n")
    print(qc)
    cat("\nCore non-finite values:\n")
    print(core_na)
    cat("\nExisting PET non-finite months:\n")
    print(pet_na)
  }),
  file.path(PRISM_AUDIT_DIR, "01_recovered_grid_report.txt")
)

print(qc)
if (any(!qc$pass)) stop("Recovered PRISM grid failed hard QC.")

cat("\nRecovered full-UCRB PRISM grid passed hard QC.\n")
if (nrow(pet_na)) {
  cat("Existing PET has non-finite values; these will be recomputed by grid cell.\n")
}
