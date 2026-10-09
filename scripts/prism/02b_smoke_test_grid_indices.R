# PRISM 02b ====================================================================
# SMOKE TEST GRID-CELL PET / DROUGHT-INDEX CALCULATION
#
# Runs the exact same cell-level implementation used by script 03 on a small,
# spatially distributed sample of cells. This catches package/runtime failures
# and provides a rough full-run timing estimate without writing canonical
# index chunks.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(SPEI)
  library(scPDSI)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")
source("R/prism_grid_utils.R")
source("R/prism_index_utils.R")

required_files <- c(PRISM_RECOVERED_GRID_FILE, PRISM_SPATIAL_DOMAIN_FILE)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

n_smoke <- as.integer(
  Sys.getenv("UCRBSNOWFLOW_PRISM_SMOKE_CELLS", unset = "8")
)
if (!is.finite(n_smoke) || n_smoke < 1L) {
  stop("UCRBSNOWFLOW_PRISM_SMOKE_CELLS must be a positive integer.")
}

x <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!inherits(x$date, "Date")) x[, date := as.Date(date)]

domains <- fread(PRISM_SPATIAL_DOMAIN_FILE)
if (!all(c("cell_id", "lon", "lat") %in% names(domains))) {
  stop("Spatial-domain table is malformed.")
}
if (nrow(domains) != PRISM_EXPECTED_FULL_GRID_CELLS ||
    !identical(sort(domains$cell_id), seq_len(PRISM_EXPECTED_FULL_GRID_CELLS))) {
  stop("Spatial-domain table does not contain the complete cell_id sequence.")
}

assign_prism_cell_ids(x)

x[
  domains,
  on = "cell_id",
  `:=`(
    cell_lon = i.lon,
    cell_lat = i.lat
  )
]

if ("pet_thorn" %in% names(x)) {
  x[, pet_thorn_legacy := pet_thorn]
} else {
  x[, pet_thorn_legacy := NA_real_]
}

setkey(x, cell_id, date)

sample_ids <- unique(as.integer(round(seq(
  1,
  PRISM_EXPECTED_FULL_GRID_CELLS,
  length.out = min(n_smoke, PRISM_EXPECTED_FULL_GRID_CELLS)
))))

parts <- lapply(sample_ids, function(id) x[J(id), nomatch = 0L])
names(parts) <- as.character(sample_ids)

cat("\nSmoke-test cells:", paste(sample_ids, collapse = ", "), "\n")

t0 <- proc.time()[["elapsed"]]
res <- lapply(parts, calc_prism_cell_indices)
elapsed <- proc.time()[["elapsed"]] - t0

idx <- rbindlist(
  Map(
    function(z, id) {
      out <- copy(z$index)
      out[, cell_id := id]
      out
    },
    res,
    sample_ids
  ),
  use.names = TRUE
)
petdiag <- rbindlist(lapply(res, `[[`, "pet_diag"), use.names = TRUE)

finite_qc <- rbindlist(lapply(PRISM_INDEX_NAMES, function(v) {
  data.table(
    variable = v,
    n_total = nrow(idx),
    n_finite = sum(is.finite(idx[[v]])),
    first_finite_date = {
      ii <- which(is.finite(idx[[v]]))
      if (length(ii)) min(idx$date[ii]) else as.Date(NA)
    }
  )
}))

timing <- data.table(
  smoke_cells = length(sample_ids),
  elapsed_seconds = elapsed,
  seconds_per_cell = elapsed / length(sample_ids),
  estimated_serial_hours = elapsed / length(sample_ids) *
    PRISM_EXPECTED_FULL_GRID_CELLS / 3600,
  configured_workers = PRISM_N_WORKERS,
  idealized_parallel_hours = elapsed / length(sample_ids) *
    PRISM_EXPECTED_FULL_GRID_CELLS /
    max(1L, PRISM_N_WORKERS) / 3600
)

fwrite(
  timing,
  file.path(PRISM_AUDIT_DIR, "02b_index_smoke_timing.csv")
)
fwrite(
  finite_qc,
  file.path(PRISM_AUDIT_DIR, "02b_index_smoke_finite_QC.csv")
)
fwrite(
  petdiag,
  file.path(PRISM_AUDIT_DIR, "02b_index_smoke_pet_diagnostic.csv")
)

cat("\nSmoke-test timing:\n")
print(timing)
cat("\nIndex finite-value QC:\n")
print(finite_qc)
cat("\nPET comparison diagnostic:\n")
print(petdiag)

if (any(finite_qc$n_finite == 0L)) {
  stop("At least one smoke-test drought index has no finite values.")
}

cat("\nPRISM grid-cell drought-index smoke test passed.\n")
