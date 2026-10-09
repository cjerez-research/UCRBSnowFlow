# PRISM 03 =====================================================================
# COMPUTE GRID-CELL DROUGHT INDICES AND SPATIAL MEANS
#
# Canonical method:
#   1. recompute Thornthwaite PET independently for each PRISM grid cell using
#      that cell's latitude;
#   2. compute SPI/SPEI/PDSI/PHDI independently for each cell;
#   3. average the resulting index values spatially over the full UCRB.
#
# Chunk files are cached so the long calculation can resume without repeating
# completed cells. The 23-million-row grid and chunk intermediates are not
# committed to Git; the compact monthly spatial-mean result is versioned.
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

required_files <- c(PRISM_RECOVERED_GRID_FILE, PRISM_SPATIAL_DOMAIN_FILE)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

x <- as.data.table(readRDS(PRISM_RECOVERED_GRID_FILE))
if (!inherits(x$date, "Date")) x[, date := as.Date(date)]

required <- c("lon", "lat", "date", "ppt", "tmin", "tmax")
missing <- setdiff(required, names(x))
if (length(missing)) stop("Grid missing: ", paste(missing, collapse = ", "))

domains <- fread(
  PRISM_SPATIAL_DOMAIN_FILE,
  colClasses = c(cell_key = "character")
)
if (!all(c("cell_key", "cell_id", "lon", "lat") %in% names(domains))) {
  stop("Spatial-domain table is malformed.")
}

x <- canonicalize_prism_coords(x)
assert_canonical_grid(x)

x[
  domains,
  on = "cell_key",
  `:=`(
    cell_id = i.cell_id,
    cell_lon = i.lon,
    cell_lat = i.lat
  )
]
if (anyNA(x$cell_id)) {
  stop("Some PRISM grid rows could not be assigned a canonical cell_id.")
}

if ("pet_thorn" %in% names(x)) {
  x[, pet_thorn_legacy := pet_thorn]
} else {
  x[, pet_thorn_legacy := NA_real_]
}

setkey(x, cell_id, date)

expected_dates <- PRISM_EXPECTED_DATES
start_vec <- c(
  as.integer(format(PRISM_START_DATE, "%Y")),
  as.integer(format(PRISM_START_DATE, "%m"))
)

clip_len <- function(z, n) {
  z <- as.numeric(z)
  if (length(z) >= n) head(z, n) else c(rep(NA_real_, n - length(z)), z)
}

calc_one_cell <- function(df) {
  setorder(df, date)

  if (!identical(df$date, expected_dates)) {
    stop("Cell ", df$cell_id[1], " does not contain the complete monthly date vector.")
  }

  if (any(!is.finite(df$ppt)) ||
      any(!is.finite(df$tmin)) ||
      any(!is.finite(df$tmax))) {
    stop("Non-finite climate value in cell ", df$cell_id[1], ".")
  }

  lat0 <- df$cell_lat[1]
  if (!is.finite(lat0)) {
    stop("Invalid representative latitude for cell ", df$cell_id[1], ".")
  }

  tmean <- 0.5 * (df$tmin + df$tmax)
  tmean_ts <- ts(tmean, start = start_vec, frequency = 12)

  pet <- as.numeric(
    SPEI::thornthwaite(tmean_ts, lat = lat0, na.rm = TRUE)
  )
  if (length(pet) != nrow(df) || any(!is.finite(pet))) {
    stop("Invalid Thornthwaite PET for cell ", df$cell_id[1], ".")
  }

  wb <- df$ppt - pet
  ppt_ts <- ts(df$ppt, start = start_vec, frequency = 12)
  wb_ts  <- ts(wb, start = start_vec, frequency = 12)
  pet_ts <- ts(pet, start = start_vec, frequency = 12)

  spi06 <- suppressWarnings(SPEI::spi(ppt_ts, 6, na.rm = TRUE)$fitted)
  spi12 <- suppressWarnings(SPEI::spi(ppt_ts, 12, na.rm = TRUE)$fitted)
  spei06 <- suppressWarnings(SPEI::spei(wb_ts, 6, na.rm = TRUE)$fitted)
  spei12 <- suppressWarnings(SPEI::spei(wb_ts, 12, na.rm = TRUE)$fitted)

  pd <- scPDSI::pdsi(
    P = ppt_ts,
    PE = pet_ts,
    start = as.integer(format(PRISM_START_DATE, "%Y"))
  )

  legacy_ok <- is.finite(df$pet_thorn_legacy)
  pet_diff <- if (any(legacy_ok)) {
    abs(pet[legacy_ok] - df$pet_thorn_legacy[legacy_ok])
  } else {
    numeric()
  }

  list(
    index = data.table(
      date = df$date,
      spi06 = clip_len(spi06, nrow(df)),
      spi12 = clip_len(spi12, nrow(df)),
      spei06_thorn = clip_len(spei06, nrow(df)),
      spei12_thorn = clip_len(spei12, nrow(df)),
      pdsi_thorn = clip_len(pd$X, nrow(df)),
      phdi_thorn = clip_len(pd$PHDI, nrow(df))
    ),
    pet_diag = data.table(
      cell_id = df$cell_id[1],
      lon = df$cell_lon[1],
      lat = df$cell_lat[1],
      n_legacy_pet_compared = length(pet_diff),
      median_abs_pet_diff = if (length(pet_diff)) median(pet_diff) else NA_real_,
      max_abs_pet_diff = if (length(pet_diff)) max(pet_diff) else NA_real_
    )
  )
}

index_names <- c(
  "spi06", "spi12",
  "spei06_thorn", "spei12_thorn",
  "pdsi_thorn", "phdi_thorn"
)

ids <- sort(unique(domains$cell_id))
chunks <- split(ids, ceiling(seq_along(ids) / PRISM_INDEX_CHUNK_SIZE))

worker_count <- if (.Platform$OS.type == "windows") {
  1L
} else {
  max(1L, min(PRISM_N_WORKERS, PRISM_INDEX_CHUNK_SIZE))
}

cat("\nGrid cells:", length(ids), "\n")
cat("Chunks:", length(chunks), "\n")
cat("Workers:", worker_count, "\n")

for (k in seq_along(chunks)) {
  chunk_file <- file.path(
    PRISM_CHUNK_DIR,
    sprintf("grid_indices_chunk_%04d_of_%04d.rds", k, length(chunks))
  )
  diag_file <- file.path(
    PRISM_CHUNK_DIR,
    sprintf("grid_indices_petdiag_%04d_of_%04d.rds", k, length(chunks))
  )

  if (file.exists(chunk_file) && file.exists(diag_file) && !PRISM_FORCE) {
    cat(sprintf("Chunk %d/%d already exists; skipping.\n", k, length(chunks)))
    next
  }

  these_ids <- chunks[[k]]
  chunk_dt <- x[J(these_ids), nomatch = 0L]
  parts <- split(chunk_dt, by = "cell_id", keep.by = TRUE)

  cat(sprintf(
    "Computing chunk %d/%d: %d cells ...\n",
    k, length(chunks), length(parts)
  ))

  res <- if (worker_count > 1L) {
    parallel::mclapply(
      parts, calc_one_cell,
      mc.cores = min(worker_count, length(parts)),
      mc.preschedule = TRUE
    )
  } else {
    lapply(parts, calc_one_cell)
  }

  idx <- rbindlist(lapply(res, `[[`, "index"))
  petdiag <- rbindlist(lapply(res, `[[`, "pet_diag"))

  sums <- idx[
    ,
    lapply(.SD, function(z) sum(z[is.finite(z)])),
    by = date,
    .SDcols = index_names
  ]
  setnames(sums, index_names, paste0(index_names, "_sum"))

  counts <- idx[
    ,
    lapply(.SD, function(z) sum(is.finite(z))),
    by = date,
    .SDcols = index_names
  ]
  setnames(counts, index_names, paste0(index_names, "_n"))

  chunk_agg <- merge(sums, counts, by = "date", sort = TRUE)

  saveRDS(chunk_agg, chunk_file)
  saveRDS(petdiag, diag_file)

  rm(chunk_dt, parts, res, idx, petdiag, sums, counts, chunk_agg)
  gc()
}

chunk_files <- file.path(
  PRISM_CHUNK_DIR,
  sprintf(
    "grid_indices_chunk_%04d_of_%04d.rds",
    seq_along(chunks), length(chunks)
  )
)
diag_files <- file.path(
  PRISM_CHUNK_DIR,
  sprintf(
    "grid_indices_petdiag_%04d_of_%04d.rds",
    seq_along(chunks), length(chunks)
  )
)

if (!all(file.exists(chunk_files)) || !all(file.exists(diag_files))) {
  stop("One or more PRISM index chunks are missing.")
}

all_agg <- rbindlist(lapply(chunk_files, readRDS), use.names = TRUE)
sum_count_cols <- setdiff(names(all_agg), "date")
monthly_totals <- all_agg[
  ,
  lapply(.SD, sum),
  by = date,
  .SDcols = sum_count_cols
]
setorder(monthly_totals, date)

monthly <- monthly_totals[, .(date)]
for (v in index_names) {
  s <- monthly_totals[[paste0(v, "_sum")]]
  n <- monthly_totals[[paste0(v, "_n")]]
  monthly[, (v) := fifelse(n > 0, s / n, NA_real_)]
  monthly[, (paste0("n_", v)) := n]
}

if (!identical(monthly$date, expected_dates)) {
  stop("Final monthly grid-index series has an incorrect date vector.")
}

saveRDS(monthly, PRISM_MONTHLY_GRID_INDEX_FILE)
fwrite(
  monthly,
  sub("\\.rds$", ".csv", PRISM_MONTHLY_GRID_INDEX_FILE)
)

petdiag <- rbindlist(lapply(diag_files, readRDS), use.names = TRUE)
fwrite(
  petdiag,
  file.path(PRISM_AUDIT_DIR, "03_pet_recalculation_vs_recovered_grid.csv")
)

pet_summary <- petdiag[
  ,
  .(
    n_cells = .N,
    n_cells_compared = sum(n_legacy_pet_compared > 0),
    median_cell_median_abs_diff = median(median_abs_pet_diff, na.rm = TRUE),
    max_abs_diff = max(max_abs_pet_diff, na.rm = TRUE)
  )
]
fwrite(
  pet_summary,
  file.path(PRISM_AUDIT_DIR, "03_pet_recalculation_summary.csv")
)

software <- data.table(
  component = c("R", "SPEI", "scPDSI", "data.table"),
  version = c(
    R.version.string,
    as.character(packageVersion("SPEI")),
    as.character(packageVersion("scPDSI")),
    as.character(packageVersion("data.table"))
  )
)
fwrite(software, file.path(PRISM_AUDIT_DIR, "03_index_software_versions.csv"))

cat("\nFull-UCRB spatial mean of grid-cell indices written to:\n  ",
    PRISM_MONTHLY_GRID_INDEX_FILE, "\n", sep = "")
cat("\nPET recalculation diagnostic:\n")
print(pet_summary)
