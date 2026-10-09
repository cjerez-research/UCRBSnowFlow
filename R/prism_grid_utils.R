# =============================================================================
# PRISM GRID HELPERS
# =============================================================================
#
# The recovered PRISM archive contains two floating-point encodings of the same
# physical 4-km grid. Exact/rounded coordinate joins are therefore avoided.
# Instead, every month is sorted by latitude/longitude and assigned the same
# deterministic 1..N cell rank. The ranked geometry is then checked against the
# reference month using a strict coordinate tolerance.
# =============================================================================

assign_prism_cell_ids <- function(
  dt,
  expected_n = PRISM_EXPECTED_FULL_GRID_CELLS,
  expected_dates = PRISM_EXPECTED_DATES,
  reference_date = PRISM_REFERENCE_GRID_DATE,
  tolerance_deg = PRISM_GRID_TOLERANCE_DEG
) {
  required <- c("lon", "lat", "date")
  missing <- setdiff(required, names(dt))
  if (length(missing)) {
    stop("PRISM table missing: ", paste(missing, collapse = ", "))
  }

  if (!inherits(dt$date, "Date")) {
    dt[, date := as.Date(date)]
  }
  if (anyNA(dt$date)) stop("PRISM table contains unparseable dates.")

  counts <- dt[, .N, by = date][order(date)]
  if (!identical(counts$date, expected_dates)) {
    stop("PRISM monthly date vector is incomplete or unexpected.")
  }
  if (any(counts$N != expected_n)) {
    bad <- counts[N != expected_n]
    stop(
      "PRISM monthly row count differs from ", expected_n,
      " for ", nrow(bad), " month(s)."
    )
  }

  # Tiny coordinate perturbations (~1e-10 degrees) are many orders of
  # magnitude smaller than the PRISM grid spacing, so they cannot alter the
  # spatial ordering.
  data.table::setorder(dt, date, lat, lon)
  dt[, cell_id := seq_len(.N), by = date]

  ref <- dt[
    date == reference_date,
    .(cell_id, ref_lon = lon, ref_lat = lat)
  ]
  data.table::setorder(ref, cell_id)

  if (nrow(ref) != expected_n ||
      !identical(ref$cell_id, seq_len(expected_n))) {
    stop("Reference PRISM month cannot define a complete ranked grid.")
  }

  ref_lon <- ref$ref_lon
  ref_lat <- ref$ref_lat

  geometry_qc <- dt[
    ,
    .(
      n_rows = .N,
      max_abs_dlon = max(abs(lon - ref_lon[cell_id])),
      max_abs_dlat = max(abs(lat - ref_lat[cell_id]))
    ),
    by = date
  ][order(date)]

  geometry_qc[
    ,
    pass := n_rows == expected_n &
      max_abs_dlon <= tolerance_deg &
      max_abs_dlat <= tolerance_deg
  ]

  if (any(!geometry_qc$pass)) {
    bad <- geometry_qc[!pass]
    print(bad)
    stop(
      "One or more monthly PRISM grids are not geometrically equivalent to ",
      as.character(reference_date), " within tolerance ", tolerance_deg, " degrees."
    )
  }

  attr(dt, "prism_reference_grid") <- ref
  attr(dt, "prism_geometry_qc") <- geometry_qc
  invisible(dt)
}

get_prism_reference_grid <- function(dt) {
  ref <- attr(dt, "prism_reference_grid")
  if (is.null(ref)) {
    stop("No PRISM reference grid attached; run assign_prism_cell_ids() first.")
  }
  ref
}

get_prism_geometry_qc <- function(dt) {
  qc <- attr(dt, "prism_geometry_qc")
  if (is.null(qc)) {
    stop("No PRISM geometry QC attached; run assign_prism_cell_ids() first.")
  }
  qc
}
