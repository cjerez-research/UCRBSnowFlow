# =============================================================================
# PRISM GRID HELPERS
# =============================================================================

canonicalize_prism_coords <- function(dt, digits = PRISM_COORD_DIGITS) {
  if (!all(c("lon", "lat") %in% names(dt))) {
    stop("PRISM table must contain lon and lat columns.")
  }

  # Use a formatted CHARACTER key, rather than rounded numeric columns.
  # The recovered archive has two binary floating-point encodings of the same
  # physical grid (~1e-10 degree differences). Character formatting makes the
  # canonical identity deterministic in memory and after CSV round-trips.
  fmt <- paste0("%.", as.integer(digits), "f")
  dt[, cell_key := paste0(
    sprintf(fmt, lon), "|",
    sprintf(fmt, lat)
  )]

  dt
}

assert_canonical_grid <- function(
  dt,
  expected_n = PRISM_EXPECTED_FULL_GRID_CELLS
) {
  if (!"cell_key" %in% names(dt)) {
    stop("PRISM table has no cell_key; run canonicalize_prism_coords() first.")
  }

  n_keys <- data.table::uniqueN(dt$cell_key)

  if (n_keys != expected_n) {
    stop(
      "Canonical PRISM cell keys contain ", n_keys,
      " cells; expected ", expected_n, "."
    )
  }

  invisible(unique(dt$cell_key))
}
