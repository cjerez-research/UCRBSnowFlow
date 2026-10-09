# =============================================================================
# PRISM GRID HELPERS
# =============================================================================

canonicalize_prism_coords <- function(dt, digits = PRISM_COORD_DIGITS) {
  if (!all(c("lon", "lat") %in% names(dt))) {
    stop("PRISM table must contain lon and lat columns.")
  }

  dt[, `:=`(
    lon_key = round(lon, digits),
    lat_key = round(lat, digits)
  )]

  dt
}

assert_canonical_grid <- function(dt, expected_n = PRISM_EXPECTED_FULL_GRID_CELLS) {
  keys <- unique(dt[, .(lon_key, lat_key)])

  if (nrow(keys) != expected_n) {
    stop(
      "Canonical PRISM coordinate keys contain ", nrow(keys),
      " cells; expected ", expected_n, "."
    )
  }

  invisible(keys)
}
