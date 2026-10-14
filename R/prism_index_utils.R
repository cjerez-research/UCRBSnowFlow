# =============================================================================
# PRISM DROUGHT-INDEX HELPERS
# =============================================================================
#
# Shared by the smoke test and the full grid-cell calculation so both execute
# the identical scientific implementation.
# =============================================================================

PRISM_INDEX_NAMES = c("spi06", "spi12", "spei06_thorn", "spei12_thorn",
  "pdsi_thorn", "phdi_thorn")

clip_prism_index_length = function(z, n) {
  z                       = as.numeric(z)
  if (length(z) >= n) head(z, n) else c(rep(NA_real_, n - length(z)), z)
}

quiet_prism_call = function(fun, ...) {
  ans              = NULL
  invisible(utils::capture.output(ans = suppressMessages(suppressWarnings(fun(...))),
    type = "output"))
  ans
}

calc_prism_cell_indices = function(df, expected_dates = PRISM_INDEX_EXPECTED_DATES,
  start_date              = PRISM_START_DATE) {
  data.table::setorder(df, date)

  if (!identical(df$date, expected_dates)) {
    stop("Cell ", df$cell_id[1], " does not contain the complete monthly date vector.")
  }

  for (v in c("ppt", "tmin", "tmax")) {
    if (any(!is.finite(df[[v]]))) {
      stop("Non-finite ", v, " in cell ", df$cell_id[1], ".")
    }
  }

  lat0 = df$cell_lat[1]
  if (!is.finite(lat0)) {
    stop("Invalid representative latitude for cell ", df$cell_id[1], ".")
  }

  start_vec = c(as.integer(format(start_date, "%Y")), as.integer(format(start_date, "%m")))
  tmean     = 0.5 * (df$tmin + df$tmax)
  tmean_ts  = stats::ts(tmean, start = start_vec, frequency = 12)
  pet       = as.numeric(SPEI::thornthwaite(tmean_ts, lat = lat0, na.rm = TRUE))
  if (length(pet) != nrow(df) || any(!is.finite(pet))) {
    stop("Invalid Thornthwaite PET for cell ", df$cell_id[1], ".")
  }

  wb        = df$ppt - pet
  ppt_ts    = stats::ts(df$ppt, start = start_vec, frequency = 12)
  wb_ts     = stats::ts(wb, start = start_vec, frequency = 12)
  pet_ts    = stats::ts(pet, start = start_vec, frequency = 12)
  spi06     = quiet_prism_call(SPEI::spi, ppt_ts, 6, na.rm = TRUE)$fitted
  spi12     = quiet_prism_call(SPEI::spi, ppt_ts, 12, na.rm = TRUE)$fitted
  spei06    = quiet_prism_call(SPEI::spei, wb_ts, 6, na.rm = TRUE)$fitted
  spei12    = quiet_prism_call(SPEI::spei, wb_ts, 12, na.rm = TRUE)$fitted
  pd        = quiet_prism_call(scPDSI::pdsi, P = ppt_ts, PE = pet_ts,
    start     = as.integer(format(start_date, "%Y")))
  legacy_ok = is.finite(df$pet_thorn_legacy)
  pet_diff  = if (any(legacy_ok)) {
    abs(pet[legacy_ok] - df$pet_thorn_legacy[legacy_ok])
  } else {
    numeric()
  }

  list(index = data.table::data.table(date = df$date,
      spi06               = clip_prism_index_length(spi06, nrow(df)),
      spi12               = clip_prism_index_length(spi12, nrow(df)),
      spei06_thorn        = clip_prism_index_length(spei06, nrow(df)),
      spei12_thorn        = clip_prism_index_length(spei12, nrow(df)),
      pdsi_thorn          = clip_prism_index_length(pd$X, nrow(df)),
      phdi_thorn          = clip_prism_index_length(pd$PHDI, nrow(df))),
    pet_diag            = data.table::data.table(cell_id = df$cell_id[1], lon = df$cell_lon[1],
      lat                 = df$cell_lat[1], n_legacy_pet_compared = length(pet_diff),
      median_abs_pet_diff = if (length(pet_diff)) median(pet_diff) else NA_real_,
      max_abs_pet_diff    = if (length(pet_diff)) max(pet_diff) else NA_real_))
}
