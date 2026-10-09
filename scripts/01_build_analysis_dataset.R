# DATA 01 ======================================================================
# BUILD CANONICAL WY1950-2026 ANALYSIS DATASET
#
# Reimplements the required portions of the legacy SPS/1-FcstData.r workflow
# using repository-local inputs and explicit QC.
#
# Important:
#   * Final analysis years are WY1950-2026.
#   * SWE reconstruction calibration remains 1986-2025 to match the manuscript.
#   * No silent mean imputation is performed.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")

flow_file  <- file.path(repo_root, SOURCE_FLOW_FILE)
prism_file <- file.path(repo_root, SOURCE_PRISM_FILE)
swe_file   <- file.path(repo_root, SOURCE_SWE_FILE)

required_files <- c(flow_file, prism_file, swe_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing source input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

out_dir <- file.path(analysis_input_dir)
der_dir <- file.path(derived_dir, "01_analysis_dataset")
aud_dir <- file.path(audit_dir, "01_analysis_dataset")
for (dd in c(out_dir, der_dir, aud_dir)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

nat_flows <- if (grepl("\\.csv$", flow_file, ignore.case = TRUE)) {
  fread(flow_file)
} else {
  as.data.table(readRDS(flow_file))
}
prism <- as.data.table(readRDS(prism_file))

# ---------------------------------------------------------------------------
# Input schema QC
# ---------------------------------------------------------------------------

flow_required <- c(
  "wyears", "Flow_spg",
  "target_source", "target_source_tier", "flow_status_manuscript"
)
prism_required <- c(
  "date",
  "ppt", "tmin", "tmax",
  "ppt_hw6500", "tmin_hw6500", "tmax_hw6500",
  "spi12", "spei12_thorn", "pdsi_thorn", "phdi_thorn"
)

flow_missing <- setdiff(flow_required, names(nat_flows))
prism_missing <- setdiff(prism_required, names(prism))
if (length(flow_missing)) {
  stop("Natural-flow input missing columns: ", paste(flow_missing, collapse = ", "))
}
if (length(prism_missing)) {
  stop("PRISM input missing columns: ", paste(prism_missing, collapse = ", "))
}

if (!inherits(prism$date, "Date")) {
  prism[, date := as.Date(date)]
}
if (anyNA(prism$date)) {
  stop("PRISM date column contains unparseable values.")
}

prism[, year := as.integer(format(date, "%Y"))]
prism[, mo := as.integer(format(date, "%m"))]
prism[, wyears := fifelse(mo >= 10L, year + 1L, year)]

# ---------------------------------------------------------------------------
# Monthly completeness QC for the canonical analysis period
# ---------------------------------------------------------------------------

spring_month_counts <- prism[
  wyears %in% ANALYSIS_YEARS & mo %in% 4:6,
  .N,
  by = wyears
]
fall_winter_month_counts <- prism[
  wyears %in% ANALYSIS_YEARS &
    mo %in% c(10L, 11L, 12L, 1L, 2L, 3L),
  .N,
  by = wyears
]
# September drought state is antecedent to the following water year:
# Sep(Y-1) -> WY(Y). Do not use the September occurring after Apr-Jul flow.
sept_month_counts <- prism[
  mo == 9L & (year + 1L) %in% ANALYSIS_YEARS,
  .N,
  by = .(wyears = year + 1L)
]

check_month_counts <- function(x, expected_n, label) {
  missing_years <- setdiff(ANALYSIS_YEARS, x$wyears)
  bad_years <- x[N != expected_n, wyears]

  if (length(missing_years) || length(bad_years)) {
    stop(
      label, " monthly completeness failed. Missing years: ",
      paste(missing_years, collapse = ", "),
      "; years with unexpected month count: ",
      paste(bad_years, collapse = ", ")
    )
  }
}

check_month_counts(spring_month_counts, 3L, "April-June PRISM")
check_month_counts(fall_winter_month_counts, 6L, "October-March PRISM")
check_month_counts(sept_month_counts, 1L, "September drought indices")

flow_analysis <- nat_flows[wyears %in% ANALYSIS_YEARS]
if (!identical(flow_analysis$wyears, ANALYSIS_YEARS)) {
  stop("Frozen IFF April-July target does not contain exact WY1950-2026 coverage.")
}
if (any(!is.finite(flow_analysis$Flow_spg))) {
  stop("Frozen IFF April-July target contains non-finite analysis values.")
}
expected_flow_status <- fifelse(
  flow_analysis$wyears <= 2019L, "finalized", "provisional"
)
if (!identical(flow_analysis$flow_status_manuscript, expected_flow_status)) {
  stop("Frozen IFF flow-status convention does not match finalized/provisional rule.")
}

# ---------------------------------------------------------------------------
# April-July naturalized flow
# ---------------------------------------------------------------------------

spring_flows <- nat_flows[
  wyears >= 1920L,
  .(
    wyears,
    Flow_spg,
    target_source,
    target_source_tier,
    flow_status_manuscript
  )
]

# ---------------------------------------------------------------------------
# September drought indices
# ---------------------------------------------------------------------------

drought_sept <- prism[
  mo == 9L,
  .(
    wyears = year + 1L,
    SPI12_sept = spi12,
    SPEI12_sept = spei12_thorn,
    PDSI_sept = pdsi_thorn,
    PHDI_sept = phdi_thorn
  )
][wyears >= 1920L]

if (drought_sept[, anyDuplicated(wyears)] != 0L) {
  stop("September drought-index table has duplicate water years.")
}

# ---------------------------------------------------------------------------
# April-June climate
# ---------------------------------------------------------------------------

climate_spg <- prism[
  mo %in% 4:6,
  .(
    PCPN_spg = sum(ppt, na.rm = TRUE),
    Tmin_spg = mean(tmin, na.rm = TRUE),
    Tmax_spg = mean(tmax, na.rm = TRUE)
  ),
  by = wyears
][wyears >= 1920L]

# ---------------------------------------------------------------------------
# October-March headwater climate (>=6500 ft)
# ---------------------------------------------------------------------------
# These variables support the April 1 SWE reconstruction and the M4-M5
# cold-season substitution experiment. Warm-season climate and drought
# indices use the full-UCRB domain.

climate_fall_wint <- prism[
  mo %in% c(10L, 11L, 12L, 1L, 2L, 3L),
  .(
    PCPN_fall_wint = sum(ppt_hw6500, na.rm = TRUE),
    Tmin_fall_wint = mean(tmin_hw6500, na.rm = TRUE),
    Tmax_fall_wint = mean(tmax_hw6500, na.rm = TRUE)
  ),
  by = wyears
][wyears >= 1920L]

# ---------------------------------------------------------------------------
# Water-year climate
# ---------------------------------------------------------------------------

wy_counts <- prism[, .N, by = wyears]
complete_wys <- wy_counts[N == 12L, wyears]

climate_wy <- prism[
  wyears %in% complete_wys,
  .(
    PCPN_wy = sum(ppt),
    Tmin_wy = mean(tmin),
    Tmax_wy = mean(tmax)
  ),
  by = wyears
][wyears >= 1920L]

# WY2026 ends in Sep-2026, beyond the available Jun-2026 climate archive.
# Annual WY climate is diagnostic only and is therefore intentionally NA for
# WY2026 rather than being calculated from a partial water year.

# ---------------------------------------------------------------------------
# Observed April 1 SWE
# ---------------------------------------------------------------------------

swe_raw <- as.data.table(read_excel(swe_file, col_names = TRUE))

swe_meta_required <- c("month", "day")
swe_meta_missing <- setdiff(swe_meta_required, names(swe_raw))
if (length(swe_meta_missing)) {
  stop("SWE workbook missing metadata columns: ",
       paste(swe_meta_missing, collapse = ", "))
}

apr1 <- swe_raw[month == 4 & day == 1]
if (nrow(apr1) != 1L) {
  stop("Expected exactly one April 1 row in the SWE workbook; found ", nrow(apr1), ".")
}

meta_cols <- intersect(c("date", "day", "month"), names(apr1))
year_cols <- setdiff(names(apr1), meta_cols)
year_vals <- suppressWarnings(as.integer(year_cols))
keep <- !is.na(year_vals)

if (!any(keep)) {
  stop("No water-year columns could be parsed from the SWE workbook.")
}

selected_year_cols <- year_cols[keep]
swe_obs <- data.table(
  wyears = year_vals[keep],
  SWE_Ap1st_obs = as.numeric(
    unlist(apr1[, ..selected_year_cols], use.names = FALSE)
  ) * 25.4
)
setorder(swe_obs, wyears)

swe_obs <- swe_obs[
  wyears >= SWE_CALIBRATION_START &
    wyears <= SWE_CALIBRATION_END
]

if (!identical(
  swe_obs$wyears,
  SWE_CALIBRATION_START:SWE_CALIBRATION_END
)) {
  missing_swe_years <- setdiff(
    SWE_CALIBRATION_START:SWE_CALIBRATION_END,
    swe_obs$wyears
  )
  stop(
    "Observed SWE calibration years are incomplete. Missing: ",
    paste(missing_swe_years, collapse = ", ")
  )
}

# ---------------------------------------------------------------------------
# SWE reconstruction: manuscript/legacy specification
# SWE ~ Oct-Mar precipitation + Oct-Mar Tmin + Oct-Mar Tmax
# ---------------------------------------------------------------------------

recon_df <- merge(
  swe_obs,
  climate_fall_wint,
  by = "wyears",
  all.x = TRUE,
  sort = TRUE
)

swe_fit_cols <- c(
  "SWE_Ap1st_obs",
  "PCPN_fall_wint", "Tmin_fall_wint", "Tmax_fall_wint"
)
if (any(!is.finite(as.matrix(recon_df[, ..swe_fit_cols])))) {
  stop("Non-finite values in SWE reconstruction calibration data.")
}

swe_fit <- lm(
  SWE_Ap1st_obs ~ PCPN_fall_wint + Tmin_fall_wint + Tmax_fall_wint,
  data = recon_df
)

swe_pred_all <- predict(
  swe_fit,
  newdata = climate_fall_wint,
  interval = "prediction",
  level = 0.95
)

swe_recon <- data.table(
  wyears = climate_fall_wint$wyears,
  SWE_Ap1st = as.numeric(swe_pred_all[, "fit"]),
  SWE_Ap1st_lwr95 = as.numeric(swe_pred_all[, "lwr"]),
  SWE_Ap1st_upr95 = as.numeric(swe_pred_all[, "upr"])
)

# LOOCV diagnostics for the SWE reconstruction.
swe_cv <- rbindlist(lapply(seq_len(nrow(recon_df)), function(i) {
  fit_i <- lm(
    SWE_Ap1st_obs ~ PCPN_fall_wint + Tmin_fall_wint + Tmax_fall_wint,
    data = recon_df[-i]
  )
  data.table(
    wyears = recon_df$wyears[i],
    obs = recon_df$SWE_Ap1st_obs[i],
    pred = as.numeric(predict(fit_i, newdata = recon_df[i]))
  )
}))

swe_cv_metrics <- data.table(
  n = nrow(swe_cv),
  RMSE_mm = sqrt(mean((swe_cv$pred - swe_cv$obs)^2)),
  MAE_mm = mean(abs(swe_cv$pred - swe_cv$obs)),
  Bias_mm = mean(swe_cv$pred - swe_cv$obs),
  R = cor(swe_cv$pred, swe_cv$obs)
)

# ---------------------------------------------------------------------------
# Merge analysis table
# ---------------------------------------------------------------------------

forecast_dat <- Reduce(
  function(x, y) merge(x, y, by = "wyears", all.x = TRUE, sort = FALSE),
  list(
    spring_flows,
    climate_spg,
    climate_fall_wint,
    climate_wy,
    swe_recon[, .(wyears, SWE_Ap1st)],
    drought_sept
  )
)

forecast_dat <- forecast_dat[wyears %in% ANALYSIS_YEARS]
setorder(forecast_dat, wyears)

# ---------------------------------------------------------------------------
# Hard QC: no silent imputation
# ---------------------------------------------------------------------------

required_model_vars <- c(
  "Flow_spg", "SWE_Ap1st", "PDSI_sept", "SPI12_sept",
  "PCPN_spg", "Tmin_spg", "Tmax_spg", "PCPN_fall_wint"
)

qc <- data.table(
  check = c(
    "analysis_rows",
    "analysis_years_exact",
    "duplicate_years",
    "required_model_variables_present",
    "nonfinite_required_model_values",
    "SWE_calibration_rows"
  ),
  expected = c(
    N_ANALYSIS_YEARS, 1L, 0L, 0L, 0L,
    SWE_CALIBRATION_END - SWE_CALIBRATION_START + 1L
  ),
  actual = c(
    nrow(forecast_dat),
    as.integer(identical(forecast_dat$wyears, ANALYSIS_YEARS)),
    forecast_dat[, anyDuplicated(wyears)],
    length(setdiff(required_model_vars, names(forecast_dat))),
    sum(!is.finite(as.matrix(forecast_dat[, ..required_model_vars]))),
    nrow(recon_df)
  )
)
qc[, pass := expected == actual]

if (any(!qc$pass)) {
  print(qc)
  stop("Analysis dataset failed hard QC.")
}

flow_provenance_summary <- forecast_dat[
  ,
  .(
    first_wy = min(wyears),
    last_wy = max(wyears),
    n_years = .N
  ),
  by = .(target_source, target_source_tier, flow_status_manuscript)
][order(first_wy)]
fwrite(
  flow_provenance_summary,
  file.path(aud_dir, "01_flow_provenance_summary.csv")
)

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------

analysis_rds <- file.path(repo_root, ANALYSIS_INPUT_FILE)
analysis_csv <- sub("\\.rds$", ".csv", analysis_rds)

saveRDS(forecast_dat, analysis_rds)
fwrite(forecast_dat, analysis_csv)

saveRDS(swe_fit, file.path(der_dir, "01_SWE_reconstruction_model.rds"))
fwrite(recon_df, file.path(der_dir, "01_SWE_calibration_data.csv"))
fwrite(swe_cv, file.path(der_dir, "01_SWE_LOOCV_predictions.csv"))
fwrite(swe_cv_metrics, file.path(der_dir, "01_SWE_LOOCV_metrics.csv"))
fwrite(swe_recon, file.path(der_dir, "01_SWE_reconstruction_full.csv"))
fwrite(qc, file.path(aud_dir, "01_analysis_dataset_hard_QC.csv"))

settings <- data.table(
  setting = c(
    "analysis_period",
    "SWE_calibration_period",
    "SWE_formula",
    "missing_value_rule",
    "warm_season_spatial_domain",
    "drought_index_method",
    "antecedent_September_alignment",
    "cold_season_spatial_domain",
    "flow_source",
    "PRISM_source",
    "SWE_source"
  ),
  value = c(
    paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
    paste0("WY", SWE_CALIBRATION_START, "-", SWE_CALIBRATION_END),
    "SWE_Ap1st_obs ~ PCPN_fall_wint + Tmin_fall_wint + Tmax_fall_wint",
    "No imputation; hard failure for non-finite M0-M5 variables",
    "Full UCRB PRISM grid-cell spatial mean",
    "Compute SPI/SPEI/PDSI/PHDI per grid cell, then spatially average",
    "September of prior calendar year mapped to following water year (e.g., Sep 2025 -> WY2026)",
    "UCRB PRISM cells at or above 6500 ft for Oct-Mar PCPN/Tmin/Tmax",
    basename(flow_file),
    basename(prism_file),
    basename(swe_file)
  )
)
fwrite(settings, file.path(aud_dir, "01_analysis_dataset_settings.csv"))
writeLines(
  capture.output(sessionInfo()),
  file.path(aud_dir, "01_analysis_dataset_sessionInfo.txt")
)

cat("\nCanonical analysis dataset built successfully.\n")
cat("Rows: ", nrow(forecast_dat), "\n", sep = "")
cat("Years: ", min(forecast_dat$wyears), "-", max(forecast_dat$wyears), "\n", sep = "")
cat("\nSWE reconstruction LOOCV metrics:\n")
print(swe_cv_metrics)
