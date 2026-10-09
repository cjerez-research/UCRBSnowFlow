# PRISM 05 =====================================================================
# BUILD COMPACT CANONICAL MONTHLY PRISM PRODUCT
#
# Combines:
#   - full-UCRB and >=6500-ft climate through Jun-2026;
#   - grid-cell drought indices from the recovered archive through Oct-2025.
#
# WY2026 requires only Sep-2025 antecedent drought, so no drought index after
# Sep-2025 is required for the analysis.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

required_files <- c(
  PRISM_MONTHLY_CLIMATE_FILE,
  PRISM_MONTHLY_GRID_INDEX_FILE
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

clim <- as.data.table(readRDS(PRISM_MONTHLY_CLIMATE_FILE))
idx  <- as.data.table(readRDS(PRISM_MONTHLY_GRID_INDEX_FILE))

if (!inherits(clim$date, "Date")) clim[, date := as.Date(date)]
if (!inherits(idx$date, "Date")) idx[, date := as.Date(date)]

if (!identical(clim$date, PRISM_EXPECTED_DATES)) {
  stop("Final monthly climate product has an incorrect date vector.")
}
if (!identical(idx$date, PRISM_INDEX_EXPECTED_DATES)) {
  stop("Grid-cell drought-index product has an incorrect date vector.")
}

canonical <- merge(clim, idx, by = "date", all.x = TRUE, sort = TRUE)

if (!identical(canonical$date, PRISM_EXPECTED_DATES)) {
  stop("Canonical PRISM product has an incorrect date vector.")
}
if (canonical[, anyDuplicated(date)] != 0L) {
  stop("Canonical PRISM product contains duplicate dates.")
}

required_climate <- c(
  "ppt", "tmin", "tmax",
  "ppt_hw6500", "tmin_hw6500", "tmax_hw6500"
)
required_indices <- c(
  "spi12", "spei12_thorn", "pdsi_thorn", "phdi_thorn"
)
missing <- setdiff(
  c(required_climate, required_indices),
  names(canonical)
)
if (length(missing)) {
  stop("Canonical PRISM missing: ", paste(missing, collapse = ", "))
}

if (sum(!is.finite(as.matrix(canonical[, ..required_climate]))) != 0L) {
  stop("Canonical PRISM contains non-finite required climate values.")
}

canonical[, year := as.integer(format(date, "%Y"))]
canonical[, month := as.integer(format(date, "%m"))]
canonical[, drought_target_wy := year + 1L]

# Antecedent September is Sep(t-1) -> WY(t). For WY1950-2026 this requires
# Sep-1949 through Sep-2025, all of which are covered by the recovered index run.
analysis_index_qc <- canonical[
  month == 9L & drought_target_wy %in% ANALYSIS_YEARS,
  .(
    n = .N,
    first_target_wy = min(drought_target_wy),
    last_target_wy = max(drought_target_wy),
    nonfinite_spi12 = sum(!is.finite(spi12)),
    nonfinite_spei12 = sum(!is.finite(spei12_thorn)),
    nonfinite_pdsi = sum(!is.finite(pdsi_thorn)),
    nonfinite_phdi = sum(!is.finite(phdi_thorn))
  )
]

expected_index_years <- length(ANALYSIS_YEARS)
if (analysis_index_qc$n != expected_index_years ||
    analysis_index_qc$first_target_wy != ANALYSIS_START ||
    analysis_index_qc$last_target_wy != ANALYSIS_END ||
    analysis_index_qc[
      ,
      nonfinite_spi12 + nonfinite_spei12 + nonfinite_pdsi + nonfinite_phdi
    ] != 0L) {
  print(analysis_index_qc)
  stop("Antecedent September drought-index QC failed for WY1950-2026.")
}

# NA drought indices after Oct-2025 are intentional: they are not needed for
# WY2026 and are not silently imputed.
canonical[, c("year", "month", "drought_target_wy") := NULL]

saveRDS(canonical, PRISM_CANONICAL_FILE)
fwrite(canonical, sub("\\.rds$", ".csv", PRISM_CANONICAL_FILE))
fwrite(
  analysis_index_qc,
  file.path(PRISM_AUDIT_DIR, "05_canonical_analysis_period_index_QC.csv")
)

cat("\nCanonical monthly PRISM product written to:\n  ",
    PRISM_CANONICAL_FILE, "\n", sep = "")
print(analysis_index_qc)
