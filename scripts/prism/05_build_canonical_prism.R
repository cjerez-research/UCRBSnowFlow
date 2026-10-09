# PRISM 05 =====================================================================
# BUILD COMPACT CANONICAL MONTHLY PRISM PRODUCT
#
# Combines:
#   - full-UCRB monthly climate;
#   - spatial means of drought indices calculated independently by grid cell;
#   - >6500-ft monthly cold-season climate for SWE reconstruction.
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

canonical <- merge(clim, idx, by = "date", all = TRUE, sort = TRUE)

if (!identical(canonical$date, PRISM_EXPECTED_DATES)) {
  stop("Canonical PRISM product has an incorrect date vector.")
}
if (canonical[, anyDuplicated(date)] != 0L) {
  stop("Canonical PRISM product contains duplicate dates.")
}

required <- c(
  "ppt", "tmin", "tmax",
  "ppt_hw6500", "tmin_hw6500", "tmax_hw6500",
  "spi12", "spei12_thorn", "pdsi_thorn", "phdi_thorn"
)
missing <- setdiff(required, names(canonical))
if (length(missing)) stop("Canonical PRISM missing: ", paste(missing, collapse = ", "))

# Index spin-up can legitimately produce NA values at the beginning of the
# 1920 record. The manuscript period begins in 1950, where all required
# September indices must be finite.
canonical[, year := as.integer(format(date, "%Y"))]
canonical[, month := as.integer(format(date, "%m"))]

analysis_index_qc <- canonical[
  year %in% ANALYSIS_YEARS & month == 9L,
  .(
    n = .N,
    nonfinite_spi12 = sum(!is.finite(spi12)),
    nonfinite_spei12 = sum(!is.finite(spei12_thorn)),
    nonfinite_pdsi = sum(!is.finite(pdsi_thorn)),
    nonfinite_phdi = sum(!is.finite(phdi_thorn))
  )
]

if (analysis_index_qc[
  ,
  nonfinite_spi12 + nonfinite_spei12 + nonfinite_pdsi + nonfinite_phdi
] != 0L) {
  print(analysis_index_qc)
  stop("Non-finite September drought indices within WY1950-2024.")
}

canonical[, c("year", "month") := NULL]

saveRDS(canonical, PRISM_CANONICAL_FILE)
fwrite(canonical, sub("\\.rds$", ".csv", PRISM_CANONICAL_FILE))
fwrite(
  analysis_index_qc,
  file.path(PRISM_AUDIT_DIR, "05_canonical_analysis_period_index_QC.csv")
)

cat("\nCanonical monthly PRISM product written to:\n  ",
    PRISM_CANONICAL_FILE, "\n", sep = "")
print(analysis_index_qc)
