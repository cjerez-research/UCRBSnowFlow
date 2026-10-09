# PRISM 04 =====================================================================
# AGGREGATE MONTHLY CLIMATE OVER FULL UCRB AND >6500-FT HEADWATERS
#
# Warm-season manuscript climate predictors use the full UCRB spatial mean.
# Cold-season predictors used to reconstruct April 1 SWE use the >6500-ft
# headwater domain, preserving the intended spatial consistency with SWE.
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

if (any(!is.finite(x$ppt)) ||
    any(!is.finite(x$tmin)) ||
    any(!is.finite(x$tmax))) {
  stop("Core PRISM grid contains non-finite climate values.")
}

domains <- fread(
  PRISM_SPATIAL_DOMAIN_FILE,
  colClasses = c(cell_key = "character")
)
if (!all(c("cell_key", "headwater6500") %in% names(domains))) {
  stop("Spatial-domain table is malformed.")
}

x <- canonicalize_prism_coords(x)
assert_canonical_grid(x)

x[domains, on = "cell_key", headwater6500 := i.headwater6500]
if (anyNA(x$headwater6500)) {
  stop("Some PRISM grid rows could not be assigned a canonical spatial domain.")
}

full <- x[
  ,
  .(
    ppt = mean(ppt),
    tmin = mean(tmin),
    tmax = mean(tmax),
    n_cells_full = .N
  ),
  by = date
]

head <- x[
  headwater6500 == TRUE,
  .(
    ppt_hw6500 = mean(ppt),
    tmin_hw6500 = mean(tmin),
    tmax_hw6500 = mean(tmax),
    n_cells_hw6500 = .N
  ),
  by = date
]

monthly <- merge(full, head, by = "date", all = TRUE, sort = TRUE)

if (!identical(monthly$date, PRISM_EXPECTED_DATES)) {
  stop("Monthly climate aggregation has an incorrect date vector.")
}
if (uniqueN(monthly$n_cells_full) != 1L ||
    uniqueN(monthly$n_cells_hw6500) != 1L) {
  stop("Spatial cell count changes through time.")
}

saveRDS(monthly, PRISM_MONTHLY_CLIMATE_FILE)
fwrite(
  monthly,
  sub("\\.rds$", ".csv", PRISM_MONTHLY_CLIMATE_FILE)
)

qc <- data.table(
  domain = c("full_UCRB", "headwaters_ge_6500ft"),
  n_cells = c(monthly$n_cells_full[1], monthly$n_cells_hw6500[1]),
  first_date = min(monthly$date),
  last_date = max(monthly$date),
  n_months = nrow(monthly)
)
fwrite(qc, file.path(PRISM_AUDIT_DIR, "04_monthly_climate_domain_QC.csv"))

cat("\nMonthly climate product written to:\n  ",
    PRISM_MONTHLY_CLIMATE_FILE, "\n", sep = "")
print(qc)
