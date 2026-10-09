# PRISM 06 =====================================================================
# COMPARE CANONICAL PRISM PRODUCT WITH LEGACY SPS MONTHLY PRODUCT
#
# Differences are expected because the canonical workflow intentionally fixes
# three legacy inconsistencies:
#   1. missing April 2011;
#   2. drought indices are calculated per grid cell and then spatially averaged;
#   3. warm-season climate/indices use the full UCRB, whereas the legacy file
#      was generated from the >6500-ft grid.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

canonical_file <- PRISM_CANONICAL_FILE
legacy_file <- file.path(repo_root, LEGACY_PRISM_REFERENCE_FILE)

if (!file.exists(canonical_file)) stop("Canonical PRISM product not found.")
if (!file.exists(legacy_file)) {
  stop(
    "Legacy PRISM reference not found:\n  ", legacy_file,
    "\nCopy the old basin-level RDS to data/legacy_reference first."
  )
}

new <- as.data.table(readRDS(canonical_file))
old <- as.data.table(readRDS(legacy_file))

if (!inherits(new$date, "Date")) new[, date := as.Date(date)]
if (!inherits(old$date, "Date")) old[, date := as.Date(date)]

common_vars <- intersect(
  c(
    "ppt", "tmin", "tmax",
    "spi12", "spei12_thorn", "pdsi_thorn", "phdi_thorn"
  ),
  intersect(names(new), names(old))
)

z <- merge(
  new[, c("date", common_vars), with = FALSE],
  old[, c("date", common_vars), with = FALSE],
  by = "date",
  suffixes = c("_new", "_legacy"),
  all = TRUE
)

summary <- rbindlist(lapply(common_vars, function(v) {
  a <- z[[paste0(v, "_new")]]
  b <- z[[paste0(v, "_legacy")]]
  ok <- is.finite(a) & is.finite(b)

  data.table(
    variable = v,
    n_overlap = sum(ok),
    correlation = if (sum(ok) > 2L) cor(a[ok], b[ok]) else NA_real_,
    mean_signed_difference = if (any(ok)) mean(a[ok] - b[ok]) else NA_real_,
    mean_absolute_difference = if (any(ok)) mean(abs(a[ok] - b[ok])) else NA_real_,
    max_absolute_difference = if (any(ok)) max(abs(a[ok] - b[ok])) else NA_real_
  )
}))

april2011 <- z[date == as.Date("2011-04-01")]
sept2011  <- z[date == as.Date("2011-09-01")]

fwrite(summary, file.path(PRISM_AUDIT_DIR, "06_canonical_vs_legacy_summary.csv"))
fwrite(april2011, file.path(PRISM_AUDIT_DIR, "06_April2011_canonical_vs_legacy.csv"))
fwrite(sept2011, file.path(PRISM_AUDIT_DIR, "06_September2011_canonical_vs_legacy.csv"))

cat("\nCanonical vs legacy PRISM comparison:\n")
print(summary)
cat("\nApril 2011:\n")
print(april2011)
cat("\nSeptember 2011:\n")
print(sept2011)
