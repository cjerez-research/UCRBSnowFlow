# DATA 02 ======================================================================
# VALIDATE REBUILT ANALYSIS DATA AGAINST FROZEN LEGACY SPS DATASET
#
# This script does not alter either dataset. It quantifies any migration
# differences before the rebuilt repository dataset becomes canonical.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

new_file <- analysis_input_file
legacy_file <- file.path(repo_root, LEGACY_REFERENCE_FILE)

required <- c(new_file, legacy_file)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop("Missing validation input(s):\n  ", paste(missing, collapse = "\n  "))
}

new <- as.data.table(readRDS(new_file))
legacy <- as.data.table(readRDS(legacy_file))

legacy_years <- sort(unique(as.integer(legacy[[YEAR_COL]])))
new_years <- sort(unique(as.integer(new[[YEAR_COL]])))
overlap_years <- intersect(new_years, legacy_years)

if (!length(overlap_years)) {
  stop("New and legacy datasets have no overlapping water years.")
}

new_overlap <- new[get(YEAR_COL) %in% overlap_years]
legacy_overlap <- legacy[get(YEAR_COL) %in% overlap_years]
setorderv(new_overlap, YEAR_COL)
setorderv(legacy_overlap, YEAR_COL)

new_overlap_years <- as.integer(new_overlap[[YEAR_COL]])
legacy_overlap_years <- as.integer(legacy_overlap[[YEAR_COL]])

if (anyDuplicated(new_overlap_years) != 0L) {
  stop("New dataset contains duplicate water years in the overlap period.")
}
if (anyDuplicated(legacy_overlap_years) != 0L) {
  stop("Legacy dataset contains duplicate water years in the overlap period.")
}
if (!identical(new_overlap_years, legacy_overlap_years)) {
  stop(
    "New and legacy overlap periods do not contain identical years after integer coercion. ",
    "New-only: ", paste(setdiff(new_overlap_years, legacy_overlap_years), collapse = ", "),
    "; legacy-only: ", paste(setdiff(legacy_overlap_years, new_overlap_years), collapse = ", ")
  )
}

extension_years <- setdiff(new_years, legacy_years)
new_extension <- new[get(YEAR_COL) %in% extension_years]
setorderv(new_extension, YEAR_COL)

common <- intersect(names(new), names(legacy))
numeric_common <- common[
  vapply(new_overlap[, ..common], is.numeric, logical(1)) &
    vapply(legacy_overlap[, ..common], is.numeric, logical(1))
]
numeric_common <- setdiff(numeric_common, YEAR_COL)

comparison <- rbindlist(lapply(numeric_common, function(v) {
  d <- new_overlap[[v]] - legacy_overlap[[v]]
  data.table(
    variable = v,
    n = length(d),
    n_nonfinite_new = sum(!is.finite(new_overlap[[v]])),
    n_nonfinite_legacy = sum(!is.finite(legacy_overlap[[v]])),
    mean_abs_diff = mean(abs(d), na.rm = TRUE),
    max_abs_diff = max(abs(d), na.rm = TRUE),
    mean_signed_diff = mean(d, na.rm = TRUE),
    identical_within_1e_10 = all(abs(d) <= 1e-10, na.rm = TRUE)
  )
}))

# Key manuscript classification thresholds.
# SWE uses the fixed observed-SNOTEL median (390 mm) by team decision; flow
# uses the median of the shared comparison period.
flow_reference_threshold <- sps_flow_threshold(as.data.frame(new))

classify_reference <- function(dt) {
  swe_med <- SWE_CLASSIFICATION_THRESHOLD_MM
  flow_med <- flow_reference_threshold

  out <- dt[, .(wyears, SWE_Ap1st, Flow_spg)]
  out[, class := fifelse(
    SWE_Ap1st >= swe_med & Flow_spg < flow_med, "Paradox Dry",
    fifelse(
      SWE_Ap1st < swe_med & Flow_spg >= flow_med, "Paradox Wet",
      fifelse(
        SWE_Ap1st >= swe_med & Flow_spg >= flow_med,
        "High SWE-High flow",
        "Low SWE-Low flow"
      )
    )
  )]

  list(
    swe_median = swe_med,
    flow_median = flow_med,
    classes = out
  )
}

c_new <- classify_reference(new_overlap)
c_old <- classify_reference(legacy_overlap)

class_compare <- merge(
  c_new$classes[, .(wyears, class_new = class)],
  c_old$classes[, .(wyears, class_legacy = class)],
  by = "wyears",
  all = TRUE
)
class_compare[, same_class := class_new == class_legacy]

summary_qc <- data.table(
  check = c(
    "overlap_row_count",
    "overlap_year_vector_match",
    "shared_numeric_variables",
    "SWE_classification_threshold_mm",
    "Flow_classification_threshold_MAF",
    "classification_changes",
    "new_extension_year_count"
  ),
  new_value = c(
    nrow(new_overlap),
    1,
    length(numeric_common),
    c_new$swe_median,
    c_new$flow_median,
    class_compare[same_class != TRUE, .N],
    length(extension_years)
  ),
  legacy_value = c(
    nrow(legacy_overlap),
    1,
    length(numeric_common),
    c_old$swe_median,
    c_old$flow_median,
    0,
    0
  )
)

out_dir <- file.path(audit_dir, "02_legacy_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fwrite(
  comparison,
  file.path(out_dir, "02_variable_difference_summary.csv")
)
fwrite(
  class_compare,
  file.path(out_dir, "02_year_type_comparison.csv")
)
fwrite(
  summary_qc,
  file.path(out_dir, "02_legacy_validation_summary.csv")
)

writeLines(
  capture.output({
    cat("NEW DATASET — OVERLAP PERIOD\n")
    str(new_overlap)
    cat("\nLEGACY DATASET — OVERLAP PERIOD\n")
    str(legacy_overlap)
    cat("\nNEW DATASET — EXTENSION YEARS\n")
    print(new_extension)
    cat("\nVARIABLE DIFFERENCES\n")
    print(comparison)
    cat("\nCLASSIFICATION DIFFERENCES\n")
    print(class_compare[same_class != TRUE])
  }),
  file.path(out_dir, "02_legacy_validation_report.txt")
)

cat("\nLegacy validation completed over shared years ",
    min(overlap_years), "-", max(overlap_years), ".\n", sep = "")
cat("New extension years: ",
    if (length(extension_years)) paste(extension_years, collapse = ", ") else "none",
    "\n", sep = "")
cat("Variables compared: ", length(numeric_common), "\n", sep = "")
cat("Variables identical within 1e-10: ",
    comparison[identical_within_1e_10 == TRUE, .N], "/",
    nrow(comparison), "\n", sep = "")
cat("Year-type changes: ",
    class_compare[same_class != TRUE, .N], "\n", sep = "")
cat("\nLargest differences:\n")
print(utils::head(comparison[order(-max_abs_diff)], 10L))
