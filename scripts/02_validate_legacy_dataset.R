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

new_file <- analysis_input_file
legacy_file <- file.path(repo_root, LEGACY_REFERENCE_FILE)

required <- c(new_file, legacy_file)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop("Missing validation input(s):\n  ", paste(missing, collapse = "\n  "))
}

new <- as.data.table(readRDS(new_file))
legacy <- as.data.table(readRDS(legacy_file))

new <- new[get(YEAR_COL) %in% ANALYSIS_YEARS]
legacy <- legacy[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(new, YEAR_COL)
setorderv(legacy, YEAR_COL)

if (!identical(new[[YEAR_COL]], legacy[[YEAR_COL]])) {
  stop("New and legacy datasets do not contain identical analysis years.")
}

common <- intersect(names(new), names(legacy))
numeric_common <- common[
  vapply(new[, ..common], is.numeric, logical(1)) &
    vapply(legacy[, ..common], is.numeric, logical(1))
]
numeric_common <- setdiff(numeric_common, YEAR_COL)

comparison <- rbindlist(lapply(numeric_common, function(v) {
  d <- new[[v]] - legacy[[v]]
  data.table(
    variable = v,
    n = length(d),
    n_nonfinite_new = sum(!is.finite(new[[v]])),
    n_nonfinite_legacy = sum(!is.finite(legacy[[v]])),
    mean_abs_diff = mean(abs(d), na.rm = TRUE),
    max_abs_diff = max(abs(d), na.rm = TRUE),
    mean_signed_diff = mean(d, na.rm = TRUE),
    identical_within_1e_10 = all(abs(d) <= 1e-10, na.rm = TRUE)
  )
}))

# Key manuscript medians and median-split classifications.
classify_median <- function(dt) {
  swe_med <- median(dt$SWE_Ap1st, na.rm = TRUE)
  flow_med <- median(dt$Flow_spg, na.rm = TRUE)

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

c_new <- classify_median(new)
c_old <- classify_median(legacy)

class_compare <- merge(
  c_new$classes[, .(wyears, class_new = class)],
  c_old$classes[, .(wyears, class_legacy = class)],
  by = "wyears",
  all = TRUE
)
class_compare[, same_class := class_new == class_legacy]

summary_qc <- data.table(
  check = c(
    "row_count_match",
    "year_vector_match",
    "shared_numeric_variables",
    "SWE_median_abs_diff",
    "flow_median_abs_diff",
    "classification_changes"
  ),
  new_value = c(
    nrow(new),
    1,
    length(numeric_common),
    c_new$swe_median,
    c_new$flow_median,
    class_compare[same_class != TRUE, .N]
  ),
  legacy_value = c(
    nrow(legacy),
    1,
    length(numeric_common),
    c_old$swe_median,
    c_old$flow_median,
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
    cat("NEW DATASET\n")
    str(new)
    cat("\nLEGACY DATASET\n")
    str(legacy)
    cat("\nVARIABLE DIFFERENCES\n")
    print(comparison)
    cat("\nCLASSIFICATION DIFFERENCES\n")
    print(class_compare[same_class != TRUE])
  }),
  file.path(out_dir, "02_legacy_validation_report.txt")
)

cat("\nLegacy validation completed.\n")
cat("Variables compared: ", length(numeric_common), "\n", sep = "")
cat("Variables identical within 1e-10: ",
    comparison[identical_within_1e_10 == TRUE, .N], "/",
    nrow(comparison), "\n", sep = "")
cat("Year-type changes: ",
    class_compare[same_class != TRUE, .N], "\n", sep = "")
cat("\nLargest differences:\n")
print(utils::head(comparison[order(-max_abs_diff)], 10L))
