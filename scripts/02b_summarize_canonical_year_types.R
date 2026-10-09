# DATA 02b =====================================================================
# SUMMARIZE CANONICAL WY1950-2026 SNOW-FLOW YEAR TYPES
#
# Uses the final canonical analysis input and the team-approved classification rule:
#   SWE split = 390 mm, anchored to the observed SNOTEL/NRCS April 1 SWE median;
#   flow split = median April-July flow over the configured analysis period.
# This script is descriptive only; it does not alter the analysis dataset.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

if (!file.exists(analysis_input_file)) {
  stop("Canonical analysis input not found: ", analysis_input_file)
}

x <- as.data.table(readRDS(analysis_input_file))
x <- x[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(x, YEAR_COL)

if (!identical(as.integer(x[[YEAR_COL]]), as.integer(ANALYSIS_YEARS))) {
  stop("Canonical analysis years do not match configured WY1950-2026.")
}

swe_threshold <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_median <- sps_flow_threshold(as.data.frame(x))

classes <- x[, .(
  wyears,
  SWE_Ap1st,
  Flow_spg,
  flow_status_manuscript
)]

classes[, class := fifelse(
  SWE_Ap1st >= swe_threshold & Flow_spg < flow_median,
  "Paradox Dry",
  fifelse(
    SWE_Ap1st < swe_threshold & Flow_spg >= flow_median,
    "Paradox Wet",
    fifelse(
      SWE_Ap1st >= swe_threshold & Flow_spg >= flow_median,
      "High SWE-High flow",
      "Low SWE-Low flow"
    )
  )
)]

classes[, SWE_minus_threshold_mm := SWE_Ap1st - swe_threshold]
classes[, Flow_minus_median_maf := Flow_spg - flow_median]

counts <- classes[, .(n_years = .N), by = class][order(class)]

summary <- data.table(
  metric = c(
    "analysis_start_wy",
    "analysis_end_wy",
    "n_years",
    "SWE_classification_threshold_mm",
    "Flow_classification_threshold_MAF",
    "Paradox_Dry_n",
    "Paradox_Wet_n",
    "High_SWE_High_flow_n",
    "Low_SWE_Low_flow_n"
  ),
  value = c(
    ANALYSIS_START,
    ANALYSIS_END,
    nrow(classes),
    swe_threshold,
    flow_median,
    classes[class == "Paradox Dry", .N],
    classes[class == "Paradox Wet", .N],
    classes[class == "High SWE-High flow", .N],
    classes[class == "Low SWE-Low flow", .N]
  )
)

out_dir <- file.path(audit_dir, "02b_canonical_year_types")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fwrite(summary, file.path(out_dir, "02b_canonical_year_type_summary.csv"))
fwrite(
  data.table(
    setting = c(
      "SWE_classification_threshold_source",
      "Flow_classification_reference_period",
      "Flow_classification_threshold_source"
    ),
    value = c(
      SWE_CLASSIFICATION_THRESHOLD_SOURCE,
      paste0("WY", FLOW_CLASSIFICATION_REFERENCE_START, "-", FLOW_CLASSIFICATION_REFERENCE_END),
      FLOW_CLASSIFICATION_THRESHOLD_SOURCE
    )
  ),
  file.path(out_dir, "02b_canonical_year_type_settings.csv")
)
fwrite(counts, file.path(out_dir, "02b_canonical_year_type_counts.csv"))
fwrite(classes, file.path(out_dir, "02b_canonical_year_types.csv"))

cat("\nCanonical WY1950-2026 year-type summary:\n")
print(summary)
cat("\nCounts:\n")
print(counts)
cat("\nWY2020-2026:\n")
print(classes[wyears >= 2020])
