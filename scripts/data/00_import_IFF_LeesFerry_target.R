# DATA 00 ======================================================================
# IMPORT FROZEN LEES FERRY APR-JUL TARGET FROM INTERANNUALFLOWFORECAST
#
# Copies the curated seasonal target and its provenance from the sibling IFF
# repository. This is the authoritative source for the WY2026 extension.
#
# Active UCRBSnowFlow analysis dates are NOT changed by this script.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")

iff_repo <- Sys.getenv(
  "UCRBSNOWFLOW_IFF_REPO",
  unset = file.path(dirname(repo_root), "InterannualFlowForecast")
)

iff_target <- file.path(
  iff_repo,
  "data", "forecast_inputs",
  "21_target_AprJul_LeesFerry_1906_2026.rds"
)

if (!file.exists(iff_target)) {
  stop(
    "IFF target file not found:\n  ", iff_target,
    "\nSet UCRBSNOWFLOW_IFF_REPO if the sibling repository is elsewhere."
  )
}

x <- as.data.table(readRDS(iff_target))

target_col <- "target_apr_jul_flow_maf"
required <- c("target_wy", target_col)
missing <- setdiff(required, names(x))
if (length(missing)) {
  stop("IFF target missing required columns: ", paste(missing, collapse = ", "))
}

source_col <- intersect(c("target_source", "source"), names(x))
tier_col <- intersect(c("target_source_tier", "source_tier"), names(x))
source_col <- if (length(source_col)) source_col[1] else NA_character_
tier_col <- if (length(tier_col)) tier_col[1] else NA_character_

if (is.na(source_col) || is.na(tier_col)) {
  stop(
    "IFF target does not expose both source and source-tier provenance. ",
    "Available columns: ", paste(names(x), collapse = ", ")
  )
}

out <- x[, .(
  wyears = as.integer(target_wy),
  Flow_spg = as.numeric(get(target_col)),
  target_source = as.character(get(source_col)),
  target_source_tier = as.character(get(tier_col))
)]

setorder(out, wyears)

if (out[, anyDuplicated(wyears)] != 0L) {
  stop("IFF target contains duplicate target_wy values.")
}

required_analysis_years <- 1950L:2026L
analysis <- out[wyears %in% required_analysis_years]

qc <- data.table(
  check = c(
    "analysis_year_count",
    "analysis_years_exact",
    "finite_analysis_targets",
    "WY2026_present",
    "provenance_source_complete",
    "provenance_tier_complete"
  ),
  expected = c(
    length(required_analysis_years), 1L, 0L, 1L, 0L, 0L
  ),
  actual = c(
    nrow(analysis),
    as.integer(identical(analysis$wyears, required_analysis_years)),
    sum(!is.finite(analysis$Flow_spg)),
    as.integer(2026L %in% analysis$wyears),
    sum(is.na(analysis$target_source) | !nzchar(analysis$target_source)),
    sum(is.na(analysis$target_source_tier) | !nzchar(analysis$target_source_tier))
  )
)
qc[, pass := expected == actual]

# Preserve IFF provenance exactly and add the manuscript status convention as a
# separate, explicit field. WY1950-2020 are treated as validated/finalized;
# WY2021-2026 remain provisional. Do not overwrite the original IFF tier.
out[, flow_status_manuscript := fifelse(
  wyears <= 2020L,
  "finalized",
  "provisional"
)]

provenance_by_year <- out[
  wyears %between% c(1950L, 2026L),
  .(
    wyears,
    Flow_spg,
    target_source,
    target_source_tier,
    flow_status_manuscript
  )
]

provenance_summary <- provenance_by_year[
  ,
  .(
    first_wy = min(wyears),
    last_wy = max(wyears),
    n_years = .N
  ),
  by = .(
    target_source,
    target_source_tier,
    flow_status_manuscript
  )
][order(first_wy)]

flow_audit_dir <- file.path(audit_dir, "flow")
dir.create(flow_audit_dir, recursive = TRUE, showWarnings = FALSE)

fwrite(qc, file.path(flow_audit_dir, "00_IFF_target_hard_QC.csv"))
fwrite(
  provenance_by_year,
  file.path(flow_audit_dir, "00_IFF_target_provenance_by_year.csv")
)
fwrite(
  provenance_summary,
  file.path(flow_audit_dir, "00_IFF_target_provenance_summary.csv")
)

print(qc)
cat("\nIFF target provenance summary:\n")
print(provenance_summary)
cat("\nWY2020-2026 provenance:\n")
print(provenance_by_year[wyears >= 2020L])

if (any(!qc$pass)) {
  stop("IFF target import failed hard QC.")
}

out_rds <- file.path(
  repo_root, "data", "source_inputs",
  "LeesFerry_AprJul_naturalized_flow_1906_2026.rds"
)
out_csv <- sub("\\.rds$", ".csv", out_rds)

saveRDS(out, out_rds)
fwrite(out, out_csv)

cat("\nFrozen IFF target written to:\n  ", out_rds, "\n", sep = "")
