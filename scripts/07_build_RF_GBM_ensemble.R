# MODEL 07 =====================================================================
# BUILD FINAL 50/50 RF + GBM ENSEMBLE
#
# For each M0-M5 x held-out year:
#   500 RF tree-level members + 500 bootstrap-refitted GBM members
#   = 1000-member equal-weight algorithm ensemble.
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
source(file.path(repo_root, "R", "build_ensemble.R"))
rf_file  = file.path(forecast_dir, "05_RF_LOYO", "05_RF_LOYO_tree_predictions_500members.rds")
gbm_file = file.path(forecast_dir, "06_GBM_LOYO",
  "06_GBM_LOYO_bootstrap_predictions_500members.rds")
fixed_file = file.path(derived_dir, "04b_development_RET50", "04b_fixed_predictor_registry.rds")
rf_settings = file.path(audit_dir, "05_RF_LOYO", "05_RF_LOYO_settings.csv")
gbm_settings = file.path(audit_dir, "06_GBM_LOYO", "06_GBM_LOYO_settings.csv")

required = c(rf_file, gbm_file, fixed_file, rf_settings, gbm_settings)
missing  = required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required input(s):\n  ", paste(missing, collapse = "\n  "))
}

fixed_md5 = unname(tools::md5sum(fixed_file))
for (settings_path in c(rf_settings, gbm_settings)) {
  z = fread(settings_path)
  got = z[setting == "RET50_registry_md5", value]
  if (length(got) != 1L || got != fixed_md5) {
    stop("RF and GBM must be recomputed from the same frozen RET50 registry: ", settings_path)
  }
}
rf                  = as.data.table(readRDS(rf_file))
gbm                 = as.data.table(readRDS(gbm_file))
ens                 = build_equal_weight_ensemble(rf_members = rf, gbm_members = gbm,
  expected_rf_members = RF_N_TREES, expected_gbm_members = GBM_N_MEMBERS)
members             = ens$members
summary_loyo        = ens$summary
out_dir             = file.path(forecast_dir, "07_RF_GBM_ensemble")
aud_dir             = file.path(audit_dir, "07_RF_GBM_ensemble")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)
expected_cases   = length(MODEL_IDS) * N_ANALYSIS_YEARS
total_members    = RF_N_TREES + GBM_N_MEMBERS
member_count_bad = members[, .N, by = .(model_id, held_out_wy)][N != total_members]
source_count_bad = members[, .N, by = .(model_id, held_out_wy, source_model)][
  (source_model == "RF" & N != RF_N_TREES) |
    (source_model == "GBM" & N != GBM_N_MEMBERS)]

case_bad = summary_loyo[, .N, by = .(model_id, held_out_wy)][N != 1L]
qc       = data.table(check = c("forecast_cases", "1000_members_per_case",
    "500_RF_and_500_GBM_per_case", "unique_summary_case", "nonfinite_predictions",
    "model_coverage", "year_coverage"), expected = c(expected_cases, 0L, 0L, 0L, 0L,
    length(MODEL_IDS), N_ANALYSIS_YEARS), actual = c(nrow(summary_loyo),
    nrow(member_count_bad), nrow(source_count_bad), nrow(case_bad),
    sum(!is.finite(members$prediction_maf)), uniqueN(summary_loyo$model_id),
    uniqueN(summary_loyo$held_out_wy)))
qc[, pass := expected == actual]

if (any(!qc$pass)) {
  print(qc)
  stop("RF+GBM ensemble failed hard QC.")
}

saveRDS(members, file.path(out_dir, "07_RF_GBM_ensemble_1000members.rds"))
fwrite(members, file.path(out_dir, "07_RF_GBM_ensemble_1000members.csv.gz"))
saveRDS(summary_loyo, file.path(out_dir, "07_RF_GBM_forecast_summary.rds"))
fwrite(summary_loyo, file.path(out_dir, "07_RF_GBM_forecast_summary.csv"))
fwrite(qc, file.path(aud_dir, "07_RF_GBM_hard_QC.csv"))
settings = data.table(setting = c("RF_source", "GBM_source", "RF_members", "GBM_members",
    "total_members", "RF_weight", "GBM_weight", "combination_rule"), value = c(
    "05 RET50-frozen M0-M5 ranger LOYO", "06 RET50-frozen M0-M5 bootstrap-GBM LOYO",
    as.character(RF_N_TREES), as.character(GBM_N_MEMBERS), as.character(total_members),
    "0.50", "0.50", "member concatenation within identical model x held-out-year case"))
fwrite(settings, file.path(aud_dir, "07_RF_GBM_settings.csv"))
writeLines(capture.output(sessionInfo()), file.path(aud_dir, "07_RF_GBM_sessionInfo.txt"))
cat("\nFinal 50/50 RF+GBM ensemble completed successfully.\n")
