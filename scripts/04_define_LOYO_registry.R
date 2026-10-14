# MODEL 04 =====================================================================
# DEFINE CONFIGURED LEAVE-ONE-YEAR-OUT (LOYO) REGISTRY
# The same folds are used by RF and GBM and by every M0-M5 configuration.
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
source(file.path(repo_root, "R", "model_registry.R"))
source(file.path(repo_root, "R", "cv_registry.R"))
model_registry_file = file.path(derived_dir, "03_model_registry", "03_model_registry.rds")
required            = c(analysis_input_file, model_registry_file)
missing             = required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required input(s):\n  ", paste(missing, collapse = "\n  "))
}

dat            = as.data.table(readRDS(analysis_input_file))
model_registry = as.data.table(readRDS(model_registry_file))
predictors     = all_registered_predictors(model_registry)
validate_analysis_data(dat = dat, years = ANALYSIS_YEARS, year_col = YEAR_COL,
  target_col = TARGET_COL, predictors = predictors)
cv         = build_cv_registry(years = ANALYSIS_YEARS, scheme = "LOYO", base_seed = BASE_SEED)
out_dir    = file.path(derived_dir, "04_LOYO_registry")
aud_dir    = file.path(audit_dir, "04_LOYO_registry")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(cv$registry, file.path(out_dir, "04_LOYO_fold_registry.rds"))
fwrite(cv$registry, file.path(out_dir, "04_LOYO_fold_registry.csv"))
saveRDS(cv$membership, file.path(out_dir, "04_LOYO_membership.rds"))
fwrite(cv$membership, file.path(out_dir, "04_LOYO_membership.csv"))
fwrite(cv$qc, file.path(aud_dir, "04_LOYO_hard_QC.csv"))
writeLines(capture.output(sessionInfo()), file.path(aud_dir, "04_LOYO_sessionInfo.txt"))
cat("\nLOYO registry written successfully: ", nrow(cv$registry), " folds.\n", sep = "")
