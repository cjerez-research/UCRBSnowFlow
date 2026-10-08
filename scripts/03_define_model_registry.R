# MODEL 03 =====================================================================
# DEFINE FIXED M0-M5 MODEL REGISTRY
# Predictor membership is fixed a priori by the manuscript design.
# No target-based screening, lead-based availability logic, or RET50 filtering.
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

out_dir <- file.path(derived_dir, "03_model_registry")
aud_dir <- file.path(audit_dir, "03_model_registry")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)

registry <- build_model_registry()

qc <- data.table(
  check = c(
    "six_models",
    "model_ids_M0_M5",
    "unique_model_ids",
    "all_models_have_predictors"
  ),
  expected = c(6L, 1L, 6L, 0L),
  actual = c(
    nrow(registry),
    as.integer(identical(registry$model_id, MODEL_IDS)),
    uniqueN(registry$model_id),
    registry[n_predictors < 1L, .N]
  )
)
qc[, pass := expected == actual]

if (any(!qc$pass)) {
  print(qc)
  stop("Model registry failed hard QC.")
}

saveRDS(registry, file.path(out_dir, "03_model_registry.rds"))
fwrite(registry, file.path(out_dir, "03_model_registry.csv"))
fwrite(qc, file.path(aud_dir, "03_model_registry_hard_QC.csv"))
writeLines(
  capture.output(sessionInfo()),
  file.path(aud_dir, "03_model_registry_sessionInfo.txt")
)

cat("\nM0-M5 model registry written successfully.\n")
print(registry)
