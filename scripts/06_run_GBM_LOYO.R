# MODEL 06 =====================================================================
# FINAL GRADIENT BOOSTING LOYO FOR M0-M5 WITH RET50-FROZEN PREDICTORS
#
# Adapted from InterannualFlowForecast final GBM engine:
#   * 500 independently bootstrap-refitted GBMs per held-out fold
#   * 500 trees/model
#   * interaction depth = 2
#   * shrinkage = 0.02
#   * minimum node size = 5
#
# Uses development-stage RF-P10 / GBM-P20 + RET50 frozen registry (script 04b).
# No predictor pruning is performed on the final LOYO test year.
# =============================================================================

rm(list = ls())
gc()
suppressPackageStartupMessages({
  library(data.table)
  library(gbm)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "model_registry.R"))
source(file.path(repo_root, "R", "fit_gbm.R"))
model_registry_file = file.path(derived_dir, "03_model_registry", "03_model_registry.rds")
fold_file           = file.path(derived_dir, "04_LOYO_registry", "04_LOYO_fold_registry.rds")
membership_file     = file.path(derived_dir, "04_LOYO_registry", "04_LOYO_membership.rds")
fixed_file          = file.path(derived_dir, "04b_development_RET50", "04b_fixed_predictor_registry.rds")
required            = c(analysis_input_file, model_registry_file, fold_file, membership_file, fixed_file)
missing             = required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required input(s):\n  ", paste(missing, collapse = "\n  "))
}

dat = as.data.table(readRDS(analysis_input_file))
dat = dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)
model_registry = as.data.table(readRDS(model_registry_file))
fold_registry  = as.data.table(readRDS(fold_file))
membership     = as.data.table(readRDS(membership_file))
fixed_registry = as.data.table(readRDS(fixed_file))
fixed_md5 = unname(tools::md5sum(fixed_file))
if (!all(c("algorithm", "model_id", "predictor", "final_selected") %in% names(fixed_registry)) ||
    any(fixed_registry$final_selected != TRUE)) {
  stop("Missing or invalid RET50 frozen-predictor registry.")
}
out_dir        = file.path(forecast_dir, "06_GBM_LOYO")
met_dir        = file.path(metric_dir, "06_GBM_LOYO")
aud_dir        = file.path(audit_dir, "06_GBM_LOYO")
analysis_md5   = unname(tools::md5sum(analysis_input_file))
run_signature  = paste(substr(analysis_md5, 1L, 12L),
  substr(fixed_md5, 1L, 12L),
  substr(unname(tools::md5sum(file.path(repo_root, "config", "analysis_config.R"))), 1L, 8L),
  substr(unname(tools::md5sum(file.path(repo_root, "R", "fit_gbm.R"))), 1L, 8L), sep = "_")
chk_dir        = file.path(model_dir, "06_GBM_LOYO", "checkpoints",
  paste0("WY", ANALYSIS_START, "_", ANALYSIS_END, "_", run_signature))
for (dd in c(out_dir, met_dir, aud_dir, chk_dir)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

members_list     = list()
summary_list     = list()
importance_list  = list()
diagnostics_list = list()
counter          = 0L
for (m_idx in seq_len(nrow(model_registry))) {
  model_id   = model_registry$model_id[m_idx]
  initial = predictors_for_model(model_registry, model_id)
  current_id = model_id
  predictors = fixed_registry[algorithm == "GBM" & model_id == current_id, predictor]
  if (!length(predictors) || anyDuplicated(predictors) ||
      !all(predictors %in% initial) ||
      length(predictors) < min(PRUNING_MIN_PREDICTORS, length(initial))) {
    stop("Invalid GBM frozen RET50 predictors for ", model_id)
  }
  cat("\n", model_id, " | predictors: ", paste(predictors, collapse = ", "), "\n", sep = "")
  model_summary = vector("list", nrow(fold_registry))
  for (ii in seq_len(nrow(fold_registry))) {
    fold_id     = fold_registry$fold_id[ii]
    fold_key    = as.character(fold_id)
    held_out_wy = fold_registry$held_out_wy[ii]
    train_years = membership[membership[["fold_id"]] == fold_key & role == "TRAIN", target_wy]
    test_years  = membership[membership[["fold_id"]] == fold_key & role == "TEST", target_wy]
    if (length(test_years) != 1L ||
        !identical(as.integer(test_years), as.integer(held_out_wy))) {
      stop("Invalid TEST membership at ", fold_id, ".")
    }

    train_dt = dat[get(YEAR_COL) %in% train_years]
    test_dt  = dat[get(YEAR_COL) == held_out_wy]
    if (nrow(train_dt) != length(train_years) || nrow(test_dt) != 1L) {
      stop("Invalid train/test data split at ", model_id, " / ", fold_id, ".")
    }

    model_seed      = as.integer(fold_registry$fold_seed[ii] + m_idx * 10000000L)
    fold_checkpoint = file.path(chk_dir, sprintf("%s_%s.rds", model_id, fold_id))
    if (file.exists(fold_checkpoint)) {
      fit = readRDS(fold_checkpoint)
      if (!identical(fit$summary$model_id, model_id) ||
          !identical(fit$summary$fold_id, fold_id) ||
          !identical(as.integer(fit$summary$held_out_wy), as.integer(held_out_wy))) {
        stop("Stale or invalid GBM checkpoint: ", fold_checkpoint)
      }
      cat("  resume ", model_id, " / ", fold_id, "\n", sep = "")
    } else {
      fit               = fit_gbm_fold(train_df = as.data.frame(train_dt), test_df = as.data.frame(test_dt),
        target_col        = TARGET_COL, predictors = predictors, model_id = model_id,
        fold_id           = fold_id, held_out_wy = held_out_wy, fold_seed = model_seed,
        n_members         = GBM_N_MEMBERS, n_trees = GBM_N_TREES,
        interaction_depth = GBM_INTERACTION_DEPTH, shrinkage = GBM_SHRINKAGE,
        min_obs_node      = GBM_MIN_OBS_NODE, bag_fraction = GBM_BAG_FRACTION,
        n_workers         = GBM_N_WORKERS)
      saveRDS(fit, fold_checkpoint)
    }

    counter = counter + 1L
    members_list[[counter]] = fit$members
    summary_list[[counter]] = fit$summary
    importance_list[[counter]] = fit$importance
    diagnostics_list[[counter]] = fit$diagnostics
    model_summary[[ii]] = fit$summary

    if (ii %% 10L == 0L || ii == nrow(fold_registry)) {
      cat("  completed ", ii, "/", nrow(fold_registry), " folds\n", sep = "")
    }
  }

  saveRDS(rbindlist(model_summary),
    file.path(chk_dir, sprintf("06_GBM_LOYO_%s_checkpoint.rds", model_id)))
}

members      = rbindlist(members_list)
summary_loyo = rbindlist(summary_list)
importance   = rbindlist(importance_list)
diagnostics  = rbindlist(diagnostics_list)
setorder(members, model_id, held_out_wy, member_id)
setorder(summary_loyo, model_id, held_out_wy)
setorder(importance, model_id, held_out_wy, predictor)
expected_cases = length(MODEL_IDS) * N_ANALYSIS_YEARS
member_bad     = members[, .N, by = .(model_id, held_out_wy)][N != GBM_N_MEMBERS]
case_bad       = summary_loyo[, .N, by = .(model_id, held_out_wy)][N != 1L]
qc             = data.table(check = c("forecast_cases", "500_GBM_members_per_case", "unique_summary_case",
    "nonfinite_predictions", "model_coverage", "year_coverage"), expected = c(
    expected_cases, 0L, 0L, 0L, length(MODEL_IDS), N_ANALYSIS_YEARS), actual = c(
    nrow(summary_loyo), nrow(member_bad), nrow(case_bad),
    sum(!is.finite(members$prediction_maf)), uniqueN(summary_loyo$model_id),
    uniqueN(summary_loyo$held_out_wy)))
qc[, pass := expected == actual]

if (any(!qc$pass)) {
  print(qc)
  stop("GBM LOYO failed hard QC.")
}

saveRDS(members, file.path(out_dir, "06_GBM_LOYO_bootstrap_predictions_500members.rds"))
fwrite(members, file.path(out_dir, "06_GBM_LOYO_bootstrap_predictions_500members.csv.gz"))
saveRDS(summary_loyo, file.path(out_dir, "06_GBM_LOYO_forecast_summary.rds"))
fwrite(summary_loyo, file.path(out_dir, "06_GBM_LOYO_forecast_summary.csv"))
saveRDS(importance, file.path(met_dir, "06_GBM_LOYO_variable_importance_by_fold.rds"))
fwrite(importance, file.path(met_dir, "06_GBM_LOYO_variable_importance_by_fold.csv"))
fwrite(diagnostics, file.path(met_dir, "06_GBM_LOYO_fold_diagnostics.csv"))
fwrite(qc, file.path(aud_dir, "06_GBM_LOYO_hard_QC.csv"))
settings = data.table(setting = c("analysis_period", "models", "predictor_rule",
    "members_per_fold", "trees_per_member", "interaction_depth",
    "shrinkage", "min_obs_node", "bag_fraction", "bootstrap_rule", "parallel_rng_rule",
    "analysis_input_md5", "RET50_registry_md5", "checkpoint_run_signature"), value = c(
    paste0("WY", ANALYSIS_START, "-", ANALYSIS_END), paste(MODEL_IDS, collapse = ";"),
    "development-stage GBM pruning + RET50 frozen predictor sets", as.character(GBM_N_MEMBERS),
    as.character(GBM_N_TREES), as.character(GBM_INTERACTION_DEPTH),
    as.character(GBM_SHRINKAGE), as.character(GBM_MIN_OBS_NODE),
    as.character(GBM_BAG_FRACTION),
    "training fold resampled with replacement independently per member",
    "explicit per-member seeds; mc.set.seed=FALSE", analysis_md5, fixed_md5, run_signature))
fwrite(settings, file.path(aud_dir, "06_GBM_LOYO_settings.csv"))
writeLines(capture.output(sessionInfo()), file.path(aud_dir, "06_GBM_LOYO_sessionInfo.txt"))
cat("\nGBM LOYO completed successfully.\n")
