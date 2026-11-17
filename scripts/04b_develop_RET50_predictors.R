# MODEL 04b: RF-P10 / GBM-P20 iterative pruning and RET50 for RQ1.
# Retrospective development-stage LOYO, followed by fixed predictor registry.
# This stage precedes final RF / GBM LOYO and does NOT generate hindcasts.
# WARNING: development uses the same 1950-2026 period later evaluated by LOYO.
# Fixed-set LOYO is diagnostic, NOT an independent/nested model-selection test.

rm(list = ls())
gc()
suppressPackageStartupMessages({
  library(data.table)
  library(ranger)
  library(gbm)
})
if (!file.exists("scripts/00_setup.R")) stop("Run from the UCRBSnowFlow root.")
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "model_registry.R"))
source(file.path(repo_root, "R", "fit_rf.R"))
source(file.path(repo_root, "R", "fit_gbm.R"))
source(file.path(repo_root, "R", "predictor_pruning.R"))

model_file = file.path(derived_dir, "03_model_registry", "03_model_registry.rds")
fold_file = file.path(derived_dir, "04_LOYO_registry", "04_LOYO_fold_registry.rds")
membership_file = file.path(derived_dir, "04_LOYO_registry", "04_LOYO_membership.rds")
required = c(analysis_input_file, model_file, fold_file, membership_file)
if (any(!file.exists(required))) {
  stop("Missing inputs: ", paste(required[!file.exists(required)], collapse = "; "))
}
registry = as.data.table(readRDS(model_file))
folds = as.data.table(readRDS(fold_file))
membership = as.data.table(readRDS(membership_file))
dat = as.data.table(readRDS(analysis_input_file))
setorderv(dat, YEAR_COL)
if (!identical(as.integer(folds$held_out_wy), as.integer(ANALYSIS_YEARS))) {
  stop("Development folds must cover all configured analysis years.")
}
if (!identical(as.integer(dat[[YEAR_COL]]), as.integer(ANALYSIS_YEARS))) {
  stop("Analysis data must contain exactly one row per configured year.")
}
if (!identical(as.character(registry$model_id), as.character(MODEL_IDS))) {
  stop("Model-registry mismatch.")
}

# Use fresh, content-addressed checkpoints. Older unpruned runs cannot be reused.
fingerprint_files = c(analysis_input_file, model_file, fold_file,
  file.path(repo_root, "config", "analysis_config.R"),
  file.path(repo_root, "R", "predictor_pruning.R"),
  file.path(repo_root, "scripts", "04b_develop_RET50_predictors.R"),
  file.path(repo_root, "R", "fit_rf.R"),
  file.path(repo_root, "R", "fit_gbm.R"))
signature = paste(substr(unname(tools::md5sum(fingerprint_files)), 1, 8),
  collapse = "_")
chk_dir = file.path(model_dir, "04b_development_RET50", "checkpoints", signature)
out_dir = file.path(derived_dir, "04b_development_RET50")
audit = file.path(audit_dir, "04b_development_RET50")
for (dd in c(chk_dir, out_dir, audit)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

candidate = rbindlist(lapply(MODEL_IDS, function(id) {
  data.table(model_id = id,
    predictor = predictors_for_model(registry, id))
}))
selected_all = list()
history_all = list()
counter = 0L
for (algorithm in c("RF", "GBM")) {
  for (mm in seq_along(MODEL_IDS)) {
    model_id = MODEL_IDS[mm]
    initial = predictors_for_model(registry, model_id)
    for (ii in seq_len(nrow(folds))) {
      year = folds$held_out_wy[ii]
      fold_id = as.character(folds$fold_id[ii])
      current_fold_id = fold_id
      # External name differs from membership column, preventing NSE ambiguity.
      train_years = membership[membership[["fold_id"]] == current_fold_id &
        role == "TRAIN", target_wy]
      if (length(train_years) != length(ANALYSIS_YEARS) - 1L ||
          year %in% train_years) stop("Invalid development fold: ", fold_id)
      train = as.data.frame(dat[get(YEAR_COL) %in% train_years,
        c(TARGET_COL, initial), with = FALSE])
      if (nrow(train) != length(train_years)) stop("Training data mismatch.")
      seed = as.integer(folds$fold_seed[ii] + mm * 10000000L +
        if (algorithm == "GBM") 2000000L else 0L)
      checkpoint = file.path(chk_dir,
        sprintf("%s_%s_%s.rds", algorithm, model_id, fold_id))
      if (file.exists(checkpoint)) {
        result = readRDS(checkpoint)
      } else {
        result = prune_predictors_one_development_fold(
          train, TARGET_COL, initial, algorithm, model_id, fold_id, year,
          seed, rf_threshold = PRUNING_RF_THRESHOLD,
          gbm_threshold = PRUNING_GBM_THRESHOLD,
          min_predictors = PRUNING_MIN_PREDICTORS,
          rf_tuning_trees = RF_TUNING_TREES,
          rf_trees = RF_N_TREES, rf_min_node_size = RF_MIN_NODE_SIZE,
          gbm_trees = GBM_N_TREES,
          gbm_interaction_depth = GBM_INTERACTION_DEPTH,
          gbm_shrinkage = GBM_SHRINKAGE,
          gbm_min_obs_node = GBM_MIN_OBS_NODE,
          gbm_bag_fraction = GBM_BAG_FRACTION)
        saveRDS(result, checkpoint)
      }
      if (!all(result$selected %in% initial)) {
        stop("Unexpected retained predictor at ", algorithm, "/", fold_id)
      }
      counter = counter + 1L
      selected_all[[counter]] = data.table(algorithm = algorithm,
        model_id = model_id, held_out_wy = year, fold_id = fold_id,
        predictor = initial, selected = initial %in% result$selected)
      history_all[[counter]] = result$history
    }
    cat("Development complete: ", algorithm, " / ", model_id, "\n", sep = "")
  }
}
selections = rbindlist(selected_all)
history = rbindlist(history_all, fill = TRUE)
ret = select_ret50_by_method_and_model(selections, candidate,
  years = ANALYSIS_YEARS, cutoff = PRUNING_RETENTION,
  min_predictors = PRUNING_MIN_PREDICTORS)
fwrite(selections, file.path(out_dir, "04b_fold_selected_predictors.csv"))
fwrite(history, file.path(out_dir, "04b_iterative_pruning_history.csv"))
fwrite(ret$evidence, file.path(out_dir, "04b_RET50_frequency_all_predictors.csv"))
fwrite(ret$sizes, file.path(audit, "04b_RET50_selected_set_sizes.csv"))
saveRDS(ret$fixed, file.path(out_dir, "04b_fixed_predictor_registry.rds"))
fwrite(ret$fixed, file.path(out_dir, "04b_fixed_predictor_registry.csv"))
settings = data.table(setting = c("development_period", "RF_threshold",
  "GBM_threshold", "RET50_cutoff", "min_predictors_M1_M5",
  "M0_one_predictor_exception", "development_folds",
  "selection_within_development_fold_training_only",
  "RET50_selected_on_full_retrospective_period",
  "nested_outer_validation", "signature"), value = c(
  paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
  PRUNING_RF_THRESHOLD, PRUNING_GBM_THRESHOLD, PRUNING_RETENTION,
  PRUNING_MIN_PREDICTORS, "TRUE", nrow(folds), "TRUE",
  "TRUE", "FALSE", signature))
fwrite(settings, file.path(audit, "04b_pruning_settings.csv"))
writeLines(capture.output(sessionInfo()),
  file.path(audit, "04b_sessionInfo.txt"))
cat("RQ1 RF-P10/GBM-P20 RET50 frozen successfully.\n")
print(ret$sizes)
