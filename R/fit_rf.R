tune_rf_mtry_oob <- function(train_df,
                             target_col,
                             predictors,
                             tuning_trees = 300L,
                             min_node_size = 5L,
                             seed_base = 1L) {
  grid <- data.table::rbindlist(lapply(seq_along(predictors), function(m) {
    seed_m <- as.integer(seed_base + m)
    fit <- ranger::ranger(
      dependent.variable.name = target_col,
      data = train_df[, c(target_col, predictors), drop = FALSE],
      num.trees = tuning_trees,
      mtry = m,
      min.node.size = min_node_size,
      replace = TRUE,
      importance = "none",
      write.forest = FALSE,
      seed = seed_m
    )
    data.table::data.table(
      candidate_mtry = m,
      oob_mse = fit$prediction.error,
      tuning_seed = seed_m
    )
  }))

  if (any(!is.finite(grid$oob_mse))) {
    stop("Non-finite OOB MSE during RF mtry tuning.")
  }

  best <- grid[order(oob_mse, candidate_mtry)][1]
  list(selected_mtry = best$candidate_mtry, tuning_grid = grid)
}

fit_rf_fold <- function(train_df,
                        test_df,
                        target_col,
                        predictors,
                        model_id,
                        fold_id,
                        held_out_wy,
                        fold_seed,
                        n_trees = 500L,
                        tuning_trees = 300L,
                        min_node_size = 5L) {
  tuned <- tune_rf_mtry_oob(
    train_df = train_df,
    target_col = target_col,
    predictors = predictors,
    tuning_trees = tuning_trees,
    min_node_size = min_node_size,
    seed_base = fold_seed + 10000L
  )

  final_fit <- ranger::ranger(
    dependent.variable.name = target_col,
    data = train_df[, c(target_col, predictors), drop = FALSE],
    num.trees = n_trees,
    mtry = tuned$selected_mtry,
    min.node.size = min_node_size,
    replace = TRUE,
    importance = "permutation",
    write.forest = TRUE,
    seed = fold_seed + 20000L
  )

  pred_all <- predict(
    final_fit,
    data = test_df[, predictors, drop = FALSE],
    predict.all = TRUE
  )$predictions

  members <- as.numeric(pred_all[1, ])
  if (length(members) != n_trees || any(!is.finite(members))) {
    stop("Invalid RF member vector at ", model_id, " / ", fold_id, ".")
  }

  qs <- as.numeric(stats::quantile(
    members, c(.05, .25, .50, .75, .95), names = FALSE
  ))

  raw_imp <- final_fit$variable.importance[predictors]

  member_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    member_id = seq_len(n_trees),
    source_model = "RF",
    observed_maf = test_df[[target_col]][1],
    prediction_maf = members
  )

  summary_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    observed_maf = test_df[[target_col]][1],
    rf_mean_maf = mean(members),
    rf_median_maf = stats::median(members),
    rf_q05_maf = qs[1],
    rf_q25_maf = qs[2],
    rf_q50_maf = qs[3],
    rf_q75_maf = qs[4],
    rf_q95_maf = qs[5],
    rf_sd_maf = stats::sd(members),
    n_members = n_trees,
    n_train_years = nrow(train_df),
    n_predictors = length(predictors),
    selected_mtry = tuned$selected_mtry,
    fold_seed = fold_seed
  )

  importance_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    predictor = predictors,
    permutation_importance = as.numeric(raw_imp)
  )

  tuning_dt <- data.table::copy(tuned$tuning_grid)
  tuning_dt[, `:=`(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    selected_mtry = tuned$selected_mtry
  )]

  diagnostics_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    n_train_years = nrow(train_df),
    n_predictors = length(predictors),
    selected_mtry = tuned$selected_mtry,
    oob_mse = final_fit$prediction.error,
    oob_rmse = sqrt(final_fit$prediction.error),
    oob_r_squared = final_fit$r.squared,
    fold_seed = fold_seed
  )

  list(
    members = member_dt,
    summary = summary_dt,
    importance = importance_dt,
    tuning = tuning_dt,
    diagnostics = diagnostics_dt
  )
}
