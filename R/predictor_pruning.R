# RQ1 iterative importance-based pruning, adapted from IFF development workflow.
# Each development LOYO fit uses only its training years; no test-year features
# or responses enter selection in that fold. Global RET50 aggregation uses the
# full development period, so final fixed-set LOYO is RETROSPECTIVE, not
# independent of all years used for predictor selection.
#
# RF: normalized positive permutation importance, RF-P10.
# GBM: normalized relative influence, GBM-P20.
# Remove one lowest-ranked below-threshold variable and refit until convergence
# or the minimum (2 variables, except M0's one-predictor baseline) is reached.

normalized_positive_importance = function(x, predictors) {
  x = as.numeric(x[predictors])
  if (length(x) != length(predictors) || any(!is.finite(x))) {
    stop("Invalid variable-importance vector.")
  }
  x = pmax(x, 0)
  high = max(x)
  if (high <= 0) {
    return(stats::setNames(rep(0, length(x)), predictors))
  }
  stats::setNames(x / high, predictors)
}

prune_predictors_one_development_fold = function(
    train_df, target_col, predictors, method, model_id, fold_id, held_out_wy,
    fold_seed, rf_threshold = 0.10, gbm_threshold = 0.20,
    min_predictors = 2L, rf_tuning_trees = 300L, rf_trees = 500L,
    rf_min_node_size = 5L, gbm_trees = 500L,
    gbm_interaction_depth = 2L, gbm_shrinkage = 0.02,
    gbm_min_obs_node = 5L, gbm_bag_fraction = 1) {

  method = match.arg(method, c("RF", "GBM"))
  stopifnot(length(predictors) >= 1L, !anyDuplicated(predictors),
    all(c(target_col, predictors) %in% names(train_df)))
  if (nrow(train_df) < 5L || anyNA(train_df[, c(target_col, predictors), drop = FALSE])) {
    stop("Invalid development training data.")
  }
  threshold = if (method == "RF") rf_threshold else gbm_threshold
  if (!is.finite(threshold) || threshold <= 0 || threshold > 1) {
    stop("Importance threshold must be in (0, 1].")
  }
  minimum = min(length(predictors), as.integer(min_predictors))
  if (minimum < 1L) stop("Invalid minimum predictor count.")
  current = predictors
  history = list()

  # M0 has one predictor; M1 has two. Neither can be pruned with min=2.
  if (length(current) <= minimum) {
    return(list(selected = current, history = data.table::data.table(
      algorithm = method, model_id = model_id, fold_id = fold_id,
      held_out_wy = held_out_wy, iteration = 0L,
      predictor = current, n_before = length(current),
      relative_to_max = NA_real_, raw_importance = NA_real_,
      removed_this_iteration = FALSE, threshold = threshold,
      selection_note = "min_predictor_count")))
  }

  for (iteration in seq_along(predictors)) {
    iteration_seed = as.integer(fold_seed + iteration * 10000L)
    if (method == "RF") {
      tuned = tune_rf_mtry_oob(train_df, target_col, current,
        tuning_trees = rf_tuning_trees, min_node_size = rf_min_node_size,
        seed_base = iteration_seed + 1000L)
      model = ranger::ranger(dependent.variable.name = target_col,
        data = train_df[, c(target_col, current), drop = FALSE],
        num.trees = rf_trees, mtry = tuned$selected_mtry,
        min.node.size = rf_min_node_size, replace = TRUE,
        importance = "permutation", write.forest = FALSE,
        seed = iteration_seed + 5000L)
      raw = model$variable.importance[current]
    } else {
      model = fit_reference_gbm(train_df, target_col, current,
        seed = iteration_seed + 5000L, n_trees = gbm_trees,
        interaction_depth = gbm_interaction_depth,
        shrinkage = gbm_shrinkage, min_obs_node = gbm_min_obs_node,
        bag_fraction = gbm_bag_fraction)
      raw = model$importance[current]
    }

    rel = normalized_positive_importance(raw, current)
    ranked = data.table::data.table(predictor = current,
      raw_importance = as.numeric(raw), relative_to_max = as.numeric(rel))
    data.table::setorder(ranked, relative_to_max, raw_importance, predictor)
    below = ranked[relative_to_max < threshold]
    remove = if (nrow(below) && length(current) > minimum) below$predictor[1] else NA_character_
    history[[iteration]] = ranked[, .(
      algorithm = method, model_id = model_id, fold_id = fold_id,
      held_out_wy = held_out_wy, iteration = as.integer(iteration),
      predictor, n_before = length(current),
      relative_to_max, raw_importance,
      removed_this_iteration = !is.na(remove) & predictor == remove,
      threshold = threshold, selection_note = "evaluated")]
    if (is.na(remove)) {
      return(list(selected = current,
        history = data.table::rbindlist(history)))
    }
    current = current[current != remove]
  }
  stop("Iterative pruning failed to converge at ", method, " / ", model_id,
    " / ", fold_id)
}

select_ret50_by_method_and_model = function(fold_selection, candidate_registry,
                                           years, cutoff = 0.50,
                                           min_predictors = 2L) {
  selection = data.table::as.data.table(fold_selection)
  candidate = data.table::as.data.table(candidate_registry)
  required = c("algorithm", "model_id", "held_out_wy", "predictor", "selected")
  if (!all(required %in% names(selection))) {
    stop("Development selection table is missing required columns.")
  }
  key_cols = required[1:4]
  if (anyDuplicated(selection[, ..key_cols])) {
    stop("Duplicate method/model/year/predictor selections.")
  }
  methods = c("RF", "GBM")
  all_models = unique(candidate$model_id)
  expected = data.table::rbindlist(lapply(methods, function(method) {
    z = data.table::copy(candidate)
    z[, algorithm := method]
    z
  }))
  full = expected[, .(held_out_wy = as.integer(years)),
    by = .(algorithm, model_id, predictor)]
  if (nrow(selection) != nrow(full) ||
      nrow(selection[!full, on = .(algorithm, model_id, held_out_wy, predictor)]) ||
      nrow(full[!selection, on = .(algorithm, model_id, held_out_wy, predictor)])) {
    stop("Development-stage selections lack complete fold/predictor coverage.")
  }
  if (anyNA(selection$selected)) stop("NA in selection results.")
  evidence = selection[, .(n_folds = .N, n_selected = sum(selected),
    retention_frequency = mean(selected)),
    by = .(algorithm, model_id, predictor)]
  if (any(evidence$n_folds != length(years))) stop("Wrong number of development folds.")
  evidence[, final_selected := retention_frequency >= cutoff]
  fixed = evidence[final_selected == TRUE]
  sizes = fixed[, .(n_predictors = .N), by = .(algorithm, model_id)]
  required_sizes = data.table::CJ(algorithm = methods, model_id = all_models)
  sizes = merge(required_sizes, sizes,
    by = c("algorithm", "model_id"), all.x = TRUE)
  sizes[is.na(n_predictors), n_predictors := 0L]
  max_available = candidate[, .(max_predictors = .N), by = model_id]
  sizes = merge(sizes, max_available, by = "model_id")
  sizes[, min_required := pmin(max_predictors, as.integer(min_predictors))]
  if (any(sizes$n_predictors < sizes$min_required)) {
    print(sizes[n_predictors < min_required])
    stop("RET50 leaves fewer than the minimum predictors. ",
      "No predictors are automatically added.")
  }
  data.table::setorder(evidence, algorithm, model_id, predictor)
  data.table::setorder(fixed, algorithm, model_id, predictor)
  list(evidence = evidence, fixed = fixed, sizes = sizes)
}
