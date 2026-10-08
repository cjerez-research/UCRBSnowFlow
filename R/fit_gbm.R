fit_reference_gbm <- function(train_df,
                              target_col,
                              predictors,
                              seed,
                              n_trees = 500L,
                              interaction_depth = 2L,
                              shrinkage = 0.02,
                              min_obs_node = 5L,
                              bag_fraction = 1) {
  set.seed(seed)
  fit <- gbm::gbm(
    formula = stats::reformulate(predictors, response = target_col),
    data = train_df[, c(target_col, predictors), drop = FALSE],
    distribution = "gaussian",
    n.trees = n_trees,
    interaction.depth = interaction_depth,
    shrinkage = shrinkage,
    n.minobsinnode = min_obs_node,
    bag.fraction = bag_fraction,
    train.fraction = 1,
    keep.data = FALSE,
    verbose = FALSE
  )

  ss <- summary(fit, n.trees = n_trees, plotit = FALSE)
  imp <- stats::setNames(rep(0, length(predictors)), predictors)
  if (nrow(ss)) {
    common <- intersect(as.character(ss$var), predictors)
    imp[common] <- ss$rel.inf[match(common, as.character(ss$var))]
  }

  list(fit = fit, importance = imp)
}

fit_one_gbm_member <- function(member_id,
                               train_df,
                               test_df,
                               target_col,
                               predictors,
                               seed_base,
                               n_trees,
                               interaction_depth,
                               shrinkage,
                               min_obs_node,
                               bag_fraction) {
  member_seed <- as.integer(seed_base + member_id)
  set.seed(member_seed)

  idx <- sample.int(nrow(train_df), nrow(train_df), replace = TRUE)
  boot <- train_df[idx, c(target_col, predictors), drop = FALSE]

  fit <- gbm::gbm(
    formula = stats::reformulate(predictors, response = target_col),
    data = boot,
    distribution = "gaussian",
    n.trees = n_trees,
    interaction.depth = interaction_depth,
    shrinkage = shrinkage,
    n.minobsinnode = min_obs_node,
    bag.fraction = bag_fraction,
    train.fraction = 1,
    keep.data = FALSE,
    verbose = FALSE
  )

  as.numeric(predict(
    fit,
    newdata = test_df[, predictors, drop = FALSE],
    n.trees = n_trees,
    type = "response"
  )[1])
}

fit_gbm_fold <- function(train_df,
                         test_df,
                         target_col,
                         predictors,
                         model_id,
                         fold_id,
                         held_out_wy,
                         fold_seed,
                         n_members = 500L,
                         n_trees = 500L,
                         interaction_depth = 2L,
                         shrinkage = 0.02,
                         min_obs_node = 5L,
                         bag_fraction = 1,
                         n_workers = 4L) {
  ref <- fit_reference_gbm(
    train_df = train_df,
    target_col = target_col,
    predictors = predictors,
    seed = fold_seed + 10000L,
    n_trees = n_trees,
    interaction_depth = interaction_depth,
    shrinkage = shrinkage,
    min_obs_node = min_obs_node,
    bag_fraction = bag_fraction
  )

  ids <- seq_len(n_members)
  seed_base <- fold_seed + 9000000L

  if (.Platform$OS.type == "unix" && n_workers > 1L) {
    members <- unlist(parallel::mclapply(
      ids,
      fit_one_gbm_member,
      train_df = train_df,
      test_df = test_df,
      target_col = target_col,
      predictors = predictors,
      seed_base = seed_base,
      n_trees = n_trees,
      interaction_depth = interaction_depth,
      shrinkage = shrinkage,
      min_obs_node = min_obs_node,
      bag_fraction = bag_fraction,
      mc.cores = n_workers,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    ), use.names = FALSE)
  } else {
    members <- vapply(
      ids,
      fit_one_gbm_member,
      numeric(1),
      train_df = train_df,
      test_df = test_df,
      target_col = target_col,
      predictors = predictors,
      seed_base = seed_base,
      n_trees = n_trees,
      interaction_depth = interaction_depth,
      shrinkage = shrinkage,
      min_obs_node = min_obs_node,
      bag_fraction = bag_fraction
    )
  }

  if (length(members) != n_members || any(!is.finite(members))) {
    stop("Invalid GBM member vector at ", model_id, " / ", fold_id, ".")
  }

  qs <- as.numeric(stats::quantile(
    members, c(.05, .25, .50, .75, .95), names = FALSE
  ))

  member_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    member_id = seq_len(n_members),
    source_model = "GBM",
    observed_maf = test_df[[target_col]][1],
    prediction_maf = members
  )

  summary_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    observed_maf = test_df[[target_col]][1],
    gbm_mean_maf = mean(members),
    gbm_median_maf = stats::median(members),
    gbm_q05_maf = qs[1],
    gbm_q25_maf = qs[2],
    gbm_q50_maf = qs[3],
    gbm_q75_maf = qs[4],
    gbm_q95_maf = qs[5],
    gbm_sd_maf = stats::sd(members),
    n_members = n_members,
    n_train_years = nrow(train_df),
    n_predictors = length(predictors),
    fold_seed = fold_seed
  )

  importance_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    predictor = predictors,
    relative_influence = as.numeric(ref$importance[predictors])
  )

  diagnostics_dt <- data.table::data.table(
    model_id = model_id,
    fold_id = fold_id,
    held_out_wy = held_out_wy,
    n_train_years = nrow(train_df),
    n_predictors = length(predictors),
    n_members = n_members,
    n_trees = n_trees,
    interaction_depth = interaction_depth,
    shrinkage = shrinkage,
    min_obs_node = min_obs_node,
    bag_fraction = bag_fraction,
    fold_seed = fold_seed
  )

  list(
    members = member_dt,
    summary = summary_dt,
    importance = importance_dt,
    diagnostics = diagnostics_dt
  )
}
