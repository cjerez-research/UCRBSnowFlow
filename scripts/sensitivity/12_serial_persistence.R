# SENSITIVITY 12 ===============================================================
# SERIAL PERSISTENCE AND BLOCKED-CV SENSITIVITY
#
# Part A:
#   * ACF lags 1-5 and Ljung-Box tests for:
#       - continuous SWE-flow departures,
#       - M0 final LOYO median errors,
#       - M2 final LOYO median errors.
#
# Part B:
#   * BLOCKED3 validation (exclude t-1, t, t+1 from training) for M0 and M2,
#     using the exact current ranger and bootstrap-GBM engines.
#   * Default mode is "auto": Part B runs only if lag-1 persistence is flagged.
#
# Override with environment variable:
#   SPS_BLOCKED_CV_MODE=always|auto|never
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from within the UCRBSnowFlow repository.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))
source(file.path(repo_root, "R", "model_registry.R"))
source(file.path(repo_root, "R", "cv_registry.R"))
source(file.path(repo_root, "R", "fit_rf.R"))
source(file.path(repo_root, "R", "fit_gbm.R"))
source(file.path(repo_root, "R", "build_ensemble.R"))

BLOCKED_CV_MODE <- tolower(Sys.getenv("SPS_BLOCKED_CV_MODE", unset = "auto"))
if (!BLOCKED_CV_MODE %in% c("auto", "always", "never")) {
  stop("SPS_BLOCKED_CV_MODE must be one of: auto, always, never.")
}

verification_file <- file.path(
  metric_dir, "08_verification",
  "08_foldwise_verification_and_skill.rds"
)
model_registry_file <- file.path(
  derived_dir, "03_model_registry", "03_model_registry.rds"
)

required_files <- c(analysis_input_file, verification_file, model_registry_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Sensitivity 12 missing input(s):\n  ",
       paste(missing_files, collapse = "\n  "))
}

metric_out <- file.path(metric_dir, "sensitivity", "12_serial_persistence")
figure_out <- file.path(figure_dir, "sensitivity", "12_serial_persistence")
audit_out <- file.path(audit_dir, "sensitivity", "12_serial_persistence")
checkpoint_out <- file.path(
  model_dir, "sensitivity", "12_serial_persistence", "BLOCKED3_checkpoints"
)
for (dd in c(metric_out, figure_out, audit_out, checkpoint_out)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)
foldwise <- as.data.table(readRDS(verification_file))
registry <- as.data.table(readRDS(model_registry_file))

if (!identical(as.integer(dat[[YEAR_COL]]), as.integer(ANALYSIS_YEARS))) {
  stop("Sensitivity 12 analysis input does not match configured years.")
}

acf_table <- function(year, x, series_name, lag_max = 5L) {
  z <- data.table(year = as.integer(year), x = as.numeric(x))
  z <- z[is.finite(x)]
  setorder(z, year)
  if (nrow(z) < lag_max + 3L) return(data.table())
  if (!all(diff(z$year) == 1L)) {
    warning("Year gaps detected in series: ", series_name)
  }

  a <- stats::acf(z$x, lag.max = lag_max, plot = FALSE, na.action = na.pass)
  bound <- 1.96 / sqrt(nrow(z))
  data.table(
    series = series_name,
    lag = seq_len(lag_max),
    acf = as.numeric(a$acf[-1]),
    approx_95_bound = bound,
    outside_approx_95 = abs(as.numeric(a$acf[-1])) > bound,
    n = nrow(z)
  )
}

ljung_table <- function(year, x, series_name, lags = c(1L, 2L, 3L, 5L)) {
  z <- data.table(year = as.integer(year), x = as.numeric(x))
  z <- z[is.finite(x)]
  setorder(z, year)

  rbindlist(lapply(lags[lags < nrow(z)], function(L) {
    bt <- stats::Box.test(z$x, lag = L, type = "Ljung-Box", fitdf = 0)
    data.table(
      series = series_name,
      lag = L,
      statistic = unname(bt$statistic),
      df = unname(bt$parameter),
      p_value = bt$p.value,
      n = nrow(z)
    )
  }))
}

calc_kge <- function(sim, obs) {
  ok <- is.finite(sim) & is.finite(obs)
  sim <- sim[ok]; obs <- obs[ok]
  if (length(sim) < 3L || stats::sd(sim) == 0 ||
      stats::sd(obs) == 0 || mean(obs) == 0) return(NA_real_)
  r <- stats::cor(sim, obs)
  alpha <- stats::sd(sim) / stats::sd(obs)
  beta <- mean(sim) / mean(obs)
  1 - sqrt((r - 1)^2 + (alpha - 1)^2 + (beta - 1)^2)
}

calc_nse <- function(sim, obs) {
  ok <- is.finite(sim) & is.finite(obs)
  sim <- sim[ok]; obs <- obs[ok]
  denom <- sum((obs - mean(obs))^2)
  if (!length(sim) || denom <= 0) return(NA_real_)
  1 - sum((sim - obs)^2) / denom
}

calc_metrics <- function(dt, validation_label) {
  full <- copy(dt)
  full[, year_group := "Full period"]
  z <- rbindlist(list(full, dt), use.names = TRUE)

  z[, {
    err <- prediction_maf - observed_maf
    r <- stats::cor(prediction_maf, observed_maf)
    .(
      validation = validation_label,
      n = .N,
      RMSE = sqrt(mean(err^2)),
      MAE = mean(abs(err)),
      Bias = mean(err),
      R2 = r^2,
      NSE = calc_nse(prediction_maf, observed_maf),
      KGE = calc_kge(prediction_maf, observed_maf)
    )
  }, by = .(model_id, year_group)]
}

# Canonical year groups.
swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))
year_type <- dat[, .(
  held_out_wy = as.integer(get(YEAR_COL)),
  year_group = sps_year_type(
    SWE_Ap1st, get(TARGET_COL),
    swe_median = swe_thr,
    flow_median = flow_thr
  )
)]

# Continuous SWE-flow departure.
lm_swe <- stats::lm(
  stats::reformulate("SWE_Ap1st", response = TARGET_COL),
  data = dat
)
swe_departure <- data.table(
  held_out_wy = dat[[YEAR_COL]],
  value = dat[[TARGET_COL]] - as.numeric(stats::predict(lm_swe))
)

# Current final LOYO errors from the 50/50 RF+GBM verification.
loyo_points <- foldwise[
  model_id %in% c("M0", "M2"),
  .(
    held_out_wy,
    model_id,
    observed_maf,
    prediction_maf = ensemble_median_maf,
    n_rf_members,
    n_gbm_members
  )
]
loyo_points <- merge(
  loyo_points, year_type,
  by = "held_out_wy", all.x = TRUE, sort = FALSE
)
loyo_points[, error_maf := prediction_maf - observed_maf]

if (loyo_points[
  n_rf_members != RF_N_TREES | n_gbm_members != GBM_N_MEMBERS,
  .N
] != 0L) {
  stop("Current final LOYO verification is not the configured 50/50 RF+GBM ensemble.")
}

series_list <- list(
  "Continuous SWE-flow departure" = swe_departure[, .(held_out_wy, value)],
  "M0 LOYO median error" = loyo_points[
    model_id == "M0", .(held_out_wy, value = error_maf)
  ],
  "M2 LOYO median error" = loyo_points[
    model_id == "M2", .(held_out_wy, value = error_maf)
  ]
)

acf_results <- rbindlist(lapply(names(series_list), function(nm) {
  x <- series_list[[nm]]
  acf_table(x$held_out_wy, x$value, nm, lag_max = 5L)
}))
ljung_results <- rbindlist(lapply(names(series_list), function(nm) {
  x <- series_list[[nm]]
  ljung_table(x$held_out_wy, x$value, nm)
}))

lag1_acf_flag <- acf_results[lag == 1L, any(outside_approx_95)]
lag1_lb_flag <- ljung_results[lag == 1L, any(p_value < 0.05)]
blocked_warranted <- isTRUE(lag1_acf_flag) || isTRUE(lag1_lb_flag)

run_blocked <- switch(
  BLOCKED_CV_MODE,
  always = TRUE,
  never = FALSE,
  auto = blocked_warranted
)

trigger <- data.table(
  blocked_cv_mode = BLOCKED_CV_MODE,
  lag1_acf_flag = lag1_acf_flag,
  lag1_ljung_box_flag = lag1_lb_flag,
  blocked_warranted = blocked_warranted,
  blocked_cv_run = run_blocked
)

fwrite(acf_results, file.path(metric_out, "12_ACF_lags1to5.csv"))
fwrite(ljung_results, file.path(metric_out, "12_LjungBox_serial_dependence.csv"))
fwrite(trigger, file.path(audit_out, "12_BLOCKED3_trigger.csv"))

p_acf <- ggplot(acf_results, aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_segment(aes(xend = lag, y = 0, yend = acf), linewidth = 0.6) +
  geom_point(size = 2.2) +
  geom_hline(aes(yintercept = approx_95_bound),
             linetype = 2, linewidth = 0.3, color = "grey45") +
  geom_hline(aes(yintercept = -approx_95_bound),
             linetype = 2, linewidth = 0.3, color = "grey45") +
  facet_wrap(~series, ncol = 1) +
  scale_x_continuous(breaks = 1:5) +
  labs(x = "Lag (years)", y = "Autocorrelation") +
  sps_theme(11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(figure_out, "12_ACF_SWEdeparture_M0_M2_errors.png"),
  p_acf, width = 7.0, height = 6.5, units = "in",
  dpi = 600, bg = "white"
)

loyo_skill <- calc_metrics(
  loyo_points[, .(
    model_id, held_out_wy, observed_maf, prediction_maf, year_group
  )],
  "LOYO"
)
fwrite(loyo_skill, file.path(metric_out, "12_LOYO_M0_M2_metrics.csv"))

blocked_members <- NULL
blocked_summary <- NULL
blocked_skill <- NULL
comparison <- NULL

if (run_blocked) {
  suppressPackageStartupMessages({
    library(ranger)
    library(gbm)
  })

  cv <- build_cv_registry(
    years = ANALYSIS_YEARS,
    scheme = "BLOCKED3",
    base_seed = BASE_SEED
  )
  fold_registry <- cv$registry
  membership <- cv$membership
  fwrite(fold_registry, file.path(audit_out, "12_BLOCKED3_fold_registry.csv"))
  fwrite(membership, file.path(audit_out, "12_BLOCKED3_membership.csv"))

  block_models <- c("M0", "M2")
  rf_all <- list()
  gbm_all <- list()
  kk <- 0L

  for (model_id in block_models) {
    predictors <- predictors_for_model(registry, model_id)
    model_index <- match(model_id, MODEL_IDS)

    cat("\nBLOCKED3 ", model_id, " | predictors: ",
        paste(predictors, collapse = ", "), "\n", sep = "")

    for (ii in seq_len(nrow(fold_registry))) {
      fold_id <- fold_registry$fold_id[ii]
      held_out_wy <- fold_registry$held_out_wy[ii]
      train_years <- membership[
        fold_id == fold_registry$fold_id[ii] & role == "TRAIN",
        target_wy
      ]
      test_years <- membership[
        fold_id == fold_registry$fold_id[ii] & role == "TEST",
        target_wy
      ]

      if (length(test_years) != 1L ||
          !identical(as.integer(test_years), as.integer(held_out_wy))) {
        stop("Invalid BLOCKED3 TEST membership at ", fold_id, ".")
      }

      train_dt <- dat[get(YEAR_COL) %in% train_years]
      test_dt <- dat[get(YEAR_COL) == held_out_wy]
      model_seed <- as.integer(
        fold_registry$fold_seed[ii] + model_index * 10000000L
      )

      checkpoint <- file.path(
        checkpoint_out, sprintf("%s_%s.rds", model_id, fold_id)
      )

      if (file.exists(checkpoint)) {
        fit <- readRDS(checkpoint)
      } else {
        rf_fit <- fit_rf_fold(
          train_df = as.data.frame(train_dt),
          test_df = as.data.frame(test_dt),
          target_col = TARGET_COL,
          predictors = predictors,
          model_id = model_id,
          fold_id = fold_id,
          held_out_wy = held_out_wy,
          fold_seed = model_seed,
          n_trees = RF_N_TREES,
          tuning_trees = RF_TUNING_TREES,
          min_node_size = RF_MIN_NODE_SIZE
        )
        gbm_fit <- fit_gbm_fold(
          train_df = as.data.frame(train_dt),
          test_df = as.data.frame(test_dt),
          target_col = TARGET_COL,
          predictors = predictors,
          model_id = model_id,
          fold_id = fold_id,
          held_out_wy = held_out_wy,
          fold_seed = model_seed,
          n_members = GBM_N_MEMBERS,
          n_trees = GBM_N_TREES,
          interaction_depth = GBM_INTERACTION_DEPTH,
          shrinkage = GBM_SHRINKAGE,
          min_obs_node = GBM_MIN_OBS_NODE,
          bag_fraction = GBM_BAG_FRACTION,
          n_workers = GBM_N_WORKERS
        )
        fit <- list(rf = rf_fit$members, gbm = gbm_fit$members)
        saveRDS(fit, checkpoint)
      }

      kk <- kk + 1L
      rf_all[[kk]] <- fit$rf
      gbm_all[[kk]] <- fit$gbm

      if (ii %% 10L == 0L || ii == nrow(fold_registry)) {
        cat("  completed ", ii, "/", nrow(fold_registry), " folds\n", sep = "")
      }
    }
  }

  rf_members <- rbindlist(rf_all)
  gbm_members <- rbindlist(gbm_all)
  ens <- build_equal_weight_ensemble(
    rf_members, gbm_members,
    expected_rf_members = RF_N_TREES,
    expected_gbm_members = GBM_N_MEMBERS
  )

  blocked_members <- ens$members
  blocked_summary <- ens$summary
  blocked_points <- merge(
    blocked_summary[
      , .(
        model_id, held_out_wy, observed_maf,
        prediction_maf = ensemble_median_maf,
        n_rf_members, n_gbm_members
      )
    ],
    year_type,
    by = "held_out_wy", all.x = TRUE, sort = FALSE
  )

  blocked_skill <- calc_metrics(
    blocked_points[, .(
      model_id, held_out_wy, observed_maf, prediction_maf, year_group
    )],
    "BLOCKED3"
  )
  comparison <- rbindlist(list(loyo_skill, blocked_skill), use.names = TRUE)

  saveRDS(
    blocked_members,
    file.path(metric_out, "12_BLOCKED3_M0_M2_1000member_ensemble.rds")
  )
  fwrite(
    blocked_summary,
    file.path(metric_out, "12_BLOCKED3_M0_M2_summary.csv")
  )
  fwrite(
    blocked_skill,
    file.path(metric_out, "12_BLOCKED3_M0_M2_metrics.csv")
  )
  fwrite(
    comparison,
    file.path(metric_out, "12_LOYO_vs_BLOCKED3_metrics.csv")
  )

  plot_dat <- comparison[
    year_group == "Full period",
    .(model_id, validation, RMSE, R2, NSE, KGE)
  ]
  plot_long <- melt(
    plot_dat,
    id.vars = c("model_id", "validation"),
    variable.name = "metric", value.name = "value"
  )

  p_cv <- ggplot(
    plot_long,
    aes(x = model_id, y = value, shape = validation, group = validation)
  ) +
    geom_point(size = 3, position = position_dodge(width = 0.25)) +
    facet_wrap(~metric, scales = "free_y", nrow = 1) +
    labs(x = "Model configuration", y = NULL, shape = "Validation") +
    sps_theme(11)

  ggsave(
    file.path(figure_out, "12_LOYO_vs_BLOCKED3_M0_M2_skill.png"),
    p_cv, width = 8.0, height = 3.4, units = "in",
    dpi = 600, bg = "white"
  )
}

settings <- data.table(
  setting = c(
    "analysis_period",
    "blocked_cv_mode",
    "blocked_trigger_rule",
    "blocked_scheme",
    "models_tested",
    "RF_members",
    "GBM_members",
    "ensemble_weighting"
  ),
  value = c(
    paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
    BLOCKED_CV_MODE,
    "run in auto mode if any lag-1 ACF exceeds +/-1.96/sqrt(n) or lag-1 Ljung-Box p<0.05",
    "BLOCKED3 excludes t-1, t, t+1; edge years exclude available neighbors only",
    "M0;M2",
    as.character(RF_N_TREES),
    as.character(GBM_N_MEMBERS),
    "500 RF + 500 GBM members per held-out case"
  )
)
fwrite(settings, file.path(audit_out, "12_settings.csv"))
writeLines(capture.output(sessionInfo()), file.path(audit_out, "12_sessionInfo.txt"))

cat("\nSensitivity 12 Part A completed.\n")
print(acf_results)
cat("\nLjung-Box results:\n")
print(ljung_results)
cat("\nBLOCKED3 trigger:\n")
print(trigger)
if (!run_blocked) {
  cat("\nBLOCKED3 was not run under mode '", BLOCKED_CV_MODE,
      "'. Use SPS_BLOCKED_CV_MODE=always to force it.\n", sep = "")
} else {
  cat("\nLOYO versus BLOCKED3 metrics:\n")
  print(comparison)
}
