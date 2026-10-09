# VERIFICATION 08 ===============================================================
# FINAL M0-M5 LOYO VERIFICATION FOR THE 50/50 RF + GBM ENSEMBLE
#
# Primary deterministic point forecast:
#   ensemble median.
#
# Probabilistic reference:
#   strict fold-specific LOYO climatology consisting only of the TRAIN-year
#   observed Apr-Jul flows (76 members for WY1950-2026 LOYO).
#
# Tercile thresholds:
#   q33 and q67 recomputed from the same TRAIN years within each fold, using
#   quantile type 8. No held-out observation enters the climatology or
#   category thresholds.
#
# Outputs include:
#   - foldwise absolute verification and skill vs LOYO climatology;
#   - deterministic metrics by M0-M5;
#   - probabilistic skill by M0-M5;
#   - ensemble-mean deterministic sensitivity;
#   - explicit planned model contrasts for the manuscript hierarchy.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages(library(data.table))

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")

ensemble_file <- file.path(
  forecast_dir, "07_RF_GBM_ensemble",
  "07_RF_GBM_ensemble_1000members.rds"
)
membership_file <- file.path(
  derived_dir, "04_LOYO_registry",
  "04_LOYO_membership.rds"
)
model_registry_file <- file.path(
  derived_dir, "03_model_registry",
  "03_model_registry.rds"
)

required_files <- c(
  analysis_input_file,
  ensemble_file,
  membership_file,
  model_registry_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required input(s):\n  ", paste(missing_files, collapse = "\n  "))
}

members <- as.data.table(readRDS(ensemble_file))
membership <- as.data.table(readRDS(membership_file))
analysis <- as.data.table(readRDS(analysis_input_file))
model_registry <- as.data.table(readRDS(model_registry_file))

analysis <- analysis[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(analysis, YEAR_COL)

Q33_PROB <- 1 / 3
Q67_PROB <- 2 / 3
QUANTILE_TYPE <- 8L
ZERO_TOL <- 1e-14

metric_out <- file.path(metric_dir, "08_verification")
audit_out <- file.path(audit_dir, "08_verification")
dir.create(metric_out, recursive = TRUE, showWarnings = FALSE)
dir.create(audit_out, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

crps_ensemble <- function(observed, ensemble) {
  ensemble <- ensemble[is.finite(ensemble)]
  m <- length(ensemble)
  if (!is.finite(observed) || m < 1L) return(NA_real_)

  term1 <- mean(abs(ensemble - observed))
  if (m == 1L) return(term1)

  xs <- sort(ensemble)
  pair_sum <- sum((2 * seq_len(m) - m - 1) * xs)
  mean_pairwise_abs <- (2 * pair_sum) / (m^2)

  term1 - 0.5 * mean_pairwise_abs
}

pit_ensemble <- function(observed, ensemble) {
  ensemble <- ensemble[is.finite(ensemble)]
  if (!is.finite(observed) || !length(ensemble)) return(NA_real_)

  less <- sum(ensemble < observed)
  equal <- sum(ensemble == observed)
  (less + 0.5 * equal) / length(ensemble)
}

flow_category <- function(x, q33, q67) {
  if (!is.finite(x) || !is.finite(q33) || !is.finite(q67) || q33 > q67) {
    return(NA_integer_)
  }
  if (x <= q33) return(1L)
  if (x >= q67) return(3L)
  2L
}

rps_tercile <- function(observed, ensemble, q33, q67) {
  ensemble <- ensemble[is.finite(ensemble)]
  if (!length(ensemble)) return(NA_real_)

  obs_cat <- flow_category(observed, q33, q67)
  if (!is.finite(obs_cat)) return(NA_real_)

  member_cat <- vapply(
    ensemble, flow_category, integer(1),
    q33 = q33, q67 = q67
  )
  probs <- tabulate(member_cat, nbins = 3L) / length(member_cat)
  obs_probs <- rep(0, 3L)
  obs_probs[obs_cat] <- 1

  fcst_cum <- cumsum(probs)[1:2]
  obs_cum <- cumsum(obs_probs)[1:2]
  sum((fcst_cum - obs_cum)^2)
}

calc_kge2009 <- function(sim, obs) {
  ok <- is.finite(sim) & is.finite(obs)
  sim <- sim[ok]
  obs <- obs[ok]

  if (length(sim) < 3L ||
      stats::sd(sim) == 0 ||
      stats::sd(obs) == 0 ||
      mean(obs) == 0) {
    return(NA_real_)
  }

  r <- stats::cor(sim, obs)
  alpha <- stats::sd(sim) / stats::sd(obs)
  beta <- mean(sim) / mean(obs)

  1 - sqrt((r - 1)^2 + (alpha - 1)^2 + (beta - 1)^2)
}

calc_nse <- function(sim, obs) {
  ok <- is.finite(sim) & is.finite(obs)
  sim <- sim[ok]
  obs <- obs[ok]

  denom <- sum((obs - mean(obs))^2)
  if (!length(sim) || denom <= 0) return(NA_real_)

  1 - sum((sim - obs)^2) / denom
}

safe_skill <- function(score, reference) {
  if (!is.finite(score) || !is.finite(reference) || reference <= ZERO_TOL) {
    return(NA_real_)
  }
  1 - score / reference
}

# -----------------------------------------------------------------------------
# Input QC
# -----------------------------------------------------------------------------

member_required <- c(
  "model_id", "fold_id", "held_out_wy", "source_model",
  "observed_maf", "prediction_maf", "ensemble_member_id"
)
membership_required <- c("fold_id", "held_out_wy", "target_wy", "role")
analysis_required <- c(YEAR_COL, TARGET_COL)

for (z in list(
  list(x = members, req = member_required, label = "ensemble members"),
  list(x = membership, req = membership_required, label = "LOYO membership"),
  list(x = analysis, req = analysis_required, label = "analysis input")
)) {
  miss <- setdiff(z$req, names(z$x))
  if (length(miss)) {
    stop(z$label, " missing columns: ", paste(miss, collapse = ", "))
  }
}

if (!identical(as.integer(analysis[[YEAR_COL]]), as.integer(ANALYSIS_YEARS))) {
  stop("Analysis input does not contain exact configured years.")
}

if (any(!is.finite(members$prediction_maf)) ||
    any(!is.finite(members$observed_maf))) {
  stop("Non-finite values in final ensemble members.")
}

# -----------------------------------------------------------------------------
# Strict LOYO climatology + fold-specific terciles
# -----------------------------------------------------------------------------

target_lookup <- analysis[, .(
  target_wy = as.integer(get(YEAR_COL)),
  observed_maf = as.numeric(get(TARGET_COL))
)]

fold_ids <- unique(membership$fold_id)

climatology_reference <- rbindlist(lapply(fold_ids, function(fold_key) {
  mm <- membership[membership[["fold_id"]] == fold_key]
  held <- unique(mm$held_out_wy)
  if (length(held) != 1L) {
    stop("Held-out WY is not unique for ", fold_key, ".")
  }

  train_years <- mm[role == "TRAIN", target_wy]
  if (length(train_years) != N_ANALYSIS_YEARS - 1L) {
    stop("Unexpected TRAIN count for ", fold_key, ".")
  }

  train_flow <- target_lookup[target_wy %in% train_years, observed_maf]
  obs <- target_lookup[target_wy == held, observed_maf]

  if (length(obs) != 1L ||
      length(train_flow) != N_ANALYSIS_YEARS - 1L ||
      any(!is.finite(c(obs, train_flow)))) {
    stop("Invalid climatology inputs for ", fold_key, ".")
  }

  q33 <- as.numeric(stats::quantile(
    train_flow, Q33_PROB, names = FALSE, type = QUANTILE_TYPE
  ))
  q67 <- as.numeric(stats::quantile(
    train_flow, Q67_PROB, names = FALSE, type = QUANTILE_TYPE
  ))

  q <- as.numeric(stats::quantile(
    train_flow,
    probs = c(.05, .25, .50, .75, .95),
    names = FALSE,
    type = QUANTILE_TYPE
  ))

  clim_mse <- mean((train_flow - obs)^2)

  data.table(
    fold_id = fold_key,
    held_out_wy = as.integer(held),
    observed_maf = obs,
    n_train_years = length(train_flow),
    q33_maf = q33,
    q67_maf = q67,
    climatology_mean_maf = mean(train_flow),
    climatology_median_maf = stats::median(train_flow),
    climatology_q05_maf = q[1],
    climatology_q25_maf = q[2],
    climatology_q50_maf = q[3],
    climatology_q75_maf = q[4],
    climatology_q95_maf = q[5],
    climatology_spread_sd_maf = stats::sd(train_flow),
    climatology_iqr_maf = stats::IQR(train_flow, type = QUANTILE_TYPE),
    climatology_crps_maf = crps_ensemble(obs, train_flow),
    climatology_rps = rps_tercile(obs, train_flow, q33, q67),
    climatology_ensemble_mse_maf2 = clim_mse,
    climatology_ensemble_rmse_maf = sqrt(clim_mse),
    climatology_pit = pit_ensemble(obs, train_flow),
    climatology_covered_50 = obs >= q[2] && obs <= q[4],
    climatology_covered_90 = obs >= q[1] && obs <= q[5],
    observed_tercile = flow_category(obs, q33, q67)
  )
}))

setorder(climatology_reference, held_out_wy)

# -----------------------------------------------------------------------------
# Foldwise M0-M5 verification
# -----------------------------------------------------------------------------

members_with_ref <- merge(
  members,
  climatology_reference[, .(
    fold_id, held_out_wy,
    q33_maf, q67_maf
  )],
  by = c("fold_id", "held_out_wy"),
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(members_with_ref$q33_maf) || anyNA(members_with_ref$q67_maf)) {
  stop("At least one ensemble case could not be assigned LOYO tercile thresholds.")
}

foldwise <- members_with_ref[, {
  obs_unique <- unique(observed_maf)
  q33_unique <- unique(q33_maf)
  q67_unique <- unique(q67_maf)

  if (length(obs_unique) != 1L ||
      length(q33_unique) != 1L ||
      length(q67_unique) != 1L) {
    stop("Non-unique observation or tercile threshold within model/fold.")
  }

  obs <- obs_unique[1]
  q33 <- q33_unique[1]
  q67 <- q67_unique[1]
  ens <- prediction_maf

  qs <- as.numeric(stats::quantile(
    ens,
    probs = c(.05, .25, .50, .75, .95),
    names = FALSE,
    type = QUANTILE_TYPE
  ))

  ens_mean <- mean(ens)
  ens_median <- stats::median(ens)
  ens_mse <- mean((ens - obs)^2)

  .(
    observed_maf = obs,
    n_members = .N,
    n_rf_members = sum(source_model == "RF"),
    n_gbm_members = sum(source_model == "GBM"),
    ensemble_mean_maf = ens_mean,
    ensemble_median_maf = ens_median,
    error_mean_maf = ens_mean - obs,
    error_median_maf = ens_median - obs,
    absolute_error_mean_maf = abs(ens_mean - obs),
    absolute_error_median_maf = abs(ens_median - obs),
    squared_error_mean_maf2 = (ens_mean - obs)^2,
    squared_error_median_maf2 = (ens_median - obs)^2,
    ensemble_mse_maf2 = ens_mse,
    ensemble_rmse_maf = sqrt(ens_mse),
    spread_sd_maf = stats::sd(ens),
    iqr_maf = stats::IQR(ens, type = QUANTILE_TYPE),
    q05_maf = qs[1],
    q25_maf = qs[2],
    q50_maf = qs[3],
    q75_maf = qs[4],
    q95_maf = qs[5],
    covered_50 = obs >= qs[2] && obs <= qs[4],
    covered_90 = obs >= qs[1] && obs <= qs[5],
    pit = pit_ensemble(obs, ens),
    crps_maf = crps_ensemble(obs, ens),
    rps = rps_tercile(obs, ens, q33, q67),
    observed_tercile = flow_category(obs, q33, q67),
    q33_maf = q33,
    q67_maf = q67
  )
}, by = .(model_id, fold_id, held_out_wy)]

foldwise <- merge(
  foldwise,
  climatology_reference,
  by = c("fold_id", "held_out_wy", "observed_maf"),
  all.x = TRUE,
  sort = FALSE
)

foldwise[, crpss_vs_climatology := mapply(
  safe_skill, crps_maf, climatology_crps_maf
)]
foldwise[, rpss_vs_climatology := mapply(
  safe_skill, rps, climatology_rps
)]
foldwise[, msss_vs_climatology := mapply(
  safe_skill, ensemble_mse_maf2, climatology_ensemble_mse_maf2
)]

setorder(foldwise, model_id, held_out_wy)

# -----------------------------------------------------------------------------
# Deterministic performance across held-out years
# -----------------------------------------------------------------------------

calc_deterministic <- function(dt, prediction_col, label) {
  clim_rmse <- sqrt(mean(
    (dt$climatology_median_maf - dt$observed_maf)^2
  ))

  dt[, {
    obs <- observed_maf
    sim <- get(prediction_col)
    err <- sim - obs

    r <- stats::cor(sim, obs)
    rmse <- sqrt(mean(err^2))

    .(
      point_forecast = label,
      n_years = .N,
      bias_maf = mean(err),
      relative_bias_percent = 100 * sum(err) / sum(obs),
      mae_maf = mean(abs(err)),
      rmse_maf = rmse,
      pearson_r = r,
      r_squared = r^2,
      nse = calc_nse(sim, obs),
      kge = calc_kge2009(sim, obs),
      forecast_mean_maf = mean(sim),
      forecast_sd_maf = stats::sd(sim),
      observed_mean_maf = mean(obs),
      observed_sd_maf = stats::sd(obs),
      loyo_climatology_rmse_maf = clim_rmse,
      rmse_skill_vs_loyo_climatology = 1 - rmse / clim_rmse
    )
  }, by = model_id]
}

deterministic_median <- calc_deterministic(
  foldwise, "ensemble_median_maf", "ensemble_median"
)
deterministic_mean <- calc_deterministic(
  foldwise, "ensemble_mean_maf", "ensemble_mean"
)

setorder(deterministic_median, model_id)
setorder(deterministic_mean, model_id)

# -----------------------------------------------------------------------------
# Probabilistic performance across held-out years
# -----------------------------------------------------------------------------

probabilistic_summary <- foldwise[, .(
  n_years = .N,
  mean_crps_maf = mean(crps_maf),
  mean_climatology_crps_maf = mean(climatology_crps_maf),
  crpss_aggregate = 1 - mean(crps_maf) / mean(climatology_crps_maf),
  mean_foldwise_crpss = mean(crpss_vs_climatology),
  median_foldwise_crpss = stats::median(crpss_vs_climatology),
  fraction_crpss_positive = mean(crpss_vs_climatology > 0),
  mean_rps = mean(rps),
  mean_climatology_rps = mean(climatology_rps),
  rpss_aggregate = 1 - mean(rps) / mean(climatology_rps),
  mean_foldwise_rpss = mean(rpss_vs_climatology),
  median_foldwise_rpss = stats::median(rpss_vs_climatology),
  fraction_rpss_positive = mean(rpss_vs_climatology > 0),
  msss_aggregate = 1 - mean(ensemble_mse_maf2) /
    mean(climatology_ensemble_mse_maf2),
  mean_foldwise_msss = mean(msss_vs_climatology),
  median_foldwise_msss = stats::median(msss_vs_climatology),
  coverage_50 = mean(covered_50),
  coverage_90 = mean(covered_90),
  mean_spread_sd_maf = mean(spread_sd_maf),
  mean_iqr_maf = mean(iqr_maf),
  pit_mean = mean(pit),
  pit_variance = stats::var(pit)
), by = model_id]

setorder(probabilistic_summary, model_id)

# -----------------------------------------------------------------------------
# Planned model contrasts
# -----------------------------------------------------------------------------

metric_table <- merge(
  deterministic_median[, .(
    model_id, r_squared, nse, kge, rmse_maf,
    rmse_skill_vs_loyo_climatology
  )],
  probabilistic_summary[, .(
    model_id, crpss_aggregate, rpss_aggregate, msss_aggregate,
    coverage_50, coverage_90
  )],
  by = "model_id",
  all = TRUE,
  sort = FALSE
)

contrasts <- data.table(
  contrast = c(
    "M1 - M0",
    "M2 - M1",
    "M3 - M2",
    "M4 - M2",
    "M5 - M3",
    "M5 - M4"
  ),
  numerator = c("M1", "M2", "M3", "M4", "M5", "M5"),
  denominator = c("M0", "M1", "M2", "M2", "M3", "M4"),
  interpretation = c(
    "Add antecedent September PDSI to SWE",
    "Add April-June precipitation to SWE + antecedent PDSI",
    "Add April-June Tmin/Tmax to M2",
    "Replace SWE/PDSI branch with Oct-Mar precipitation/SPI12 at matched spring-precipitation complexity",
    "Replace SWE/PDSI branch with Oct-Mar precipitation/SPI12 at matched temperature-inclusive complexity",
    "Add April-June Tmin/Tmax to precipitation-substitution branch"
  )
)

contrast_metrics <- rbindlist(lapply(seq_len(nrow(contrasts)), function(i) {
  a <- metric_table[model_id == contrasts$numerator[i]]
  b <- metric_table[model_id == contrasts$denominator[i]]

  if (nrow(a) != 1L || nrow(b) != 1L) {
    stop("Could not resolve model contrast ", contrasts$contrast[i], ".")
  }

  data.table(
    contrast = contrasts$contrast[i],
    numerator = contrasts$numerator[i],
    denominator = contrasts$denominator[i],
    interpretation = contrasts$interpretation[i],
    delta_r_squared = a$r_squared - b$r_squared,
    delta_nse = a$nse - b$nse,
    delta_kge = a$kge - b$kge,
    rmse_reduction_maf = b$rmse_maf - a$rmse_maf,
    delta_rmse_skill = a$rmse_skill_vs_loyo_climatology -
      b$rmse_skill_vs_loyo_climatology,
    delta_crpss = a$crpss_aggregate - b$crpss_aggregate,
    delta_rpss = a$rpss_aggregate - b$rpss_aggregate,
    delta_msss = a$msss_aggregate - b$msss_aggregate,
    delta_coverage_50 = a$coverage_50 - b$coverage_50,
    delta_coverage_90 = a$coverage_90 - b$coverage_90
  )
}))

# -----------------------------------------------------------------------------
# Hard QC
# -----------------------------------------------------------------------------

expected_cases <- length(MODEL_IDS) * N_ANALYSIS_YEARS

obs_check <- merge(
  unique(foldwise[, .(held_out_wy, observed_from_forecast = observed_maf)]),
  target_lookup,
  by.x = "held_out_wy",
  by.y = "target_wy",
  all = TRUE
)

qc <- data.table(
  check = c(
    "foldwise_cases",
    "unique_model_fold_cases",
    "1000_members_per_case",
    "500_RF_members_per_case",
    "500_GBM_members_per_case",
    "model_coverage",
    "year_coverage",
    "strict_climatology_fold_count",
    "76_training_years_per_fold",
    "finite_foldwise_CRPS",
    "finite_foldwise_RPS",
    "finite_foldwise_CRPSS",
    "finite_foldwise_RPSS",
    "finite_foldwise_MSSS",
    "forecast_observations_match_analysis",
    "six_deterministic_metric_rows",
    "six_probabilistic_metric_rows"
  ),
  expected = c(
    expected_cases, expected_cases,
    rep(0L, 3),
    length(MODEL_IDS), N_ANALYSIS_YEARS,
    N_ANALYSIS_YEARS, 0L,
    rep(0L, 5),
    0L,
    length(MODEL_IDS), length(MODEL_IDS)
  ),
  actual = c(
    nrow(foldwise),
    uniqueN(foldwise, by = c("model_id", "fold_id", "held_out_wy")),
    foldwise[n_members != 1000L, .N],
    foldwise[n_rf_members != 500L, .N],
    foldwise[n_gbm_members != 500L, .N],
    uniqueN(foldwise$model_id),
    uniqueN(foldwise$held_out_wy),
    nrow(climatology_reference),
    climatology_reference[n_train_years != N_ANALYSIS_YEARS - 1L, .N],
    foldwise[!is.finite(crps_maf), .N],
    foldwise[!is.finite(rps), .N],
    foldwise[!is.finite(crpss_vs_climatology), .N],
    foldwise[!is.finite(rpss_vs_climatology), .N],
    foldwise[!is.finite(msss_vs_climatology), .N],
    obs_check[
      !is.finite(observed_from_forecast) |
      !is.finite(observed_maf) |
      abs(observed_from_forecast - observed_maf) > 1e-10,
      .N
    ],
    nrow(deterministic_median),
    nrow(probabilistic_summary)
  )
)
qc[, pass := expected == actual]

if (any(!qc$pass)) {
  print(qc)
  stop("Final M0-M5 verification failed hard QC.")
}

# -----------------------------------------------------------------------------
# Save
# -----------------------------------------------------------------------------

saveRDS(
  foldwise,
  file.path(metric_out, "08_foldwise_verification_and_skill.rds")
)
fwrite(
  foldwise,
  file.path(metric_out, "08_foldwise_verification_and_skill.csv")
)
fwrite(
  climatology_reference,
  file.path(metric_out, "08_strict_LOYO_climatology_by_fold.csv")
)
fwrite(
  deterministic_median,
  file.path(metric_out, "08_deterministic_metrics_ensemble_median.csv")
)
fwrite(
  deterministic_mean,
  file.path(metric_out, "08_deterministic_metrics_ensemble_mean_sensitivity.csv")
)
fwrite(
  probabilistic_summary,
  file.path(metric_out, "08_probabilistic_skill_summary.csv")
)
fwrite(
  contrast_metrics,
  file.path(metric_out, "08_planned_model_contrasts.csv")
)
fwrite(
  qc,
  file.path(audit_out, "08_verification_hard_QC.csv")
)

settings <- data.table(
  setting = c(
    "analysis_period",
    "primary_forecast_system",
    "primary_point_forecast",
    "deterministic_metrics",
    "R_squared_definition",
    "KGE_definition",
    "probabilistic_metrics",
    "climatology_definition",
    "climatology_members_per_fold",
    "tercile_threshold_rule",
    "quantile_type",
    "aggregate_CRPSS_definition",
    "aggregate_RPSS_definition",
    "RMSE_skill_definition",
    "ensemble_uncertainty_language"
  ),
  value = c(
    paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
    "50/50 RF + GBM; 500 + 500 members",
    "ensemble median",
    "bias; relative bias; MAE; RMSE; Pearson r; R^2; NSE; KGE2009; RMSE skill",
    "squared Pearson correlation across held-out years",
    "KGE2009: correlation, variability ratio, mean ratio",
    "CRPS; RPS; CRPSS; RPSS; MSSS; PIT; central 50/90 coverage",
    "strict LOYO TRAIN-year observed target distribution",
    as.character(N_ANALYSIS_YEARS - 1L),
    "q33/q67 recomputed from TRAIN targets within each fold",
    as.character(QUANTILE_TYPE),
    "1 - mean(CRPS_model) / mean(CRPS_LOYO_climatology)",
    "1 - mean(RPS_model) / mean(RPS_LOYO_climatology)",
    "1 - RMSE_model_median / RMSE_LOYO_climatology_median",
    "central ensemble range; not labeled a formal prediction interval"
  )
)
fwrite(
  settings,
  file.path(audit_out, "08_verification_settings.csv")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(audit_out, "08_verification_sessionInfo.txt")
)

cat("\nFinal M0-M5 verification completed successfully.\n")
cat("\nDeterministic metrics — ensemble median:\n")
print(deterministic_median)
cat("\nProbabilistic skill:\n")
print(probabilistic_summary)
cat("\nPlanned model contrasts:\n")
print(contrast_metrics)
