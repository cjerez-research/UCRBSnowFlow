build_equal_weight_ensemble <- function(rf_members,
                                        gbm_members,
                                        expected_rf_members = 500L,
                                        expected_gbm_members = 500L) {
  rf <- data.table::as.data.table(rf_members)
  gbm <- data.table::as.data.table(gbm_members)

  key <- c("model_id", "held_out_wy")

  rf_counts <- rf[, .N, by = key]
  gbm_counts <- gbm[, .N, by = key]

  if (rf_counts[N != expected_rf_members, .N] != 0L) {
    stop("RF member counts are not exactly ", expected_rf_members, " per case.")
  }
  if (gbm_counts[N != expected_gbm_members, .N] != 0L) {
    stop("GBM member counts are not exactly ", expected_gbm_members, " per case.")
  }

  case_cols <- c(key, "fold_id", "observed_maf")
  rf_cases <- unique(rf[, ..case_cols])
  gbm_cases <- unique(gbm[, ..case_cols])

  case_check <- merge(
    rf_cases, gbm_cases,
    by = key, all = TRUE,
    suffixes = c("_rf", "_gbm")
  )

  if (anyNA(case_check$fold_id_rf) ||
      anyNA(case_check$fold_id_gbm) ||
      anyNA(case_check$observed_maf_rf) ||
      anyNA(case_check$observed_maf_gbm) ||
      any(case_check$fold_id_rf != case_check$fold_id_gbm) ||
      any(abs(case_check$observed_maf_rf - case_check$observed_maf_gbm) > 1e-10)) {
    stop("RF and GBM do not define identical fold IDs, cases, and observations.")
  }

  members <- data.table::rbindlist(list(rf, gbm), use.names = TRUE, fill = TRUE)
  data.table::setorder(members, model_id, held_out_wy, source_model, member_id)
  members[, ensemble_member_id := seq_len(.N), by = .(model_id, held_out_wy)]
  members[, ensemble_case_id := sprintf("EW_%s_WY%04d", model_id, held_out_wy)]

  summary <- members[, {
    x <- prediction_maf
    qs <- as.numeric(stats::quantile(
      x, c(.05, .25, .50, .75, .95), names = FALSE
    ))
    .(
      observed_maf = unique(observed_maf),
      ensemble_mean_maf = mean(x),
      ensemble_median_maf = stats::median(x),
      q05_maf = qs[1],
      q25_maf = qs[2],
      q50_maf = qs[3],
      q75_maf = qs[4],
      q95_maf = qs[5],
      ensemble_sd_maf = stats::sd(x),
      n_members = .N,
      n_rf_members = sum(source_model == "RF"),
      n_gbm_members = sum(source_model == "GBM")
    )
  }, by = .(model_id, fold_id, held_out_wy)]

  list(members = members, summary = summary)
}
