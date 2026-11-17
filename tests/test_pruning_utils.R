# Lightweight regression checks for RET50 model-selection bookkeeping.
# Run: Rscript tests/test_pruning_utils.R
suppressPackageStartupMessages(library(data.table))
source("R/predictor_pruning.R")

yrs = 2000:2003
candidates = rbindlist(list(
  data.table(model_id = "M0", predictor = "SWE"),
  data.table(model_id = "M2", predictor = c("SWE", "PDSI", "PCPN"))
))
sel = rbindlist(lapply(c("RF", "GBM"), function(alg) {
  rbindlist(lapply(yrs, function(yy) {
    data.table(
      algorithm = alg, model_id = candidates$model_id,
      held_out_wy = yy, predictor = candidates$predictor,
      selected = c(TRUE, TRUE, TRUE, yy %% 2L == 0L))
  }))
}))
out = select_ret50_by_method_and_model(sel, candidates, yrs, cutoff = 0.5)
stopifnot(
  nrow(out$evidence) == 8L,
  all(out$evidence$n_folds == 4L),
  all(out$sizes[model_id == "M0", n_predictors] == 1L),
  all(out$sizes[model_id == "M2", n_predictors] == 3L),
  all(out$evidence[model_id == "M2" & predictor == "PCPN", retention_frequency] == 0.5)
)

# RET50 must fail rather than silently auto-add a predictor when fewer than
# two pass the retention threshold in a multi-predictor model.
wide_candidates = data.table(model_id = "M3",
  predictor = c("A", "B", "C", "D", "E"))
wide_sel = rbindlist(lapply(c("RF", "GBM"), function(alg) {
  rbindlist(lapply(seq_along(yrs), function(i) {
    data.table(algorithm = alg, model_id = "M3",
      held_out_wy = yrs[i], predictor = wide_candidates$predictor,
      selected = wide_candidates$predictor %in% c("A", LETTERS[i + 1L]))
  }))
}))
failed = inherits(try(select_ret50_by_method_and_model(
  wide_sel, wide_candidates, yrs, cutoff = 0.5), silent = TRUE), "try-error")
stopifnot(failed)

# Relative importance is bounded, clips negative RF importances, and uses
# the maximum nonnegative importance within a fit as the denominator.
v = normalized_positive_importance(c(A = -2, B = 4, C = 2), c("A","B","C"))
stopifnot(identical(as.numeric(v), c(0, 1, 0.5)))

cat("RET50 bookkeeping tests passed.\n")
