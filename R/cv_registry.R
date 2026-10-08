validate_analysis_data <- function(dat, years, year_col, target_col, predictors) {
  dat <- data.table::as.data.table(dat)

  required <- unique(c(year_col, target_col, predictors))
  missing_cols <- setdiff(required, names(dat))
  if (length(missing_cols)) {
    stop("Analysis input is missing required columns: ",
         paste(missing_cols, collapse = ", "))
  }

  x <- dat[get(year_col) %in% years]
  data.table::setorderv(x, year_col)

  if (nrow(x) != length(years)) {
    stop("Expected ", length(years), " analysis rows; found ", nrow(x), ".")
  }
  if (!identical(as.integer(x[[year_col]]), as.integer(years))) {
    stop("Analysis years do not exactly match the configured period.")
  }
  if (x[, anyDuplicated(get(year_col))] != 0L) {
    stop("Duplicate water years detected.")
  }

  finite_cols <- c(target_col, predictors)
  bad <- vapply(x[, ..finite_cols], function(z) any(!is.finite(z)), logical(1))
  if (any(bad)) {
    stop("Non-finite values found in: ", paste(names(bad)[bad], collapse = ", "))
  }

  invisible(TRUE)
}

build_cv_registry <- function(years,
                              scheme = c("LOYO", "BLOCKED3"),
                              base_seed = 20261008L) {
  scheme <- match.arg(scheme)
  years <- as.integer(years)

  registry <- data.table::data.table(
    held_out_wy = years,
    fold_index = seq_along(years)
  )
  registry[, fold_id := sprintf("%s_WY%04d", scheme, held_out_wy)]
  registry[, fold_seed := as.integer(base_seed + fold_index * 1000L)]
  registry[, cv_scheme := scheme]

  membership <- data.table::rbindlist(lapply(seq_len(nrow(registry)), function(i) {
    yy <- registry$held_out_wy[i]

    excluded <- if (scheme == "LOYO") {
      yy
    } else {
      intersect(years, c(yy - 1L, yy, yy + 1L))
    }

    role <- ifelse(
      years == yy, "TEST",
      ifelse(years %in% excluded, "EXCLUDED", "TRAIN")
    )

    data.table::data.table(
      fold_id = registry$fold_id[i],
      held_out_wy = yy,
      target_wy = years,
      role = role
    )
  }))

  summary <- membership[, .(
    n_train = sum(role == "TRAIN"),
    n_test = sum(role == "TEST"),
    n_excluded = sum(role == "EXCLUDED"),
    held_out_absent_from_train = !held_out_wy[1] %in% target_wy[role == "TRAIN"]
  ), by = .(fold_id, held_out_wy)]

  registry <- merge(
    registry, summary,
    by = c("fold_id", "held_out_wy"),
    all.x = TRUE, sort = FALSE
  )
  data.table::setorder(registry, fold_index)

  qc <- data.table::data.table(
    check = c(
      "fold_count",
      "one_test_per_fold",
      "held_out_absent_from_train",
      "unique_fold_ids"
    ),
    expected = c(
      length(years),
      0L,
      0L,
      length(years)
    ),
    actual = c(
      nrow(registry),
      summary[n_test != 1L, .N],
      summary[held_out_absent_from_train != TRUE, .N],
      data.table::uniqueN(registry$fold_id)
    )
  )
  qc[, pass := expected == actual]

  if (any(!qc$pass)) {
    print(qc)
    stop("CV registry failed hard QC.")
  }

  list(registry = registry, membership = membership, qc = qc)
}
