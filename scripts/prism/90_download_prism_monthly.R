# PRISM 90 =====================================================================
# DOWNLOAD MONTHLY PRISM 4-KM TIME-SERIES ARCHIVES
#
# Full reproduction path. Downloads monthly precipitation, Tmin and Tmax
# archives from the official PRISM time-series archive. Files are stored under
# cache/prism/raw and are not committed to Git.
#
# Optional environment variables:
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_START=1920-01-01
#   UCRBSNOWFLOW_PRISM_DOWNLOAD_END=2025-10-01
# =============================================================================

rm(list = ls())
gc()

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source("scripts/prism/00_prism_config.R")

download_start <- as.Date(
  Sys.getenv(
    "UCRBSNOWFLOW_PRISM_DOWNLOAD_START",
    unset = as.character(PRISM_START_DATE)
  )
)
download_end <- as.Date(
  Sys.getenv(
    "UCRBSNOWFLOW_PRISM_DOWNLOAD_END",
    unset = as.character(PRISM_END_DATE)
  )
)

if (is.na(download_start) || is.na(download_end) || download_start > download_end) {
  stop("Invalid PRISM download date range.")
}

dates <- seq(
  as.Date(format(download_start, "%Y-%m-01")),
  as.Date(format(download_end, "%Y-%m-01")),
  by = "month"
)
vars <- c("ppt", "tmin", "tmax")
base_url <- "https://data.prism.oregonstate.edu/time_series/us/an/4km"

download_one <- function(var, date) {
  # Scalar Date values can lose their class when iterated in a base-R for loop.
  # Re-coerce defensively before calling format().
  date <- as.Date(date, origin = "1970-01-01")
  y <- format(date, "%Y")
  ym <- format(date, "%Y%m")

  zip_name <- sprintf("prism_%s_us_25m_%s.zip", var, ym)
  dest_dir <- file.path(PRISM_RAW_DIR, var, y)
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dest_dir, zip_name)

  if (file.exists(dest) && file.info(dest)$size > 10000L && !PRISM_FORCE) {
    return(invisible(dest))
  }

  url <- sprintf(
    "%s/%s/monthly/%s/%s",
    base_url, var, y, zip_name
  )

  cat("Downloading ", url, "\n", sep = "")
  tmp <- paste0(dest, ".part")
  if (file.exists(tmp)) unlink(tmp)

  ok <- try(
    utils::download.file(
      url,
      destfile = tmp,
      mode = "wb",
      method = "libcurl",
      quiet = FALSE
    ),
    silent = TRUE
  )

  if (inherits(ok, "try-error") || !file.exists(tmp) || file.info(tmp)$size <= 10000L) {
    if (file.exists(tmp)) unlink(tmp)
    stop("Failed PRISM download: ", url)
  }

  file.rename(tmp, dest)
  invisible(dest)
}

for (var in vars) {
  cat("\n=== ", var, " ===\n", sep = "")
  for (i in seq_along(dates)) {
    download_one(var, dates[i])
  }
}

manifest <- do.call(
  rbind,
  lapply(vars, function(var) {
    files <- list.files(
      file.path(PRISM_RAW_DIR, var),
      pattern = "\\.zip$",
      recursive = TRUE,
      full.names = TRUE
    )
    data.frame(
      variable = var,
      file = files,
      size_bytes = file.info(files)$size,
      stringsAsFactors = FALSE
    )
  })
)

utils::write.csv(
  manifest,
  file.path(PRISM_AUDIT_DIR, "90_download_manifest.csv"),
  row.names = FALSE
)

cat("\nPRISM download complete.\n")
