# =============================================================================
# PRISM WORKFLOW CONFIGURATION
# =============================================================================
#
# This file is sourced after scripts/00_setup.R. Large gridded intermediates
# live outside Git under cache/ or in an external project directory. Compact
# manuscript inputs and audit products are versioned.
# =============================================================================

if (!exists("repo_root")) {
  stop("Source scripts/00_setup.R before scripts/prism/00_prism_config.R.")
}

project_root_default <- dirname(dirname(repo_root))

resolve_external <- function(env_name, default_path) {
  z <- Sys.getenv(env_name, unset = "")
  if (nzchar(z)) return(path.expand(z))
  default_path
}

PRISM_RECOVERED_GRID_FILE <- resolve_external(
  "UCRBSNOWFLOW_PRISM_GRID_FILE",
  file.path(
    project_root_default, "R Outputs", "PRISM_UCRB",
    "PRISM_UCRB_grid_full_vars_1920-01-01_2025-10-01_HBPP_repaired_201104.rds"
  )
)

PRISM_HEADWATER_MASK_FILE <- resolve_external(
  "UCRBSNOWFLOW_HEADWATER_MASK_FILE",
  file.path(
    project_root_default, "R GIS", "PRISM", "DEM",
    "ucrb_dem_high_4km.tif"
  )
)

PRISM_DEM_FILE <- resolve_external(
  "UCRBSNOWFLOW_PRISM_DEM_FILE",
  file.path(
    project_root_default, "R GIS", "PRISM", "DEM",
    "PRISM_us_dem_4km_bil.bil"
  )
)

PRISM_UCRB_SHP_FILE <- resolve_external(
  "UCRBSNOWFLOW_UCRB_SHP_FILE",
  file.path(
    project_root_default, "R GIS", "Shapefile",
    "CRB-UPPER_BASIN.shp"
  )
)

PRISM_CACHE_DIR <- resolve_external(
  "UCRBSNOWFLOW_PRISM_CACHE_DIR",
  file.path(repo_root, "cache", "prism")
)

PRISM_RAW_DIR       <- file.path(PRISM_CACHE_DIR, "raw")
PRISM_EXTRACT_DIR   <- file.path(PRISM_CACHE_DIR, "extracted")
PRISM_CHUNK_DIR     <- file.path(PRISM_CACHE_DIR, "index_chunks")
PRISM_CACHE_DERIVED <- file.path(PRISM_CACHE_DIR, "derived")

PRISM_FROM_SCRATCH_GRID_FILE <- file.path(
  PRISM_CACHE_DERIVED,
  "PRISM_UCRB_grid_climate_1920-01-01_2025-10-01.rds"
)

PRISM_FROM_SCRATCH_HEADWATER_MASK <- file.path(
  PRISM_CACHE_DERIVED,
  "ucrb_dem_high_4km_ge6500ft.tif"
)

# WY2026 climate extension. The historical drought indices remain anchored to
# the recovered grid through Sep/Oct-2025; current official PRISM is used for
# the WY2026 meteorological forcing from Oct-2025 through Jun-2026.
PRISM_EXTENSION_START_DATE <- as.Date("2025-10-01")
PRISM_EXTENSION_END_DATE <- as.Date("2026-06-01")
PRISM_EXTENSION_DATES <- seq(
  PRISM_EXTENSION_START_DATE,
  PRISM_EXTENSION_END_DATE,
  by = "month"
)

PRISM_EXTENSION_GRID_FILE <- file.path(
  PRISM_CACHE_DERIVED,
  "PRISM_UCRB_grid_extension_2025-10_2026-06.rds"
)

PRISM_DERIVED_DIR <- file.path(derived_dir, "prism")
PRISM_AUDIT_DIR   <- file.path(audit_dir, "prism")

PRISM_SPATIAL_DOMAIN_FILE <- file.path(
  repo_root, "data", "source_inputs",
  "PRISM_UCRB_grid_cells_spatial_domains.csv"
)

PRISM_MONTHLY_CLIMATE_BASE_FILE <- file.path(
  PRISM_DERIVED_DIR,
  "PRISM_UCRB_monthly_climate_full_and_headwaters_1920_2025.rds"
)

PRISM_MONTHLY_CLIMATE_EXTENSION_FILE <- file.path(
  PRISM_DERIVED_DIR,
  "PRISM_UCRB_monthly_climate_extension_2025-10_2026-06.rds"
)

PRISM_MONTHLY_CLIMATE_FILE <- file.path(
  PRISM_DERIVED_DIR,
  "PRISM_UCRB_monthly_climate_full_and_headwaters_1920_2026.rds"
)

PRISM_MONTHLY_GRID_INDEX_FILE <- file.path(
  PRISM_DERIVED_DIR,
  "PRISM_UCRB_monthly_spatial_mean_grid_indices_1920_2025.rds"
)

PRISM_CANONICAL_FILE <- file.path(repo_root, SOURCE_PRISM_FILE)

PRISM_EXPECTED_DATES <- seq(PRISM_START_DATE, PRISM_END_DATE, by = "month")
PRISM_EXPECTED_MONTHS <- length(PRISM_EXPECTED_DATES)

PRISM_RECOVERED_EXPECTED_DATES <- seq(
  PRISM_START_DATE, PRISM_RECOVERED_END_DATE, by = "month"
)
PRISM_RECOVERED_EXPECTED_MONTHS <- length(PRISM_RECOVERED_EXPECTED_DATES)

PRISM_INDEX_EXPECTED_DATES <- seq(
  PRISM_START_DATE, PRISM_INDEX_END_DATE, by = "month"
)

PRISM_INDEX_CHUNK_SIZE <- as.integer(
  Sys.getenv("UCRBSNOWFLOW_PRISM_CHUNK_SIZE", unset = "250")
)
PRISM_N_WORKERS <- as.integer(
  Sys.getenv("UCRBSNOWFLOW_PRISM_N_WORKERS", unset = "4")
)
PRISM_FORCE <- tolower(
  Sys.getenv("UCRBSNOWFLOW_PRISM_FORCE", unset = "false")
) %in% c("true", "1", "yes", "y")

dirs <- c(
  PRISM_CACHE_DIR, PRISM_RAW_DIR, PRISM_EXTRACT_DIR, PRISM_CHUNK_DIR,
  PRISM_CACHE_DERIVED, PRISM_DERIVED_DIR, PRISM_AUDIT_DIR,
  dirname(PRISM_SPATIAL_DOMAIN_FILE), dirname(PRISM_CANONICAL_FILE)
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
