# =============================================================================
# UCRBSnowFlow analysis configuration
# =============================================================================

ANALYSIS_START <- 1950L
ANALYSIS_END   <- 2024L
ANALYSIS_YEARS <- ANALYSIS_START:ANALYSIS_END
N_ANALYSIS_YEARS <- length(ANALYSIS_YEARS)

YEAR_COL   <- "wyears"
TARGET_COL <- "Flow_spg"

# SWE reconstruction period retained from the manuscript / legacy SPS analysis.
SWE_CALIBRATION_START <- 1986L
SWE_CALIBRATION_END   <- 2025L

SOURCE_FLOW_FILE <- file.path(
  "data", "source_inputs",
  "NaturalFlows_current_provisional_1906_2025.rds"
)
SOURCE_PRISM_FILE <- file.path(
  "data", "source_inputs",
  "PRISM_above6500ft_UCRBmonthly_droughtidx_1920-01-01_2025-10-01.rds"
)
SOURCE_SWE_FILE <- file.path(
  "data", "source_inputs",
  "ucrb_swe_1986_2025.xlsx"
)

LEGACY_REFERENCE_FILE <- file.path(
  "data", "legacy_reference",
  "SPS_ForecastData_1950_2024.rds"
)

ANALYSIS_INPUT_FILE <- file.path(
  "data", "analysis_inputs",
  "SPS_ForecastData_1950_2024.rds"
)

MODEL_IDS <- paste0("M", 0:5)

# Final RF configuration adapted from InterannualFlowForecast.
RF_N_TREES       <- 500L
RF_TUNING_TREES  <- 300L
RF_MIN_NODE_SIZE <- 5L

# Final GBM configuration adapted from InterannualFlowForecast.
GBM_N_MEMBERS         <- 500L
GBM_N_TREES           <- 500L
GBM_INTERACTION_DEPTH <- 2L
GBM_SHRINKAGE         <- 0.02
GBM_MIN_OBS_NODE      <- 5L
GBM_BAG_FRACTION      <- 1
GBM_N_WORKERS         <- 4L

# Reproducible deterministic seed base.
BASE_SEED <- 20261008L
