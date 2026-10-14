# =============================================================================
# PROJECT SETUP
# =============================================================================

find_repo_root = function(start = getwd()) {
  current        = normalizePath(start, winslash = "/", mustWork = TRUE)

  repeat {
    marker = file.path(current, "config", "analysis_config.R")
    if (file.exists(marker)) return(current)
    parent = dirname(current)
    if (identical(parent, current)) {
      stop("Could not locate repository root. Run from within UCRBSnowFlow.")
    }
    current = parent
  }
}

repo_root = find_repo_root()
source(file.path(repo_root, "config", "analysis_config.R"))
data_dir           = file.path(repo_root, "data")
analysis_input_dir = file.path(data_dir, "analysis_inputs")
output_dir         = file.path(repo_root, "outputs")
derived_dir        = file.path(output_dir, "derived")
forecast_dir       = file.path(output_dir, "forecasts")
metric_dir         = file.path(output_dir, "metrics")
audit_dir          = file.path(output_dir, "audits")
table_dir          = file.path(output_dir, "tables")
figure_dir         = file.path(output_dir, "figures")
model_dir          = file.path(output_dir, "models")
dirs               = c(analysis_input_dir, derived_dir, forecast_dir, metric_dir,
  audit_dir, table_dir, figure_dir, model_dir)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
analysis_input_file = file.path(repo_root, ANALYSIS_INPUT_FILE)
cat("\nRepository root:\n  ", repo_root, "\n", sep = "")
cat("Analysis input:\n  ", analysis_input_file, "\n", sep = "")
cat("Analysis period:\n  WY", ANALYSIS_START, "–", ANALYSIS_END, "\n", sep = "")
cat("Outputs:\n  ", output_dir, "\n", sep = "")
