# Outputs

Scientific outputs are intentionally versioned in this repository.

The analysis scripts create the following subdirectories as needed:

- `derived/` — analysis-ready datasets, model registries, and CV registries
- `forecasts/` — RF, GBM, and equal-weight RF+GBM ensemble members/summaries
- `metrics/` — skill, variable importance, and diagnostic statistics
- `audits/` — hard-QC tables, model settings, and session information
- `tables/` — manuscript and supplementary tables
- `figures/` — manuscript, supplementary, and reviewer-sensitivity figures

Large or upstream source products will be reviewed before the repository is made public, but the target is for the final manuscript analysis to be reproducible from versioned repository contents.
