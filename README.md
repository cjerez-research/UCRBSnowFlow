# UCRBSnowFlow

Reproducible analysis of hydroclimatic controls on April–July naturalized flow in the Upper Colorado River Basin (UCRB) above Lees Ferry.

## Scientific scope

This repository supports the snow–flow manuscript analysis for water years 1950–2024. April 1 snow water equivalent (SWE) is treated as the baseline storage signal, and the analysis evaluates how antecedent basin state and April–June hydroclimate modify realized April–July water supply.

This is a **single-horizon diagnostic hindcast experiment**, not the 0–24 month forecast system implemented in `InterannualFlowForecast`. The RF/GBM fitting engine is adapted from that repository, while predictor configurations remain fixed by the scientific design of this study.

## Model hierarchy

| Model | Predictors |
|---|---|
| M0 | April 1 SWE |
| M1 | M0 + September PDSI |
| M2 | M1 + April–June precipitation |
| M3 | M2 + April–June minimum and maximum temperature |
| M4 | October–March precipitation + September SPI-12 + April–June precipitation |
| M5 | M4 + April–June minimum and maximum temperature |

M0–M3 are sequential SWE-based configurations. M4–M5 are precipitation-based substitution sensitivity configurations, not additional stages of the M0–M3 hierarchy.

## RF + GBM engine

The final modelling engine is adapted from `cjerez-research/InterannualFlowForecast`:

- **Random Forest:** `ranger`, 500 trees; `mtry` tuned by OOB MSE inside each training fold; tree-level predictions retained as the RF ensemble.
- **Gradient Boosting:** `gbm`, 500 independently bootstrap-refitted models per fold; 500 trees/model, interaction depth 2, shrinkage 0.02, minimum node size 5.
- **Combined ensemble:** exactly 500 RF + 500 GBM members per held-out year, giving 50/50 algorithm weight.
- **Cross-validation:** leave-one-year-out (LOYO) over WY1950–2024. A blocked leave-`t-1,t,t+1`-out registry is also supported for the serial-persistence sensitivity analysis.
- **Predictors:** fixed a priori by M0–M5. There are no lead-dependent availability rules and no RET50 predictor screening.
- **Reproducibility:** deterministic seeds, explicit fold registries, settings files, session information, and hard QC checks.

## Repository structure

```
config/                 Analysis constants and model settings
data/                   Versioned analysis inputs and data documentation
R/                      Reusable modelling/QC functions
scripts/                Ordered analysis workflow
  sensitivity/          Reviewer-requested sensitivity analyses
outputs/
  derived/              Analysis-ready products and registries
  forecasts/            RF, GBM, and 50/50 ensemble hindcasts
  metrics/              Skill and variable-importance products
  audits/               QC tables, settings, and session information
  tables/               Manuscript/supporting tables
  figures/              Manuscript and sensitivity figures
```

## Canonical analysis period

WY1950–2024 (75 years), frozen in `config/analysis_config.R`.

## Expected analysis input

The refactored modelling engine expects:

`data/analysis_inputs/SPS_ForecastData_1950_2024.rds`

with one row per water year and the variables documented in `data/README.md`.

## Workflow

After the analysis input is added, run from the repository root:

```r
source("scripts/03_define_model_registry.R")
source("scripts/04_define_LOYO_registry.R")
source("scripts/05_run_RF_LOYO.R")
source("scripts/06_run_GBM_LOYO.R")
source("scripts/07_build_RF_GBM_ensemble.R")
```

The upstream data-building scripts, manuscript metrics, CART analysis, figures, and reviewer sensitivity analyses will be migrated from the legacy SPS project after the modelling engine has been validated against the manuscript configuration.

## Provenance

The RF/GBM implementation is adapted from the final forecast engine in `InterannualFlowForecast`, but this repository does **not** inherit that project's lead-dependent predictor selection, RET50 screening, or 0–24 month forecast design.
