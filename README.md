# UCRBSnowFlow

Reproducible analysis supporting the manuscript **“Hydroclimatic controls of paradoxical snow-flow years in the Upper Colorado River Basin.”**

The study examines why April 1 snow water equivalent (SWE) does not always translate into proportional April-July naturalized flow at Lees Ferry. The analysis combines reconstructed April 1 SWE, antecedent basin moisture, spring precipitation and spring temperature to diagnose snow-flow departures over **WY1950-2026 (77 years)**.

## Study design

April 1 SWE provides the baseline snow-storage signal. The analysis evaluates the incremental information contributed by antecedent basin state and April-June hydroclimate using leave-one-year-out (LOYO) diagnostic hindcasts, variable-importance diagnostics, SWE-adjusted flow residuals, CART analysis, spatial composites and sensitivity tests.

Snow-flow year types are referenced to fixed historical thresholds:

- **April 1 SWE:** 390 mm water equivalent
- **April-July flow:** 8.597776 MAF (≈8.60 MAF), the median over WY1950-2026
- **Paradox Dry:** SWE >= 390 mm and flow < 8.597776 MAF
- **Paradox Wet:** SWE < 390 mm and flow >= 8.597776 MAF

WY2020-2026 flow values remain identified as provisional, but they are included in the full-period flow median used for classification.

## Model configurations

| Model | Predictors |
|---|---|
| M0 | April 1 SWE |
| M1 | M0 + September PDSI |
| M2 | M1 + April-June precipitation |
| M3 | M2 + April-June minimum and maximum temperature |
| M4 | October-March precipitation + September SPI-12 + April-June precipitation |
| M5 | M4 + April-June minimum and maximum temperature |

M0-M3 form the sequential SWE-based hierarchy. M4-M5 are a separate precipitation-based substitution sensitivity branch.

## Modelling and validation

The diagnostic hindcasts use an equal-weight Random Forest + Gradient Boosting ensemble:

- **Random Forest:** `ranger`, 500 trees; `mtry` selected by out-of-bag error within each training fold.
- **Gradient Boosting:** `gbm`, 500 bootstrap-refitted members per fold; 500 trees per member, interaction depth 2, shrinkage 0.02 and minimum node size 5.
- **Combined ensemble:** 500 RF + 500 GBM members per held-out year.
- **Validation:** LOYO over WY1950-2026, with a blocked LOYO sensitivity excluding `t-1`, `t` and `t+1` from training.
- **Reproducibility:** deterministic seeds, explicit fold registries, QC tables, settings files and session information.

**Predictor selection (development stage):** Each M0–M5 configuration defines the
eligible predictors. Within each development LOYO fold, RF iteratively removes the
lowest-importance predictor below 10% of the maximum positive permutation
importance; GBM applies the same iterative rule below 20% of its maximum
relative influence. Each removal is followed by a refit. At least two variables
are retained, except M0, whose sole April 1 SWE predictor cannot be pruned.
RET50 retains variables selected in at least 50% of the development folds,
separately for RF and GBM within each model configuration. These sets are then
frozen before fitting the 500+500-member final LOYO ensembles.

**Validation scope:** The development-stage RET50 sets are identified using the
same WY1950–2026 historical period evaluated in the subsequent fixed-set LOYO.
Thus the final results are retrospective diagnostics and do not constitute fully
nested, independent evaluation of the entire predictor-selection procedure.
For an unbiased assessment of the complete adaptive procedure, nested
selection within each outer training fold or a separate validation period is
required. Historical results and figures must be regenerated after this change.

The RF/GBM implementation builds on the forecast-development workflow in
[InterannualFlowForecast](https://github.com/cjerez-research/InterannualFlowForecast).

## Repository structure

```text
config/                 Analysis constants and model settings
data/                   Source, analysis-ready and legacy-reference data
R/                      Reusable modelling, validation and plotting functions
scripts/
  data/                  Data-processing utilities
  prism/                 PRISM processing and hydroclimate derivation
  sensitivity/           Threshold and serial-dependence sensitivity analyses
  figures/               Main and Supplementary figure scripts
outputs/
  derived/               Analysis-ready products and registries
  forecasts/             RF, GBM and combined ensemble hindcasts
  metrics/               Verification and diagnostic metrics
  audits/                QC tables, settings and session information
  figures/               Main, Supplementary and sensitivity figures
```

## Canonical analysis input

The model-ready analysis dataset is:

```text
data/analysis_inputs/SPS_ForecastData_1950_2026.rds
```

with one row per water year for WY1950-2026. Data definitions and source information are documented in `data/README.md`.

## Core workflow

Run from the repository root:

```bash
Rscript scripts/01_build_analysis_dataset.R
Rscript scripts/02_validate_legacy_dataset.R
Rscript scripts/02b_summarize_canonical_year_types.R
Rscript scripts/03_define_model_registry.R
Rscript scripts/04_define_LOYO_registry.R
Rscript scripts/04b_develop_RET50_predictors.R
Rscript scripts/05_run_RF_LOYO.R
Rscript scripts/06_run_GBM_LOYO.R
Rscript scripts/07_build_RF_GBM_ensemble.R
Rscript scripts/08_build_final_verification.R
```

Reviewer-requested sensitivity analyses are in `scripts/sensitivity/`, and manuscript figures are generated from `scripts/figures/`.

## Data sources

The analysis uses publicly available hydroclimatic records from:

- U.S. Bureau of Reclamation naturalized flow records at Lees Ferry
- PRISM Climate Group monthly precipitation and temperature
- NRCS/SNOTEL April 1 SWE observations

Derived September PDSI, September SPI-12, reconstructed SWE, model-ready predictors and analysis outputs are generated within the repository workflow.

## Citation

Manuscript citation and archival DOI will be added upon publication.
