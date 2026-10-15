# SPS figure reproduction map

This map treats the approved SPS figures as the primary visual specification.
The canonical WY1950-2026 data/model pipeline replaces legacy inputs, but panel
structure, plotting grammar, palette, dimensions, and visual hierarchy are
preserved unless a reviewer-requested change requires otherwise.

## Main-text figures

| Manuscript figure | Approved SPS figure | Primary SPS source | Canonical input | New UCRBSnowFlow script | Required changes |
|---|---|---|---|---|---|
| Figure 1 | `TimeSeries_Par_Wet&Dry_Boxplots_1950_2025.png` | `3-TimeSeries.r` / `3-TimeSeries_with_boxplots.r` | `SPS_ForecastData_1950_2026.rds` | `scripts/figures/01_figure1_snow_flow_classes.R` | Extend to WY2026; retain the team-approved 390-mm SWE split anchored to the observed SNOTEL/NRCS median; recompute the flow median and class counts; preserve orange/blue/grey palette and five-panel layout. |
| Figure 2 | `VariableImportance_by_SnowFlowGroup.png` | `7-VarImp.r`, journal-update block | RF/GBM LOYO importance by fold + canonical year classes | `scripts/figures/02_figure2_variable_importance_by_year_type.R` | Preserve four snow-flow year-type facets and M0-M3 colors. Aggregate raw LOYO importance within held-out year type first, normalize second within algorithm/model/year type, then form the equal-weight RF+GBM descriptive consensus. Interpret panel differences only as omission-stability, not class-specific attribution. |
| Figure 3 | `Skill_Heatmaps_1950_2025_GBM + RF.png` | `8-Skills.r`, “Skill heatmap + RMSE improvement heatmap relative to M0” block | Final `08_verification` outputs + canonical classes | `scripts/figures/03_figure3_skill_heatmaps.R` | Preserve two heatmaps and metric order. Use final strict-LOYO CRPSS/RPSS and canonical WY1950-2026 deterministic metrics; recompute subgroup RMSE improvement with all canonical cases. |
| Figure 4 | `Fcst+Scatter_GBMRF_LOOCV_M0&M21950_2025.png` | `9-Fcst_Time-series.r`, “Time series + scatter for M0 and M2” | Final 1000-member RF+GBM ensemble | `scripts/figures/04_figure4_hindcast_M0_M2.R` | Preserve M0-vs-M2 rows, annual ensemble boxplots, yellow observations, scatter panels and 1:1 line. Extend through WY2026 and use updated flow median. |
| Figure 5 | `CART_M0resid-M3predictors_1950-2025.png` | `2-CART-M3-resid.r` | Canonical analysis dataset | `scripts/figures/05_figure5_CART_residuals.R` (next) | Refit the same residual CART with updated canonical data. Preserve tree layout and terminal-node labels. Thresholds are diagnostic and must be allowed to change. |

## Supplementary figures

| Current figure | Approved SPS figure | Primary SPS source | Canonical treatment |
|---|---|---|---|
| S1 | `SWErecons_and_diags_1950_2025.png` | `0-SWE-reconstruction.r` | `scripts/figures/S01_SWE_reconstruction.R` — same four-panel calibration/residual/Q-Q/time-series figure; canonical reconstruction outputs; display through WY2026; calibration remains WY1986-2025. |
| S2 | `Spring_LinearCorr_1950_2025.png` | `4-Correlation.r` | `scripts/figures/S02_correlation_structure.R` — same lower-triangle Pearson correlation matrix with canonical WY1950-2026 variables. |
| S3 | `VarImp_M0-M51950_2025.png` | `7-VarImp.r` (M0-M5 block; older/final variants also in `Out codes/Final_varImp_LOOCV_M0-3.r`) | `scripts/figures/S03_variable_importance_M0_M5.R` — preserve the exact 2x3 M0-M5 boxplot grammar and RF-vs-GBM styling; recompute from final LOYO importances. |
| S4 | `M0resid_M3predictors_full_diagnostic_1950-2025.png` | `2-CART-M3-resid.r` | Recompute SWE-expected residual diagnostics and predictor relationships. |
| S5 | `Boxplot_Runoff_efficiency_1950_2025.png` | `3-TimeSeries.r` / `3-TimeSeries_with_boxplots.r` | `scripts/figures/S05_runoff_departures.R` — same boxplot/jitter/annotation figure; recompute SWE-based residual departures under canonical classes. |
| S6 | Approved three-panel Paradox Dry hindcast diagnostic | `8-Skills-ParadoxDry.r` + approved manuscript figure | `scripts/figures/S06_paradox_dry_hindcast.R` — same M0-M5 hindcast distributions, signed-error heatmap, and MAE/coverage panels using the final 1000-member ensemble and canonical Paradox Dry years. |
| S7 / spatial-moisture composite | `UCRB_composite_maps_pcpn_pdsi_1950-2025.png` | `10-CompMaps.r`, main composite-map block | `scripts/figures/S07_S08_spatial_composites.R` — preserve the 3x3 map grammar; rebuild composites using canonical Paradox Dry/Wet years and antecedent September alignment. |
| S8 / spatial-energy composite | `UCRB_composite_maps_pet_wb_tmax1950-2025.png` | `10-CompMaps.r`, supplementary map block | `scripts/figures/S07_S08_spatial_composites.R` — preserve the 3x3 map grammar; rebuild PET, P-PET/water-balance and Tmax composites. |
| S9 | `S3_scatter_PCPNspg_RONI_FMA.png` | `Nature_S3.r` | `scripts/figures/S09_RONI_spring_precipitation.R` — preserve the same scatter/regression styling and recompute over the available RONI overlap. |

## Reviewer-requested additions

These should be added as new Supplementary figures/tables rather than replacing
the approved main-text graphics.

The primary snow-flow classification uses a fixed April 1 SWE threshold of
390 mm, anchored to the observed SNOTEL/NRCS SWE median. The reconstructed SWE
series supplies annual predictor values but does not redefine this threshold.
The April-July flow threshold is the median over the full WY1950-2026
analysis period. Provisional WY2020-2026 values remain identified as provisional
but are included in the classification-threshold calculation.

1. Threshold sensitivity: median vs mean vs 60/40 definitions; class counts,
   overlap/Jaccard, and continuous-residual contrasts.
2. Persistence sensitivity: LOYO-residual ACF/Ljung-Box and, if warranted,
   blocked-3 cross-validation excluding t-1, t, t+1.
3. Paradox Dry hindcast detail: M0-M5 central 50/90% ensemble ranges, median
   errors, coverage counts, and explicit 2007 sensitivity if 2007 remains a
   canonical Paradox Dry year.
4. Finalized-flow sensitivity: repeat key conclusions on WY1950-2019 so
   provisional WY2020-2026 cannot solely drive the main result.

## Visual invariants

- Paradox Dry: `#CC7722`
- Paradox Wet: `#2C7FB8`
- Other/concordant years: light grey
- Observations in hindcast figure: pale yellow circles
- M0-M3 colors in Figure 2: blue / amber / green / muted magenta
- Figure 3: batlow-type sequential skill scale and red-white-blue signed RMSE
  improvement scale
- Main figure widths/heights follow the SPS scripts unless journal production
  later requires a mechanical resize.
