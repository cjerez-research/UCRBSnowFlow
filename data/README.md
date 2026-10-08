# Data

This repository is intended to contain the analysis-ready inputs required to reproduce the manuscript.

## Primary modelling input

Expected file:

`data/analysis_inputs/SPS_ForecastData_1950_2024.rds`

Expected structure: one row per water year (WY1950–2024), with the following canonical variables from the legacy SPS analysis:

| Variable | Meaning |
|---|---|
| `wyears` | Water year |
| `Flow_spg` | April–July naturalized flow at Lees Ferry (MAF) |
| `SWE_Ap1st` | Reconstructed basin-mean April 1 SWE (mm water equivalent) |
| `PDSI_sept` | September Palmer Drought Severity Index |
| `SPI12_sept` | September 12-month Standardized Precipitation Index |
| `PCPN_spg` | April–June precipitation |
| `Tmin_spg` | April–June mean minimum temperature |
| `Tmax_spg` | April–June mean maximum temperature |
| `PCPN_fall_wint` | October–March precipitation |

The final analysis period is fixed to WY1950–2024. No 2025 observation should enter manuscript analyses.

## Upstream provenance

The next migration step will bring the minimum upstream source products and data-building scripts required to recreate this analysis-ready table from the legacy SPS project. Those products will be documented here before the repository is made public.
