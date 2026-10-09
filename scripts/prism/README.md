# PRISM processing pipeline

The canonical PRISM workflow is rebuilt from the gridded monthly 4-km product rather than from the legacy basin-mean RDS.

## Scientific processing order

1. Download monthly PRISM precipitation and temperature grids.
2. Clip/extract the UCRB grid while retaining cell latitude.
3. Build a complete monthly grid-cell time series with explicit date QC.
4. Compute Thornthwaite potential evapotranspiration at each grid cell using that cell's latitude.
5. Compute SPI-12, SPEI-12, self-calibrating PDSI and PHDI independently at each grid cell.
6. Spatially aggregate the resulting monthly climate and drought-index fields over the UCRB.
7. Separately aggregate October-March precipitation over the UCRB headwater mask above 6,500 ft so that the cold-season accumulation predictor is spatially consistent with the April 1 SWE record.
8. Save a compact canonical basin-monthly product used by `scripts/01_build_analysis_dataset.R`.

April-June precipitation and temperature, September drought indices, and other basin-scale monthly predictors use the full UCRB mask unless explicitly documented otherwise. October-March precipitation used for the SWE reconstruction/substitution experiment uses the >6,500-ft headwater mask.

## Reproducibility and storage

Raw CONUS PRISM grids are public upstream data and are too large for ordinary Git versioning. The repository will contain:

- the exact download script and PRISM product/version settings;
- the UCRB boundary and reproducible >6,500-ft spatial mask or the code/data required to construct it;
- grid-processing and drought-index scripts;
- the compact processed UCRB monthly dataset used by the manuscript;
- all model-ready datasets, diagnostics, outputs, tables and figures.

Raw downloaded PRISM archives are treated as reproducible cache files rather than manuscript repository assets.

## Migration note

The legacy file
`PRISM_above6500ft_UCRBmonthly_droughtidx_1920-01-01_2025-10-01.rds`
contains 1,269 unique monthly dates instead of the expected 1,270; April 2011 is absent. It is therefore retained only as a migration reference and must not be used as the canonical PRISM input.

Before finalizing the refactored scripts, the legacy drought-index implementation and spatial-mask construction will be inspected so that parameters such as PDSI available water capacity, calibration period, SPI/SPEI fitting settings, grid weighting and boundary treatment are reproduced explicitly rather than inferred.


## Recovered gridded legacy product

A local repaired grid product was identified during migration:

`PRISM_UCRB_grid_full_vars_1920-01-01_2025-10-01_HBPP_repaired_201104.rds`

It contains 23,074,630 grid-cell/month rows with `lon`, `lat`, `date`, `ppt`, `tmin`, `tmax`, `tmean`, Thornthwaite/Hargreaves PET, and corresponding water-balance fields. The repaired April 2011 rows contain precipitation and temperature values, but the PET and water-balance fields are currently `NA` for that month. This file is therefore a useful migration benchmark and source for recovering the missing April 2011 climate grid, but it is not yet a canonical drought-index input.

The refactored workflow must recompute PET/water balance consistently before grid-cell SPI/SPEI/PDSI/PHDI are regenerated.
