# PRISM processing pipeline

This directory rebuilds the PRISM predictors used by the snow-flow manuscript
from monthly 4-km gridded data.

## Canonical scientific design

The intended/manuscript-consistent processing order is:

1. obtain monthly PRISM precipitation, Tmin and Tmax grids;
2. clip/mask them to the full UCRB;
3. require a complete monthly grid from 1920-01 through 2025-10;
4. calculate Thornthwaite PET separately for every grid cell using that cell's
   latitude;
5. calculate SPI, SPEI, PDSI and PHDI separately for every grid cell;
6. spatially average the resulting grid-cell indices over the full UCRB;
7. spatially average monthly precipitation and temperature over the full UCRB
   for warm-season and water-year climate predictors;
8. separately average October-March climate over UCRB grid cells at or above
   6,500 ft for the SWE reconstruction and cold-season substitution models;
9. save one compact canonical monthly PRISM product.

Spatial aggregation is an equal-cell mean, matching the archived SPS
aggregation convention. It should be described as a PRISM grid-cell spatial
mean rather than an exact cell-area-weighted integral.

## Recovered implementation details

The archived mask-building script defines the headwater threshold as

`6500 / 3.281` metres

and writes `ucrb_dem_high_4km.tif`. The apparent "Above 6000 ft" text found
in an exploratory plotting script was only a stale label; the actual mask code
uses 6,500 ft.

Reference software versions recovered from the working environment are:

- R 4.4.2
- SPEI 1.8.1
- scPDSI 0.1.3
- terra 1.9.1
- data.table 1.16.4

The canonical scripts call `SPEI::spi`, `SPEI::spei`,
`SPEI::thornthwaite` and `scPDSI::pdsi` explicitly and retain the legacy
package defaults unless a parameter is stated in code.

## Important legacy discrepancies discovered during migration

The frozen SPS monthly PRISM product is useful as a reference but is not a
canonical source.

First, it contains 1,269 unique months instead of the expected 1,270 because
April 2011 is absent. The recovered full-UCRB grid contains April 2011
precipitation and temperature at all 18,169 cells, although its stored PET and
water-balance fields are missing for that repaired month.

Second, the archived `Datas/drought_indices.R` sets
`folder = "above6500ft"`; therefore its saved monthly climate/drought product
was generated from the headwater mask for all PRISM variables, not only the
cold-season SWE predictors.

Third, the archived script saves grid-cell drought indices but constructs its
final basin monthly index series by first spatially averaging climate/PET and
then recalculating SPI/SPEI/PDSI on that basin-mean series. That differs from
the manuscript/intended method of calculating each index per grid cell and
then spatially averaging index values.

Fourth, the archived PET construction applies `thornthwaite()` inside an
ungrouped mutate while passing `first(lat)`. As written, that block does not
perform the Methods-described independent cell-by-cell PET calculation. The
canonical workflow explicitly groups/processes each cell and records a
diagnostic comparison with any recovered PET values.

These differences are treated as migration corrections, not silently folded
into the analysis. Their effect will be quantified by the canonical-versus-
legacy comparison and by rerunning M0-M5.

## Scripts

### Immediate manuscript rerun using the recovered UCRB grid

```
00_prism_config.R
01_validate_recovered_grid.R
02_build_spatial_domains.R
02b_smoke_test_grid_indices.R
03_compute_full_ucrb_grid_indices.R
04_aggregate_monthly_climate.R
05_build_canonical_prism.R
06_compare_legacy_prism.R
```

The large recovered grid remains outside Git. Its default expected location is
the historical project directory, but it can be overridden with
`UCRBSNOWFLOW_PRISM_GRID_FILE`.

### Full reproduction from the public PRISM archive

```
90_download_prism_monthly.R
91_extract_ucrb_grid_from_downloads.R
92_build_headwater_mask_from_dem.R
```

Script 90 downloads the official monthly 4-km PRISM time-series archives into
`cache/prism/raw`. Script 91 rebuilds the full-UCRB grid from those archives.
Script 92 reproduces the >=6,500-ft DEM mask. The resulting from-scratch grid
can then be passed through scripts 01-06.

## Storage policy

Raw CONUS archives, unzipped rasters, the approximately 1-GB UCRB grid, and
chunk-level grid-index calculations live under `cache/` or another external
path and are reproducible rather than versioned. The repository versions the
download/processing code, compact spatial-domain table, compact canonical
monthly data, model-ready inputs, audits, forecasts, metrics, tables and
figures.


## Coordinate-key migration note

The recovered 1920-2025 grid contains two numerically equivalent lon/lat
encodings. They differ by at most approximately 1.4e-10 degrees in longitude
and 1.0e-10 degrees in latitude. The two sets are identical after rounding to
9 decimal places, far below the spatial resolution of the approximately 4-km
PRISM grid. These are treated as floating-point representation differences,
not a physical grid change.

Canonical grid-cell identity is therefore not based on exact or rounded
floating-point coordinate joins. Each month is sorted deterministically by
latitude and longitude and assigned cell IDs 1..18,169. Every month's ranked
coordinates are then checked against the January 1920 reference grid with a
1e-7-degree tolerance. The observed coordinate differences (~1e-10 degrees)
are far below that tolerance and many orders of magnitude smaller than the
approximately 4-km PRISM spacing. This rank-and-validate approach is stable
across the two numeric encodings and also fails loudly if a month ever contains
a genuinely shifted, duplicated, or missing grid cell.


Implementation note: `assign_prism_cell_ids()` modifies the data.table
`cell_id` column by reference and returns the reference-grid geometry and
monthly geometry QC explicitly. The workflow does not rely on custom R object
attributes persisting across function scope.


Before the full grid-index run, `02b_smoke_test_grid_indices.R` runs the
identical cell-level PET/SPI/SPEI/PDSI implementation on a small spatial sample
and records finite-value checks plus a rough runtime estimate. It does not
write or contaminate canonical chunk outputs.


## WY2026 staged extension

The manuscript extension to WY2026 is staged rather than activated silently.
The recovered grid currently ends in October 2025. To extend it:

1. download PRISM December 2024 through June 2026 using script 90;
2. run `07_extend_recovered_grid_to_2026.R`;
3. require stable December 2024 overlap agreement with the recovered grid;
4. audit the expected revisions in January-October 2025;
5. splice current official PRISM from January 2025 onward;
6. require a complete 18,169-cell monthly grid through June 2026;
7. only after the PRISM extension and the IFF flow-target import both pass QC,
   activate `PRISM_END_DATE = 2026-06-01` and `ANALYSIS_END = 2026`.

The recovered archive ended in October 2025 while calendar-year 2025 monthly
grids were still moving through PRISM's rolling revision cycle. The canonical
extension therefore retains the recovered archive through December 2024 and
uses the current official archive for January 2025-June 2026. For WY2026 the
analysis uses September 2025 antecedent drought state, October 2025-March 2026
headwater climate, and April-June 2026 full-UCRB climate.
