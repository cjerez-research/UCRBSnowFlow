# Sensitivity analyses

Reviewer-response analyses for the snow-flow manuscript. All scripts are portable:
they discover the repository root through `scripts/00_setup.R`, inherit the
configured analysis period and thresholds, and write only under `outputs/`.

## Run order

1. `11_paradox_thresholds.R`
2. `12_serial_persistence.R`

Run from anywhere inside the repository, for example:

```bash
Rscript scripts/sensitivity/11_paradox_thresholds.R
Rscript scripts/sensitivity/12_serial_persistence.R
```

## 11_paradox_thresholds.R

Uses the canonical configured WY1950-2026 analysis input.

Threshold definitions:
- canonical historical thresholds: April 1 SWE = 390 mm and April-July flow
  median over finalized WY1950-2019;
- sample-median split;
- mean split;
- stricter 60/40 percentile definition.

Alternative flow thresholds are estimated from finalized WY1950-2019 only;
provisional WY2020-2026 flows are classified against the thresholds but do not
define them. The script also evaluates threshold-independent continuous
SWE-flow departures and hydroclimatic associations.

## 12_serial_persistence.R

Part A uses the final 50/50 RF+GBM LOYO verification output and evaluates:
- ACF at lags 1-5;
- Ljung-Box tests;
- continuous SWE-flow departures;
- M0 and M2 ensemble-median forecast errors.

Part B uses the same current ranger and bootstrap-GBM fitting functions as the
main workflow and a `BLOCKED3` registry that excludes t-1, t, and t+1 from
training. By default it runs only when lag-1 persistence is flagged.

Override the behavior with:

```bash
SPS_BLOCKED_CV_MODE=always Rscript scripts/sensitivity/12_serial_persistence.R
SPS_BLOCKED_CV_MODE=never  Rscript scripts/sensitivity/12_serial_persistence.R
```

The blocked sensitivity is intentionally limited to M0 and M2 because it tests
whether the principal SWE-only baseline and selected hydroclimatic model are
sensitive to adjacent-year dependence; it is not a second modelling workflow.

## Outputs

Tables:
- `outputs/metrics/sensitivity/11_paradox_thresholds/`
- `outputs/metrics/sensitivity/12_serial_persistence/`

Figures:
- `outputs/figures/sensitivity/11_paradox_thresholds/`
- `outputs/figures/sensitivity/12_serial_persistence/`

Audit/settings:
- `outputs/audits/sensitivity/11_paradox_thresholds/`
- `outputs/audits/sensitivity/12_serial_persistence/`
