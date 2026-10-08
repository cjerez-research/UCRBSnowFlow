# Sensitivity analyses

This directory will contain reviewer-requested sensitivity analyses.

Planned analyses:

1. `11_paradox_thresholds.R`
   - baseline median split
   - mean split
   - stricter 60/40 quantile definition
   - threshold-independent continuous SWE–flow residual analysis

2. `12_serial_persistence.R`
   - ACF and Ljung–Box diagnostics for SWE-based and model residuals
   - blocked leave-`t-1,t,t+1`-out sensitivity using the same RF/GBM engine when warranted

These scripts will use the same canonical WY1950–2024 analysis input and will not maintain a separate modelling implementation.
