# Changelog

## v1.2.0 (2026-12-08)

### New: Missing data tab
- ADAS-Cog week 24 change re-analysed with MMRM (MAR), MI under MAR / J2R / CR / CIR, and a delta-adjusted tipping point grid, next to the original LOCF result.
- Plots: % observed by visit, mean change by dropout pattern, forest plot by method, tipping point heatmap with a plain English summary.
- Analysis code in `scripts/missing_data.R`, precomputed in `prep_data.R` (the app doesnt need nlme at runtime).
- Smoke test covers the new outputs and checks MI MAR lands close to the MMRM.
- Review fixes: MMRM covariance now built from the model coefs (was relying on the first subject having all 3 visits), parameter draws use chol instead of MASS::mvrnorm so results dont shift between machines, imputations bumped 50 -> 100.
- README: references and a limitations list.

## v1.1.0 (2026-11-30)

### Safety summaries
- Severity filter has a "worst per subject" mode (default): each subject counts once per PT at their most severe grade, as in a standard TLF. The old behaviour is kept as "any event".
- The "Any TEAE" and "Serious AE events" value boxes now follow the severity filter.
- Volcano plot can show Benjamini-Hochberg q values; the hover shows both p and q.

### Time to event
- Number-at-risk table under the KM plot (every 25 days) and log-rank p in the summary.
- Cox HR vs placebo is matched to arms by name, so filtering out an arm can no longer shift the HRs onto the wrong row.

### New
- CSV downloads for the demographics table and the full AE comparison table.
- The butterfly plot axis scales to the data instead of a fixed ±60%.
- Live shinylive version on GitHub Pages.

### Engineering
- `prep_data.R` moved to `scripts/` so Shiny no longer sources it (and reads the xpt files) every time the app starts.
- `tests/smoke.R` runs every output through `shiny::testServer`, in GitHub Actions on each push.
- MIT license.
